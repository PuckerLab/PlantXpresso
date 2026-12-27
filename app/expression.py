"""
expression.py  --  everything about gene expression and PCA, with no web code in it.
(Like catalog.py: you can import and test it from a plain Python shell.)

THE SPEED PROBLEM AND ITS SOLUTION
  A .tpms.tsv is text: to find one gene, a program must read and parse the file from the
  top until it reaches that gene (seconds per GB, for every single query).
  So build_cache.py converts each species ONCE into a binary matrix (expr.npy):
      row i = gene i, column j = sample j, every value a 4-byte float.
  Because every row has the same size, row i starts at byte  i * n_samples * 4.
  numpy's "memory map" (mmap) opens the file without reading it and fetches only the bytes
  of the one row we ask for: a few KB instead of the whole file -> milliseconds.
  The operating system keeps recently read parts in RAM (the "buff/cache" in `free -h`),
  and that RAM is shared by all uvicorn workers, so nothing is loaded 8 times.

  PCA uses ALL genes of a species, so it can't be made fast per query. Instead
  build_cache.py computes it once per species version and stores the coordinates (pca.tsv);
  the website only draws them.

FILES PER SPECIES VERSION in CACHE_DIR/<Species>/<version>/  (written by build_cache.py)
  expr.npy         genes x samples matrix of TPM values (float32), all transcripts
  genes.txt        gene IDs, one per line, in row order of expr.npy
  samples.txt      run accessions, one per line, in column order of expr.npy
  pca.tsv          sample_id, tissue, PC1, PC2, ...          (missing if PCA impossible)
  pca_variance.txt explained variance ratio of each PC, one per line
  pca_1SD.tsv, pca_variance_1SD.txt, (same for 2SD, 3SD)
                   the PCA recomputed WITHOUT the outliers of that level
                   (only for species with an Outlier_labels.tsv)
  repr/            the same files (expr.npy, genes.txt, samples.txt, PCA ...), computed from
                   <Species>.repr.tpms.tsv (primary transcripts), with the outlier labels in
                   <metadata>/repr/Outlier_labels.tsv
  sources.txt      which input files (and their timestamps) this cache was built from
"""

import csv
import io
import os
import re
from dataclasses import dataclass, replace
from functools import lru_cache
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                 # draw into files/memory, never open a window
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.figure import Figure  # Figure (not pyplot): safe when several requests draw at once
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
import colorcet as cc                 # Glasbey colour palettes for many categories
import numpy as np

# ---- Settings (override with environment variables) --------------------------------
CACHE_DIR = Path(os.environ.get("PLANTX_CACHE_DIR", "/vol/data/plantxpresso_cache"))
TISSUE_DIR = Path(os.environ.get("PLANTX_TISSUE_DIR", "/vol/data/datasets/PlantXpresso_tissue_metadata"))
TISSUE_FILE = "Specific_class_labelled_metadata.tsv"
OUTLIER_FILE = "Outlier_labels.tsv"          # next to TISSUE_FILE, made by do_pca.py (see INSTRUCTIONS)
OUTLIER_LEVELS = ("1SD", "2SD", "3SD")        # anything else (e.g. "none") = keep all samples

# The two transcript sets a tab can offer (?transcripts=all or ?transcripts=repr).
# Everything that differs between them is here: add a tab, and it can use both sets.
#   suffix : expression file   <Species><suffix>  in the version folder
#   subdir : sub-folder for this set's files, both in the metadata folder (outlier labels)
#            and in the cache folder (PCA ...); "" = the version folder itself
TRANSCRIPT_SETS = {
    "all":  {"suffix": ".tpms.tsv",      "subdir": "",     "label": "All transcripts"},
    "repr": {"suffix": ".repr.tpms.tsv", "subdir": "repr", "label": "Primary transcripts"},
}


# ======================================================================= paths ======
def in_set(folder, transcripts):
    """folder itself for "all", folder/repr for "repr"."""
    sub = TRANSCRIPT_SETS[transcripts]["subdir"]
    return folder / sub if sub else folder


def tpm_path(sp, transcripts="all"):
    """The expression file of this transcript set: <Species>.tpms.tsv or <Species>.repr.tpms.tsv"""
    return sp.folder / f"{sp.name}{TRANSCRIPT_SETS[transcripts]['suffix']}"


def has_transcripts(sp, transcripts):
    """True if this species has the expression file of this transcript set."""
    return tpm_path(sp, transcripts).is_file()


def cache_dir(sp):
    """/vol/data/plantxpresso_cache/Lotus_japonicus/A1E0"""
    return CACHE_DIR / sp.name / sp.version


def tissue_metadata_path(sp):
    """Tissue labels for the SAME version as the expression data."""
    return TISSUE_DIR / sp.name / sp.version / TISSUE_FILE


def read_tissue_labels(path):
    """
    {run_accession: tissue} from the metadata file. Returns {} when the file is missing
    or has only the header row -> callers then fall back to the all-samples plot.
    """
    labels = {}
    if not path.is_file():
        return labels
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            run = (row.get("run_accession") or "").strip()
            tissue = (row.get("tissue") or "").strip()
            if run and tissue and tissue not in ("NA", "NaN"):
                labels[run] = tissue
    return labels


# ================================================================= outliers =======
def outlier_path(sp, transcripts="all"):
    """
    Outlier labels for the SAME version as the expression data:
      all transcripts      <TISSUE_DIR>/<Species>/<version>/Outlier_labels.tsv
      primary transcripts  <TISSUE_DIR>/<Species>/<version>/repr/Outlier_labels.tsv
    """
    return in_set(TISSUE_DIR / sp.name / sp.version, transcripts) / OUTLIER_FILE


def has_outliers(sp, transcripts="all"):
    """True if this species has outlier labels for this transcript set (= the toggle can be used)."""
    return outlier_path(sp, transcripts).is_file()


def outlier_samples(sp, level, transcripts="all"):
    """
    The run accessions to LEAVE OUT at this level: those with True in the column
    '<level>_outlier' (e.g. '1SD_outlier'). Empty set for "none" or when there is no file.
    """
    dropped = set()
    if level not in OUTLIER_LEVELS or not has_outliers(sp, transcripts):
        return dropped
    with open(outlier_path(sp, transcripts), newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get(f"{level}_outlier") or "").strip().lower() == "true":
                dropped.add((row.get("run_accession") or "").strip())
    return dropped


# ============================================================ expression data =======
@lru_cache(maxsize=64)
def _open_matrix(folder, stamp):
    """
    Open one species' cache. Kept in memory for the 64 most recently used species
    (lru_cache), so repeated queries skip even this step. `stamp` is the file's
    modification time: when build_cache.py rebuilds, the stamp changes and we reopen.
    """
    folder = Path(folder)
    genes = (folder / "genes.txt").read_text().splitlines()
    samples = (folder / "samples.txt").read_text().splitlines()
    matrix = np.load(folder / "expr.npy", mmap_mode="r")      # opens, does NOT read
    row_of = {gene: i for i, gene in enumerate(genes)}         # gene ID -> row number
    keys = [(normalize(gene), gene) for gene in genes]          # for searching, see below
    return row_of, samples, matrix, keys


def open_matrix(sp, transcripts="all"):
    """
    (row_of, samples, matrix, keys) of one transcript set ("all" = .tpms.tsv, "repr" =
    .repr.tpms.tsv), or None if that part of the cache isn't built yet.
    """
    folder = in_set(cache_dir(sp), transcripts)          # the version folder, or its repr/
    npy = folder / "expr.npy"
    if not npy.is_file():
        return None
    return _open_matrix(str(folder), npy.stat().st_mtime)


def not_ready(sp, transcripts):
    """The message shown while a species' lookup files are still being built."""
    which = " (primary transcripts)" if transcripts == "repr" else ""
    return (f"Expression data{which} for {sp.display_name} is still being prepared. "
            "Please try again later.")


def find_id(row_of, keys, typed):
    """The real ID for a typed one: exact, otherwise the forgiving match (see resolve_gene)."""
    return typed if typed in row_of else resolve_gene(keys, typed)


def kept_samples(sp, samples, values, outliers, transcripts):
    """
    Which samples to use (True/False per sample), and how many outliers were left out:
    samples with a missing value (NaN) are dropped, and the outliers of this level.
    `values` may be one row (one gene) or several rows (genes x samples): a sample is
    dropped if ANY of the rows misses its value, so all genes are compared on the same samples.
    """
    dropped = outlier_samples(sp, outliers, transcripts)         # empty set for "none"
    missing = np.isnan(values).any(axis=0) if values.ndim == 2 else np.isnan(values)
    keep = np.array([not m and s not in dropped for s, m in zip(samples, missing)], dtype=bool)
    return keep, sum(s in dropped for s in samples)


def tissue_groups(sp, samples):
    """{tissue: [column numbers]} for the labelled samples, or {} if the species has no labels."""
    labels = read_tissue_labels(tissue_metadata_path(sp))
    groups = {}
    for j, s in enumerate(samples):
        if s in labels:
            groups.setdefault(labels[s], []).append(j)
    return groups


@dataclass
class GeneResult:
    species: object        # the catalog's Species object
    gene: str
    samples: list          # all run accessions with a value
    values: np.ndarray     # TPM per sample (same order as samples)
    groups: list           # [(label, np.ndarray of TPMs), ...] -> one violin each
    tissue_wise: bool      # True = one violin per tissue, False = one violin of all samples
    outliers: str = "none" # outlier level that was removed: "none", "1SD", "2SD" or "3SD"
    removed: int = 0       # how many samples were left out as outliers
    transcripts: str = "all"   # "all" (.tpms.tsv) or "repr" (.repr.tpms.tsv)


def gene_expression(sp, gene, outliers="none", transcripts="all"):
    """
    Look up one gene: read its row, attach tissue labels, group values for the plot.
    outliers = "1SD" / "2SD" / "3SD": leave out the samples flagged at that level.
    transcripts = "repr": look it up in the primary-transcript file instead of all transcripts.
    Raises LookupError with a user-readable message if something is missing.
    """
    opened = open_matrix(sp, transcripts)
    if opened is None:
        raise LookupError(not_ready(sp, transcripts))
    row_of, samples, matrix, keys = opened
    typed = gene
    gene = find_id(row_of, keys, gene)      # e.g. "AT5G08640.1" -> "rna-TAIR12-...-AT5G08640-1"
    if gene is None:
        where = " (primary transcripts)" if transcripts == "repr" else ""
        raise LookupError(f"'{typed}' was not found in {sp.display_name}{where}.")

    values = np.array(matrix[row_of[gene]], dtype=np.float64)   # <- the one small read
    keep, removed = kept_samples(sp, samples, values, outliers, transcripts)
    samples = [s for s, k in zip(samples, keep) if k]
    values = values[keep]

    # One group per tissue, using only samples that have a tissue label
    by_tissue = {t: values[cols] for t, cols in tissue_groups(sp, samples).items()}

    if by_tissue:
        groups = list(by_tissue.items())
        # same as your reorder_by_median(): highest median tissue first
        groups.sort(key=lambda g: np.median(g[1]), reverse=True)
        tissue_wise = True
    else:
        # no labels (header-only metadata) -> one violin of all samples
        groups = [("All samples", values)]
        tissue_wise = False
    return GeneResult(sp, gene, samples, values, groups, tissue_wise, outliers, removed, transcripts)


# ============================================================== ID matching =========
# Gene IDs look very different between annotations, e.g.
#     rna-TAIR12-TAIR12-AT5G08640-1      LOC_Os03g01234.1      Solyc01g005000.3.1
# Users type part of an ID, often with different punctuation ("AT5G08640.1").
# So IDs and the typed text are both "normalized" before comparing:
#     lower case, and only letters + digits kept
#     "rna-TAIR12-TAIR12-AT5G08640-1"  ->  "rnatair12tair12at5g086401"
#     "AT5G08640.1"                    ->  "at5g086401"      (found inside the first one)

def normalize(text):
    return re.sub(r"[^a-z0-9]", "", text.lower())


def match_ids(keys, query, limit=20):
    """
    IDs whose normalized form CONTAINS the normalized query (anywhere, not only at the start).
    Best first: exact match, then IDs starting with the query, then the rest;
    within each group shorter IDs first (they are usually the closer match).
    """
    q = normalize(query)
    if len(q) < 3:                       # too short: would match thousands of IDs
        return []
    found = []
    for key, gene in keys:               # ~50k comparisons: a few milliseconds
        position = key.find(q)
        if position >= 0:
            rank = 0 if key == q else 1 if position == 0 else 2
            found.append((rank, len(gene), gene))
    found.sort()
    return [gene for _, _, gene in found[:limit]]


def resolve_gene(keys, query):
    """
    The real ID for what the user typed, if it's unambiguous:
      1. exactly one ID that is the same after normalizing ("at1g01010.1" -> "AT1G01010-1"), or
      2. exactly one ID that contains it ("AT5G08640.1" -> "rna-TAIR12-TAIR12-AT5G08640-1").
    Otherwise None (the page then shows the suggestions to choose from).
    """
    q = normalize(query)
    if not q:
        return None
    exact = [gene for key, gene in keys if key == q]
    if len(exact) == 1:
        return exact[0]
    containing = [gene for key, gene in keys if q in key]
    return containing[0] if len(containing) == 1 and len(q) >= 3 else None


def suggest_genes(sp, query, limit=20, transcripts="all"):
    """Suggestions for the autocomplete list and for the 'not found' message."""
    opened = open_matrix(sp, transcripts)
    if opened is None:
        return []
    return match_ids(opened[3], query, limit)


def summary(values):
    """min / max / mean / median of raw TPM values (not log-transformed)."""
    return {"n": len(values), "min": float(np.min(values)), "max": float(np.max(values)),
            "mean": float(np.mean(values)), "median": float(np.median(values))}


# ============================================================ species names =======
def italic_species(name, bold=False):
    r"""
    A species name for plot titles: genus and species in italics, the rest upright, e.g.
    "Arabidopsis thaliana TAIR10" -> Arabidopsis thaliana (italic) + TAIR10 (upright).
    Uses matplotlib's maths text: $\mathit{...}$ (or $\mathbfit{...}$ for a bold title);
    spaces inside it must be written as "\ ", otherwise they disappear.
    """
    words = name.split()
    italic = r"\ ".join(words[:2])                       # genus + species
    style = "mathbfit" if bold else "mathit"
    rest = " ".join(words[2:])                           # e.g. TAIR10, var sylvestris
    text = "$\\" + style + "{" + italic + "}$"             # e.g. $\mathit{Arabidopsis\ thaliana}$
    return f"{text} {rest}" if rest else text


# ================================================================ violin plot =======
def violin_figure(result, scale_width=False):
    """
    Your plot_violin_with_box(), unchanged in look: green violins with black outline,
    white mini box plots, log10(TPM + 1), tissues ordered by median (done in gene_expression).
    """
    labels = [label for label, _ in result.groups]
    data = [np.log2(values + 1.0) for _, values in result.groups]
    sample_counts = [len(d) for d in data]
    positions = list(range(1, len(labels) + 1))

    fig = Figure(figsize=(max(8, len(labels) * 1.2), 6))
    ax = fig.subplots()

    if scale_width:   # wider violin = more samples (square-root scaled, min 35 % width)
        max_n = max(sample_counts)
        violin_widths = [0.8 * max((n / max_n) ** 0.5, 0.35) for n in sample_counts]
        box_widths = [w * (0.15 / 0.8) for w in violin_widths]
    else:
        violin_widths = [0.8] * len(labels)
        box_widths = [0.15] * len(labels)

    # A violin needs >= 2 different values; a tissue where the gene is e.g. 0 everywhere
    # gets only its box (a flat line), instead of an error.
    can_violin = [i for i, d in enumerate(data) if len(d) > 1 and np.ptp(d) > 0]
    if can_violin:
        violin_parts = ax.violinplot(
            [data[i] for i in can_violin], positions=[positions[i] for i in can_violin],
            widths=[violin_widths[i] for i in can_violin],
            showmeans=False, showmedians=False, showextrema=False,
        )
        for body in violin_parts["bodies"]:
            body.set_facecolor("green")
            body.set_edgecolor("black")
            body.set_linewidth(1.5)
            body.set_alpha(1.0)

    box_parts = ax.boxplot(data, positions=positions, widths=box_widths,
                           patch_artist=True, showfliers=False)
    for patch in box_parts["boxes"]:
        patch.set_facecolor("white")
        patch.set_edgecolor("black")
        patch.set_linewidth(1.5)
    for element in ("whiskers", "caps", "medians"):
        for artist in box_parts[element]:
            artist.set_color("black")
            artist.set_linewidth(1.5)

    ax.set_xticks(positions)
    ax.set_xticklabels([f"{label}\n(n={n})" for label, n in zip(labels, sample_counts)],
                       rotation=45 if result.tissue_wise else 0, ha="right" if result.tissue_wise else "center")
    ax.set_xlabel("Tissue" if result.tissue_wise else "")
    ax.set_ylabel("Gene Expression (log2(TPM + 1))")
    where = "across tissues" if result.tissue_wise else "across all samples (no tissue labels)"
    title = f"Expression of {result.gene} {where}\n{italic_species(result.species.display_name)}"
    if result.removed:
        title += f" ({result.removed} {result.outliers} outlier samples removed)"
    ax.set_title(title)
    fig.tight_layout()
    return fig


# ==================================================== several transcripts at once =======
# The Expression tab can also show up to MAX_TRANSCRIPTS transcripts together, as one value per
# tissue and transcript (the mean or median TPM of the tissue's samples):
#   heatmap   one coloured cell per tissue x transcript, with the value written in it
#   dot plot  colour = the same value, circle AREA = fraction of the tissue's samples with TPM > 1
# Both use the same colour scale (light blue -> white at 1 TPM -> red, log scale 0.001-1000 TPM).
MAX_TRANSCRIPTS = 50
EXPRESSED = 1.0                  # dot plot: a sample "expresses" a transcript if TPM > EXPRESSED
STATS = ("median", "mean")       # the value shown per tissue
PLOTS = ("heatmap", "dots")
GENE_ORDERS = ("input", "alpha", "cluster")    # transcripts: as given / by ID / clustered
TISSUE_ORDERS = ("alpha", "cluster")           # tissues: alphabetical / clustered
MIN_CLUSTER = 3                  # clustering needs at least this many transcripts (or tissues)

# Your heatmap's colours: light blue (low), white at 10^0 = 1 TPM, red (high), on a log10 scale.
# Values below 0.001 (also 0) get the lightest blue, values above 1000 the strongest red.
TPM_CMAP = LinearSegmentedColormap.from_list("plantxpresso_tpm", ["#a6cee3", "#ffffff", "#f00000"])
TPM_MIN, TPM_MAX = 1e-3, 1e3


@dataclass
class MultiResult:
    species: object
    genes: list            # the real IDs, in the order the user gave them
    groups: list           # tissue names (or ["All samples"]), one row each
    counts: list           # number of samples per group
    mean: np.ndarray       # groups x genes, mean TPM
    median: np.ndarray     # groups x genes, median TPM
    expressed: np.ndarray  # groups x genes, fraction of samples with TPM > EXPRESSED
    samples: list          # the samples used (all groups together)
    values: np.ndarray     # genes x samples, the TPMs used (for the per-sample TSV)
    tissue_wise: bool
    outliers: str = "none"
    removed: int = 0
    transcripts: str = "all"
    symbols: list = None   # gene symbol per transcript ("" = none given), from the 2nd column
    gene_tree: np.ndarray = None     # clustering of the transcripts (for the dendrogram), if clustered
    tissue_tree: np.ndarray = None   # clustering of the tissues, if clustered

    def labels(self):
        """Row labels: 'ID (symbol)' if a symbol was given, otherwise just the ID."""
        return [f"{g} ({s})" if s else g for g, s in zip(self.genes, self.symbols)]

    def ids_text(self):
        """The IDs (and symbols) as the page sends them to the plot/download links."""
        return "\n".join(f"{g}\t{s}" if s else g for g, s in zip(self.genes, self.symbols))


def resolve_many(sp, typed_ids, transcripts="all"):
    """
    Typed IDs -> [(typed, real ID or None, suggestions)], with the same forgiving matching as
    the single-ID search. Raises LookupError if the species' lookup files aren't built yet.
    """
    opened = open_matrix(sp, transcripts)
    if opened is None:
        raise LookupError(not_ready(sp, transcripts))
    row_of, _, _, keys = opened
    found = []
    for typed in typed_ids:
        real = find_id(row_of, keys, typed)
        found.append((typed, real, [] if real else match_ids(keys, typed, 5)))
    return found


def multi_expression(sp, genes, outliers="none", transcripts="all", symbols=None):
    """
    Mean, median and fraction of expressing samples per tissue for several (real) IDs.
    symbols: optional gene symbol per ID ("" = none), only used for the labels.
    All transcripts are compared on the SAME samples: a sample missing a value for any of them
    is left out, as are the outliers of the chosen level.
    """
    opened = open_matrix(sp, transcripts)
    if opened is None:
        raise LookupError(not_ready(sp, transcripts))
    row_of, samples, matrix, _ = opened
    unknown = [g for g in genes if g not in row_of]
    if unknown:
        raise LookupError(f"Not found in {sp.display_name}: {', '.join(unknown)}")

    values = np.array(matrix[[row_of[g] for g in genes]], dtype=np.float64)  # genes x samples
    keep, removed = kept_samples(sp, samples, values, outliers, transcripts)
    samples = [s for s, k in zip(samples, keep) if k]
    values = values[:, keep]
    if not samples:
        raise LookupError("No samples are left for these transcripts (all have missing values).")

    by_tissue = tissue_groups(sp, samples)
    tissue_wise = bool(by_tissue)
    if not tissue_wise:                                  # no labels: one row of all samples
        by_tissue = {"All samples": list(range(len(samples)))}
    names = sorted(by_tissue, key=str.lower)             # tissues in alphabetical order
    blocks = [values[:, by_tissue[t]] for t in names]     # each: genes x samples of that tissue
    return MultiResult(
        sp, list(genes), names, [b.shape[1] for b in blocks],
        mean=np.array([b.mean(axis=1) for b in blocks]),
        median=np.array([np.median(b, axis=1) for b in blocks]),
        expressed=np.array([(b > EXPRESSED).mean(axis=1) for b in blocks]),
        samples=samples, values=values, tissue_wise=tissue_wise,
        outliers=outliers, removed=removed, transcripts=transcripts,
        symbols=list(symbols) if symbols else [""] * len(genes))


def cluster_order(rows):
    """
    Hierarchical clustering of the rows of a table: average linkage, Euclidean distance.
    Returns (new order of the rows, the tree for the dendrogram).
    """
    tree = linkage(rows, method="average", metric="euclidean")
    return leaves_list(tree), tree


def zscore(logged):
    """
    Z-score per transcript: each transcript's values (one per tissue) are rescaled to
    average 0 and spread (standard deviation) 1 across the tissues, so only its pattern is left.
    A transcript with the same value in every tissue (spread 0) becomes all 0.
    `logged` is tissues x transcripts, so each COLUMN is one transcript.
    """
    centred = logged - logged.mean(axis=0)
    spread = logged.std(axis=0)
    return np.divide(centred, spread, out=np.zeros_like(centred), where=spread > 0)


def arrange(result, stat="median", gene_order="input", tissue_order="alpha", standardize=False):
    """
    Put transcripts and tissues in the chosen order -> (rearranged result, notes for the page).
      transcripts: "input" (as pasted/uploaded), "alpha" (by transcript ID), "cluster"
      tissues:     "alpha" (as computed), "cluster"
    Clustering uses log2(TPM + 1) of the shown values (median or mean): fold changes count the
    same at every level, and the +1 keeps values below ~1 TPM (mostly noise) from driving it.
    standardize=True: z-score each transcript first (pattern only, see zscore()); the same
    standardized table is used for clustering transcripts and tissues.
    Only the ORDER comes from this: the plot still shows TPM and colours on the log10 scale.
    Transcripts and tissues are clustered independently (the order of one doesn't change the
    clustering of the other). Each needs at least MIN_CLUSTER of them; otherwise that axis
    keeps its default order.
    """
    notes = []
    shown = result.median if stat == "median" else result.mean           # tissues x transcripts
    logged = np.log2(shown + 1)                                           # values for clustering
    clustering = "cluster" in (gene_order, tissue_order)
    if standardize and clustering:
        if len(result.groups) >= MIN_CLUSTER:
            logged = zscore(logged)
        else:
            notes.append(f"Z-score standardization needs at least {MIN_CLUSTER} tissue types: "
                         "clustering uses log2(TPM + 1) values without it.")
    genes = np.arange(len(result.genes))
    tissues = np.arange(len(result.groups))
    gene_tree = tissue_tree = None

    if gene_order == "alpha":
        genes = np.array(sorted(genes, key=lambda k: result.genes[k].lower()))
    elif gene_order == "cluster":
        if len(genes) >= MIN_CLUSTER:
            genes, gene_tree = cluster_order(logged.T)                    # one row per transcript
        else:
            notes.append(f"Clustering transcripts needs at least {MIN_CLUSTER} transcripts: "
                         "they are shown in the order given.")
    if tissue_order == "cluster":
        if result.tissue_wise and len(tissues) >= MIN_CLUSTER:
            tissues, tissue_tree = cluster_order(logged)                  # one row per tissue
        else:
            notes.append(f"Clustering tissues needs at least {MIN_CLUSTER} tissue types: "
                         "they are shown in alphabetical order.")

    arranged = replace(
        result,
        genes=[result.genes[k] for k in genes], symbols=[result.symbols[k] for k in genes],
        groups=[result.groups[i] for i in tissues], counts=[result.counts[i] for i in tissues],
        mean=result.mean[np.ix_(tissues, genes)], median=result.median[np.ix_(tissues, genes)],
        expressed=result.expressed[np.ix_(tissues, genes)], values=result.values[genes],
        gene_tree=gene_tree, tissue_tree=tissue_tree)
    return arranged, notes


def multi_tsv(result):
    """The numbers behind the plot: one line per tissue and transcript."""
    lines = [f"group\tsamples\ttranscript\tgene_symbol\tmean_TPM\tmedian_TPM\tfraction_TPM_above_{EXPRESSED:g}"]
    for i, group in enumerate(result.groups):
        for k, gene in enumerate(result.genes):
            lines.append(f"{group}\t{result.counts[i]}\t{gene}\t{result.symbols[k]}\t{result.mean[i, k]:g}\t"
                         f"{result.median[i, k]:g}\t{result.expressed[i, k]:.4g}")
    return "\n".join(lines) + "\n"


UNLABELLED = "unlabelled (not in plot)"   # tissue column of the per-sample TSVs


def tissue_column(sample, labels, tissue_wise):
    """
    The tissue column of the per-sample TSVs. If the species has tissue labels, only labelled
    samples are in the plot, so samples without a label are marked as such (they stay in the TSV:
    nothing is hidden). Without any labels all samples are plotted together: column left empty.
    """
    if not tissue_wise:
        return ""
    return labels.get(sample) or UNLABELLED


def multi_samples_tsv(result, labels):
    """Every sample's TPM for every transcript: one line per sample (as the single-ID TSV)."""
    lines = ["run_accession\ttissue\t" + "\t".join(result.labels())]
    for j, s in enumerate(result.samples):
        lines.append(f"{s}\t{tissue_column(s, labels, result.tissue_wise)}\t"
                     + "\t".join(f"{v:g}" for v in result.values[:, j]))
    return "\n".join(lines) + "\n"


def row_label(gene, symbol):
    """A transcript label: the ID upright and, if given, the gene symbol in italics in brackets."""
    parts = [TextArea(gene)]
    if symbol:
        parts.append(TextArea(f"({symbol})", textprops=dict(style="italic")))
    return HPacker(children=parts, sep=4, pad=0, align="baseline")


def draw_tree(fig, box, tree, orientation, n):
    """A dendrogram in its own small panel (box = [left, bottom, width, height] in inches)."""
    W, H = fig.get_size_inches()
    tax = fig.add_axes([box[0] / W, box[1] / H, box[2] / W, box[3] / H])
    dendrogram(tree, ax=tax, orientation=orientation, no_labels=True,
               link_color_func=lambda k: "#555555")
    # scipy puts the leaves at 5, 15, 25, ...: line them up with the rows / columns of the plot
    if orientation == "left":
        tax.set_ylim(10 * n, 0)                          # first leaf at the top, like row 1
    else:
        tax.set_xlim(0, 10 * n)
    tax.axis("off")


def multi_figure(result, stat="median", plot="heatmap", show_tree=False):
    """
    Heatmap or dot plot of several transcripts (in the order arrange() gave them). Layout:
      * transcripts down the left side ("ID (symbol)", symbol in italics), tissues across the
        TOP with their sample numbers, the colour bar at the BOTTOM;
      * show_tree: dendrograms of the clustered axes (left of the transcript labels, above the
        tissue labels), if that axis was clustered;
      * every cell is the same size, so the figure grows with the number of transcripts
        (taller) and tissues (wider) instead of squeezing the cells.
    """
    grid = (result.median if stat == "median" else result.mean).T     # transcripts x tissues
    frac = result.expressed.T
    col_labels = [f"{g} (n={n})" for g, n in zip(result.groups, result.counts)]
    n_rows, n_cols = grid.shape
    gene_tree = result.gene_tree if show_tree else None
    tissue_tree = result.tissue_tree if show_tree else None

    # Fixed layout in inches, so cells, labels and the colour bar keep their size for any
    # number of rows/columns (the empty edges are trimmed when the figure is saved).
    cell = 0.55                                          # one cell, in inches
    width = n_cols * cell
    height = n_rows * cell * (0.75 if plot == "heatmap" else 1)
    longest_col = max(len(c) for c in col_labels)
    rotate = n_cols > 1                                  # tissue names upright, unless only one
    longest_row = max(len(g) + (len(s) + 3 if s else 0) for g, s in zip(result.genes, result.symbols))
    tree_room = 1.0                                      # space for a dendrogram, in inches
    labels_w = 0.3 + 0.075 * longest_row                 # room for the transcript labels
    labels_h = 0.15 + (0.075 * longest_col if rotate else 0.3)   # room for the tissue labels
    left = labels_w + (tree_room if gene_tree is not None else 0)
    top = 0.7 + labels_h + (tree_room if tissue_tree is not None else 0)   # title, tree, labels
    bottom = 1.2                                         # colour bar + its label
    right = 2.2 if plot == "dots" else 0.4               # dot plot: room for the size legend
    W, H = left + width + right, bottom + height + top
    fig = Figure(figsize=(W, H))
    ax = fig.add_axes([left / W, bottom / H, width / W, height / H])
    bar_w = min(max(width, 2.2), 3.5)                    # colour bar: centred below the plot
    cax = fig.add_axes([(left + (width - bar_w) / 2) / W, 0.65 / H, bar_w / W, 0.15 / H])
    if gene_tree is not None:                            # left of the transcript labels
        draw_tree(fig, [0.1, bottom, tree_room - 0.15, height], gene_tree, "left", n_rows)
    if tissue_tree is not None:                          # above the tissue labels
        draw_tree(fig, [left, bottom + height + labels_h, width, tree_room - 0.15],
                  tissue_tree, "top", n_cols)
    norm = LogNorm(vmin=TPM_MIN, vmax=TPM_MAX, clip=True)
    clipped = np.clip(grid, TPM_MIN, TPM_MAX)            # 0 TPM can't go on a log scale

    if plot == "heatmap":
        image = ax.imshow(clipped, cmap=TPM_CMAP, norm=norm, aspect="auto")
        ax.set_xticks(np.arange(n_cols + 1) - 0.5, minor=True)       # thin white lines between cells
        ax.set_yticks(np.arange(n_rows + 1) - 0.5, minor=True)
        ax.grid(which="minor", color="white", linewidth=1)
        ax.tick_params(which="minor", length=0)
        size = 8 if n_cols <= 20 else 7
        for i in range(n_rows):
            for j in range(n_cols):
                ax.text(j, i, f"{grid[i, j]:.2f}", ha="center", va="center", fontsize=size)
        for side in ax.spines.values():
            side.set_visible(False)
    else:
        cols, rows = np.meshgrid(np.arange(n_cols), np.arange(n_rows))
        biggest = (cell * 72 * 0.9) ** 2                 # circle of 90 % of a cell, in points^2
        # scatter's size is an AREA, so the area (not the width) grows with the fraction
        image = ax.scatter(cols.ravel(), rows.ravel(), s=biggest * np.maximum(frac.ravel(), 0.02),
                           c=clipped.ravel(), cmap=TPM_CMAP, norm=norm,
                           edgecolors="#888888", linewidths=0.5)
        ax.set_xlim(-0.5, n_cols - 0.5)
        ax.set_ylim(n_rows - 0.5, -0.5)                  # first row at the top
        for side in ax.spines.values():
            side.set_visible(False)
        # size legend: what 0, 0.25, 0.5, 0.75 and 1 look like
        for k, f in enumerate((0, 0.25, 0.5, 0.75, 1)):
            ax.scatter([], [], s=biggest * max(f, 0.02), c="white", edgecolors="#555555",
                       linewidths=0.8, label=f"{f:g}")
        ax.legend(title=f"Fraction of samples\nwith TPM > {EXPRESSED:g}", loc="upper left",
                  bbox_to_anchor=(1.02, 1), frameon=False, labelspacing=3.4, borderpad=1,
                  handletextpad=1.2, fontsize=9, title_fontsize=9)

    ax.xaxis.tick_top()                                  # tissue names (n = samples) on top
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(col_labels, rotation=90 if rotate else 0)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([])                               # drawn below, to put symbols in italics
    ax.tick_params(length=0)
    for k, (gene, symbol) in enumerate(zip(result.genes, result.symbols)):
        ax.add_artist(AnnotationBbox(row_label(gene, symbol), xy=(0, k),
                                     xycoords=("axes fraction", "data"), xybox=(-6, 0),
                                     boxcoords="offset points", box_alignment=(1, 0.5),
                                     frameon=False, pad=0, annotation_clip=False))

    bar = fig.colorbar(image, cax=cax, orientation="horizontal")   # below the plot
    bar.set_ticks([1e-3, 1e0, 1e3])
    bar.minorticks_off()
    bar.set_label(f"Gene expression ({stat} TPM)")

    title = italic_species(result.species.display_name)
    if result.transcripts == "repr":
        title += " (primary transcripts)"
    if result.removed:
        title += f"\n{result.removed} {result.outliers} outlier samples removed"
    if not result.tissue_wise:
        title += "\nno tissue labels: all samples as one group"
    fig.text((left + width / 2) / W, 1 - 0.1 / H, title, ha="center", va="top", fontsize=11)
    return fig


# =================================================================== PCA plot =======
def pca_file_names(level="none"):
    """("pca.tsv", "pca_variance.txt") for "none", ("pca_1SD.tsv", "pca_variance_1SD.txt") for "1SD", ..."""
    suffix = f"_{level}" if level in OUTLIER_LEVELS else ""
    return f"pca{suffix}.tsv", f"pca_variance{suffix}.txt"


def pca_dir(sp, transcripts="all"):
    """Where build_cache.py puts the PCA files of this transcript set."""
    return in_set(cache_dir(sp), transcripts)


def load_pca(sp, level="none", transcripts="all"):
    """(rows, variance) of the precomputed PCA of this outlier level, or None if not available."""
    pca_name, variance_name = pca_file_names(level)
    folder = pca_dir(sp, transcripts)
    if not (folder / pca_name).is_file():
        return None
    with open(folder / pca_name, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    variance = [float(x) for x in (folder / variance_name).read_text().split()]
    return rows, variance


def pca_figure(sp, rows, variance, all_rows=None, removed=0, level="none", transcripts="all"):
    """
    Your do_pca.py plot: PC1 vs PC2, one colour per tissue, legend on the right.
    all_rows = the rows of the "none" PCA (all samples): colours are assigned from them,
    so a tissue keeps the same colour whichever toggle level is chosen.
    """
    tissues = list(dict.fromkeys(r["tissue"] for r in (all_rows or rows)))   # unique, in file order
    # Glasbey palette: the first 10 colours are the usual tab10 ones, then up to 256
    # maximally different colours, so no two tissues share a colour
    palette = cc.glasbey_category10
    color_map = {t: tuple(palette[i % len(palette)]) for i, t in enumerate(tissues)}

    fig = Figure(figsize=(10, 7))
    ax = fig.subplots()
    for tissue in tissues:
        pts = [r for r in rows if r["tissue"] == tissue]
        if not pts:                       # every sample of this tissue was an outlier
            continue
        ax.scatter([float(r["PC1"]) for r in pts], [float(r["PC2"]) for r in pts],
                   label=tissue, color=color_map[tissue],
                   s=100, alpha=0.7, edgecolor="black", linewidth=0.5)
    ax.set_xlabel(f"PC1 ({variance[0] * 100:.2f}% variance)", fontsize=13)
    ax.set_ylabel(f"PC2 ({variance[1] * 100:.2f}% variance)", fontsize=13)
    title = f"Global PCA of Gene Expression by Tissue Type\n{italic_species(sp.display_name, bold=True)}"
    if transcripts != "all":
        title += f" ({TRANSCRIPT_SETS[transcripts]['label'].lower()})"
    if removed:
        title += f"\n({removed} outlier samples beyond {level} removed before PCA)"
    ax.set_title(title, fontsize=15, fontweight="bold", pad=20)
    ax.legend(title="Tissue", bbox_to_anchor=(1.05, 1), loc="upper left", frameon=True, fontsize=10)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    return fig


# ===================================================================== export =======
def figure_bytes(fig, fmt, dpi):
    """Render a figure to PNG or SVG bytes (in memory, nothing written to disk)."""
    if fmt == "png":
        # keep very wide plots (many tissues) below ~20000 px so 600 dpi can't explode
        dpi = min(dpi, 20000 / fig.get_figwidth())
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, dpi=dpi, bbox_inches="tight")
    return buf.getvalue()