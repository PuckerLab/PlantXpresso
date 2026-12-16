"""
markers.py  --  tissue-wise marker genes (no web code in here; like expression.py, you can
import and test it from a plain Python shell).

THE METHOD (from marker_gene_optimizer.py, without the train/validation split)
  For one species, transcript set and outlier level:
    1. median TPM of every gene in every tissue (labelled samples only; outliers removed)
    2. only "effective" tissues are used: at least MIN_SAMPLES samples. The analysis needs
       at least MIN_TISSUES effective tissues, otherwise it is not offered.
    3. a gene is a marker of tissue T at cutoff R (2x, 3x, 4x or 5x) if
         median TPM in T >= MIN_TPM                       (the true median, no +1)
         (median_T + 1) / (median_other + 1) > R          for EVERY other effective tissue
       min ratio  = the smallest of these ratios (= vs the second-highest tissue)
       mean ratio = their mean
    4. tau (tissue specificity, 0 = equal everywhere, 1 = one tissue only), from the
       (median + 1) values of all effective tissues:   sum(1 - x_i / x_max) / (n - 1)
    5. markers are sorted by tau (highest first), then min ratio, then ID.

WHY IT IS FAST
  Steps 3-5 only need the small genes x tissues table of medians from step 1.
  build_cache.py computes that table once per species / transcript set / outlier level
  (files below); the website then applies any cutoff in milliseconds.

FILES in the cache folder of each transcript set (cache/<Species>/<version>/ or .../repr/)
  genes.txt                    gene / transcript IDs, one per line (row order of the table)
  tissue_counts.tsv            tissue <tab> number of samples, for ALL labelled tissues
  tissue_medians.npy           genes x effective tissues, median TPM (64-bit);
                               columns = the tissues of tissue_counts.tsv with >= MIN_SAMPLES,
                               in file order. Missing when there are < MIN_TISSUES of them.
  tissue_counts_1SD.tsv, tissue_medians_1SD.npy, ...   the same without the 1SD outliers, ...
"""

from dataclasses import dataclass

import numpy as np

from . import annotation as an
from . import expression as ex

MIN_TPM = 10            # a marker needs a median TPM of at least this in its tissue
MIN_SAMPLES = 3         # a tissue needs at least this many samples to be used ("effective")
MIN_TISSUES = 3         # the analysis needs at least this many effective tissues
RATIOS = (2, 3, 4, 5)   # the cutoffs users can choose (2 = more than 2x higher than every other tissue)


def file_names(level="none"):
    """("tissue_counts.tsv", "tissue_medians.npy") for "none", "..._1SD..." for "1SD", ..."""
    suffix = f"_{level}" if level in ex.OUTLIER_LEVELS else ""
    return f"tissue_counts{suffix}.tsv", f"tissue_medians{suffix}.npy"


# ============================================================ used by build_cache.py =====
def tissue_medians(matrix, samples, labels, dropped=frozenset()):
    """
    Step 1 + 2. matrix = genes x samples, samples = column names, labels = {run: tissue},
    dropped = outlier samples to leave out.
    Returns (counts, medians):
      counts  = [(tissue, number of samples), ...] for every labelled tissue, largest first
      medians = genes x effective tissues (in counts order), or None if < MIN_TISSUES
    """
    columns = {}                                       # tissue -> column numbers of its samples
    for j, s in enumerate(samples):
        if s in labels and s not in dropped:           # unlabelled samples are never used
            columns.setdefault(labels[s], []).append(j)
    counts = sorted(((t, len(c)) for t, c in columns.items()), key=lambda x: (-x[1], x[0]))
    effective = [t for t, n in counts if n >= MIN_SAMPLES]
    if len(effective) < MIN_TISSUES:
        return counts, None
    medians = np.empty((matrix.shape[0], len(effective)), dtype=np.float64)
    for k, tissue in enumerate(effective):
        part = np.nan_to_num(matrix[:, columns[tissue]])      # this tissue's samples, missing -> 0
        medians[:, k] = np.median(part, axis=1)
        del part
    return counts, medians


def write_tables(out, level, counts, medians):
    """Save the result of tissue_medians() into the cache folder `out`."""
    counts_name, medians_name = file_names(level)
    (out / counts_name).write_text("".join(f"{t}\t{n}\n" for t, n in counts))
    if medians is not None:
        np.save(out / medians_name, medians)


# ================================================================ used by the website =====
@dataclass
class MarkerData:
    genes: list            # IDs, row order of medians
    counts: list           # [(tissue, n samples)] all labelled tissues, largest first
    tissues: list          # the effective tissues = columns of medians
    medians: np.ndarray    # genes x effective tissues (None if fewer than MIN_TISSUES)

    @property
    def small_tissues(self):
        """Labelled tissues left out because they have fewer than MIN_SAMPLES samples."""
        return [(t, n) for t, n in self.counts if n < MIN_SAMPLES]

    @property
    def n_samples(self):
        return dict(self.counts)


def load(sp, level="none", transcripts="all"):
    """The precomputed tables of one species / outlier level / transcript set, or None."""
    folder = ex.pca_dir(sp, transcripts)                # cache folder of this transcript set
    counts_name, medians_name = file_names(level)
    if not (folder / counts_name).is_file():
        return None
    counts = [(t, int(n)) for t, n in (line.split("\t") for line in
                                        (folder / counts_name).read_text().splitlines() if line)]
    tissues = [t for t, n in counts if n >= MIN_SAMPLES]
    medians, genes = None, []
    if (folder / medians_name).is_file():
        medians = np.load(folder / medians_name)
        genes = (folder / "genes.txt").read_text().splitlines()
    return MarkerData(genes, counts, tissues, medians)


def tau_scores(medians):
    """Step 4 for every gene at once (your calculate_tau, on median + 1)."""
    x = medians.astype(np.float64) + 1
    x_max = x.max(axis=1, keepdims=True)
    return (1 - x / x_max).sum(axis=1) / (x.shape[1] - 1)


def find_markers(data, tissue, ratio):
    """
    Steps 3-5 for one tissue: [(ID, tau, min ratio, mean ratio), ...] best first.
    Uses (median + 1) for the ratios, so a tissue with median 0 can't divide by zero.
    """
    k = data.tissues.index(tissue)
    x = data.medians.astype(np.float64) + 1
    others = [i for i in range(x.shape[1]) if i != k]
    ratios = x[:, [k]] / x[:, others]                    # genes x other tissues
    min_ratio, mean_ratio = ratios.min(axis=1), ratios.mean(axis=1)
    passing = (data.medians[:, k] >= MIN_TPM) & (min_ratio > ratio)
    tau = tau_scores(data.medians)
    rows = [(data.genes[i], float(tau[i]), float(min_ratio[i]), float(mean_ratio[i]))
            for i in np.flatnonzero(passing)]
    rows.sort(key=lambda r: (-r[1], -r[2], r[0]))       # tau, then min ratio (both high first), then ID
    return rows


def markers_tsv(results, annot=None):
    """
    [(tissue, rows), ...] -> TSV text; a tissue column is added when there are several tissues.
    annot = annotation table (Primary only): adds the 4 functional annotation columns.
    """
    several = len(results) > 1
    extra = ("\t" + "\t".join(an.TSV_HEADER)) if annot else ""
    lines = [("tissue\t" if several else "") + "transcript_id\ttau\tmin_ratio\tmean_ratio" + extra]
    for tissue, rows in results:
        for gene, tau, mn, mean in rows:
            ann = ("\t" + "\t".join(an.lookup(annot, gene).tsv())) if annot else ""
            lines.append((f"{tissue}\t" if several else "") + f"{gene}\t{tau:.4f}\t{mn:.4f}\t{mean:.4f}" + ann)
    return "\n".join(lines) + "\n"