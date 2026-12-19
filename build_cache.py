"""
build_cache.py  --  prepares the fast expression files and the PCA for every species.

Run it after new data arrives (cron does this, see INSTRUCTIONS), or by hand:
    cd ~/plantxpresso && ./venv/bin/python build_cache.py
    ./venv/bin/python build_cache.py Lotus_japonicus      # just one species

For each species in the catalog (its CURRENT version only):
  1. skip it if the cache was built from exactly the same input files (sources.txt)
  2. read <Species>.tpms.tsv (all transcripts)          -> expr.npy, genes.txt, samples.txt
     and the same from <Species>.repr.tpms.tsv (primary)  -> repr/expr.npy, repr/genes.txt, ...
  3. read the tissue labels and compute the PCA          -> pca.tsv, pca_variance.txt
     and, if the species has Outlier_labels.tsv, one PCA per outlier level WITHOUT those
     samples                                              -> pca_1SD.tsv, pca_variance_1SD.txt, ...
  4. the same PCAs from <Species>.repr.tpms.tsv (primary transcripts), with the outlier
     labels in <metadata>/repr/Outlier_labels.tsv        -> repr/pca.tsv, repr/pca_1SD.tsv, ...
  5. for the marker gene tab, per transcript set and outlier level: the median TPM of
     every gene in every tissue (see app/markers.py)  -> tissue_counts.tsv, tissue_medians.npy,
                                                         repr/genes.txt, ...
  6. for the stably expressed transcripts tab, per transcript set and outlier level: CV,
     max fold change, SD log2 and mean TPM per tissue (see app/stable.py) -> stable.npz, ...
  7. for the co-expression tab, per transcript set (files with >= 30 samples): every transcript
     ranked once and prepared (see app/coexp.py)       -> coexp_ranks.npy, coexp_total.npy, ...
  8. build the DIAMOND protein database from <Species>.pep.fasta (never .repr) -> pep.dmnd
  9. swap the new folder in place of the old one (the website never sees a half-built cache)
Afterwards, cache folders of old versions / removed species are deleted, and
sequence-search job folders older than 7 days are deleted.

Only reads from /vol/data/datasets; writes only to CACHE_DIR (and deletes old jobs).
"""

import os
import shutil
import subprocess
import sys
import time

import numpy as np
import polars as pl
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from app.catalog import catalog
from app.expression import (CACHE_DIR, OUTLIER_LEVELS, TRANSCRIPT_SETS, cache_dir, has_outliers, in_set,
                            outlier_path, outlier_samples, pca_file_names, read_tissue_labels,
                            tissue_metadata_path, tpm_path)
from app import coexp, markers, stable
from app.search import DATABASE_NAME, DIAMOND, cleanup_old_jobs


DIAMOND_TIMEOUT = 3600   # seconds; a normal proteome takes about a minute. Longer = something is wrong
                         # with the .pep.fasta: DIAMOND is stopped and the species gets no sequence search.
# SKIP="Species1 Species2" (in the environment): leave these species out of this build,
# e.g. while their files are being fixed. Their existing cache stays as it is.
SKIP = set(os.environ.get("SKIP", "").split())

# Change this number when the cache layout changes: every species is then rebuilt once.
CACHE_FORMAT = "7"        # 2 = PCA per outlier level, 3 = + primary transcripts (repr/), 4 = + marker tables,
                          # 5 = + stable transcript tables, TPMs read at full (64-bit) precision,
                          # 6 = + co-expression rank tables, 7 = + gene lookup files for primary transcripts


def fingerprint(paths):
    """
    One line per input file: name, size, modification time ('missing' if absent).
    Only the file NAME is used (not the full path), so moving or renaming the data
    folder doesn't make every species look changed.
    """
    lines = []
    for p in paths:
        if p.is_file():
            st = p.stat()
            lines.append(f"{p.name}\t{st.st_size}\t{st.st_mtime}")
        else:
            lines.append(f"{p.name}\tmissing")
    return f"cache format {CACHE_FORMAT}\n" + "\n".join(lines) + "\n"


def compute_pca(matrix, samples, labels, out, dropped=frozenset(), level="none"):
    """
    Same steps as your do_pca.py:
      keep samples with a tissue label (all samples if there are no labels),
      leave out the `dropped` samples (the outliers of this level; none for "none"),
      keep genes with mean TPM >= 1, log2(TPM + 1), z-score per gene, PCA with 10 PCs.
    Everything is computed from the kept samples only, so outliers have no influence.
    """
    labelled = [j for j, s in enumerate(samples) if s in labels]
    cols = labelled if labelled else list(range(len(samples)))
    cols = [j for j in cols if samples[j] not in dropped]
    X = np.nan_to_num(matrix[:, cols])                       # genes x chosen samples, missing -> 0
    X = X[X.mean(axis=1) >= 1]                               # expressed genes only
    X = np.log2(X + 1)
    if X.shape[0] < 2 or X.shape[1] < 3:
        return f"PCA {level} skipped (fewer than 3 samples or 2 expressed genes)"

    Z = StandardScaler().fit_transform(X.T)                  # samples x genes, z-scored
    n_pcs = min(10, Z.shape[0], Z.shape[1])
    pca = PCA(n_components=n_pcs, random_state=0)            # random_state: same result every run
    pcs = pca.fit_transform(Z)

    pca_name, variance_name = pca_file_names(level)          # pca.tsv or pca_1SD.tsv, ...
    with open(out / pca_name, "w") as fh:
        fh.write("sample_id\ttissue\t" + "\t".join(f"PC{k + 1}" for k in range(n_pcs)) + "\n")
        for row, j in zip(pcs, cols):
            tissue = labels.get(samples[j], "no tissue label")
            fh.write(f"{samples[j]}\t{tissue}\t" + "\t".join(f"{v:.6g}" for v in row) + "\n")
    (out / variance_name).write_text("\n".join(f"{v:.6g}" for v in pca.explained_variance_ratio_) + "\n")
    return f"PCA {level}: {len(cols)} samples x {X.shape[0]} genes"


def build_diamond_db(pep, out):
    """`diamond makedb`: turns the protein FASTA into DIAMOND's fast-search format."""
    if not pep.is_file():
        return "no .pep.fasta, no sequence search"
    if shutil.which(DIAMOND) is None:
        return "DIAMOND not installed, no sequence search"
    db = out / DATABASE_NAME
    try:
        subprocess.run([DIAMOND, "makedb", "--in", str(pep), "--db", str(db), "--quiet"],
                       check=True, capture_output=True, timeout=DIAMOND_TIMEOUT)
    except subprocess.TimeoutExpired:                    # DIAMOND is stopped by subprocess.run
        db.unlink(missing_ok=True)                       # no half-written database
        return f"DIAMOND took longer than {DIAMOND_TIMEOUT} s - check the .pep.fasta; no sequence search"
    except subprocess.CalledProcessError as e:
        db.unlink(missing_ok=True)
        message = (e.stderr or b"").decode(errors="replace").strip().splitlines()
        return f"DIAMOND failed ({message[-1][:200] if message else 'no message'}) - check the .pep.fasta; no sequence search"
    return "DIAMOND db built"


def read_tpms(path):
    """A .tpms.tsv -> (gene IDs, sample names, genes x samples 64-bit matrix), or None if empty."""
    df = pl.read_csv(path, separator="\t", null_values=["NA", "NaN", ""])
    genes = df[:, 0].cast(pl.Utf8).to_list()                 # first column = gene IDs
    samples = [c.strip() for c in df.columns[1:]]
    if not genes or not samples:
        return None
    # 64-bit: the analyses use the full decimals of the file (expr.npy is saved as 32-bit below)
    matrix = df.select(pl.all().exclude(df.columns[0]).cast(pl.Float64)).to_numpy()
    return genes, samples, matrix


def all_pcas(sp, transcripts, matrix, samples, labels, out):
    """The PCA with all samples + one per outlier level (if this set has outlier labels)."""
    out.mkdir(parents=True, exist_ok=True)
    notes = [compute_pca(matrix, samples, labels, out)]                  # "none": all samples
    if labels and has_outliers(sp, transcripts):
        for level in OUTLIER_LEVELS:
            dropped = outlier_samples(sp, level, transcripts)
            notes.append(compute_pca(matrix, samples, labels, out, dropped, level))
    return f"{transcripts}: " + "; ".join(notes)


def all_marker_tables(sp, transcripts, matrix, samples, labels, out):
    """Median TPM per tissue (markers.py step 1) with all samples + per outlier level."""
    if not labels:
        return "no tissue labels, no marker tables"
    levels = ["none"] + (list(OUTLIER_LEVELS) if has_outliers(sp, transcripts) else [])
    notes = []
    for level in levels:
        dropped = outlier_samples(sp, level, transcripts)          # empty set for "none"
        counts, medians = markers.tissue_medians(matrix, samples, labels, dropped)
        markers.write_tables(out, level, counts, medians)
        n_eff = sum(n >= markers.MIN_SAMPLES for _, n in counts)
        notes.append(f"{level}: {n_eff} effective tissues" + ("" if medians is not None else " (too few)"))
    return "markers " + ", ".join(notes)


def all_stable_tables(sp, transcripts, matrix, samples, labels, out):
    """CV, fold change, SD log2, mean per tissue (stable.py steps 1-3), all samples + per level."""
    if not labels:
        return "no tissue labels, no stable tables"
    levels = ["none"] + (list(OUTLIER_LEVELS) if has_outliers(sp, transcripts) else [])
    notes = []
    for level in levels:
        tables = stable.stable_tables(matrix, samples, labels, outlier_samples(sp, level, transcripts))
        stable.write_tables(out, level, tables, matrix.shape[0])
        notes.append(f"{level}: {len(tables)} tissues")
    return "stable " + ", ".join(notes)


def build_species(sp):
    tpms = tpm_path(sp, "all")                               # <Species>.tpms.tsv
    pep = sp.folder / f"{sp.name}.pep.fasta"                 # the full file, not .repr
    meta = tissue_metadata_path(sp)
    final = cache_dir(sp)
    if not tpms.is_file():
        return "no .tpms.tsv - skipped"

    # every input file of every transcript set: a new or changed file = rebuild
    inputs = [pep, meta] + [p for t in TRANSCRIPT_SETS for p in (tpm_path(sp, t), outlier_path(sp, t))]
    sources = fingerprint(inputs)
    if (final / "sources.txt").is_file() and (final / "sources.txt").read_text() == sources:
        return "up to date"

    # Build into <version>.tmp, swap in at the end
    tmp = final.with_name(final.name + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)

    labels = read_tissue_labels(meta)
    pca_notes = []
    for transcripts in TRANSCRIPT_SETS:                      # "all", then "repr"
        path = tpm_path(sp, transcripts)
        if not path.is_file():
            pca_notes.append(f"{transcripts}: no {path.name}")
            continue
        data = read_tpms(path)
        if data is None:
            if transcripts == "all":
                shutil.rmtree(tmp)
                return "empty or malformed .tpms.tsv - skipped"
            pca_notes.append(f"{transcripts}: empty or malformed {path.name}")
            continue
        genes, samples, matrix = data
        out = in_set(tmp, transcripts)                       # tmp itself, or tmp/repr
        out.mkdir(parents=True, exist_ok=True)
        # the gene lookup files of the Expression tab (and the ID lists of the other tabs)
        np.save(out / "expr.npy", np.ascontiguousarray(matrix, dtype=np.float32))
        (out / "genes.txt").write_text("\n".join(genes) + "\n")
        (out / "samples.txt").write_text("\n".join(samples) + "\n")
        if transcripts == "all":
            summary = f"{len(genes)} genes x {len(samples)} samples"
        pca_notes.append(all_pcas(sp, transcripts, matrix, samples, labels, out))
        pca_notes.append(all_marker_tables(sp, transcripts, matrix, samples, labels, out))
        pca_notes.append(all_stable_tables(sp, transcripts, matrix, samples, labels, out))
        pca_notes.append(f"{transcripts}: " + coexp.write_tables(out, matrix))
        del data, matrix                                     # free memory before the next set
    pca_note = " | ".join(pca_notes)
    db_note = build_diamond_db(pep, tmp)
    (tmp / "sources.txt").write_text(sources)                # written last = "build complete"

    old = final.with_name(final.name + ".old")
    shutil.rmtree(old, ignore_errors=True)
    if final.exists():
        final.rename(old)
    tmp.rename(final)
    shutil.rmtree(old, ignore_errors=True)
    return f"built: {summary}, {len(labels)} labelled; {pca_note}; {db_note}"


def remove_stale(species):
    """Delete cache folders of versions/species that are no longer current."""
    if not CACHE_DIR.is_dir():
        return
    for sp_dir in CACHE_DIR.iterdir():
        current = species.get(sp_dir.name)
        for v_dir in sp_dir.iterdir():
            if current is None or v_dir.name != current.version:
                shutil.rmtree(v_dir, ignore_errors=True)
                print(f"removed old cache {v_dir}")
        if not any(sp_dir.iterdir()):
            sp_dir.rmdir()


def main(only):
    species = catalog.get().species
    names = only or sorted(species)
    for name in names:
        if name not in species:
            print(f"{name}: not in catalog")
            continue
        if name in SKIP:
            print(f"{name}: in SKIP list - not built this time (old cache kept)", flush=True)
            continue
        start = time.time()
        try:
            msg = build_species(species[name])
        except Exception as e:                               # one bad file must not stop the rest
            msg = f"ERROR {type(e).__name__}: {e}"
        print(f"{name} {species[name].version}: {msg} ({time.time() - start:.1f}s)", flush=True)
    if not only:
        remove_stale(species)
        print(f"deleted {cleanup_old_jobs()} search job(s) older than 7 days")


if __name__ == "__main__":
    main(sys.argv[1:])