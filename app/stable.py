"""
stable.py  --  stably expressed transcripts (putative reference transcripts), per tissue.
(No web code in here; like expression.py and markers.py, you can test it from a Python shell.)

THE METHOD, for one species, transcript set, outlier level and tissue:
  1. the tissue needs at least MIN_SAMPLES labelled samples (after outlier removal)
  2. a transcript is considered if, across the tissue's samples,
       TPM >= MIN_TPM in at least MIN_FRACTION of the samples   (80 %)
       TPM > 0 in every sample
  3. for every considered transcript (sample SD = divided by n - 1):
       CV (%)          = SD(TPM) / mean(TPM) * 100
       max fold change = max(TPM) / min(TPM)
       SD log2         = SD(log2(TPM))                       (no +1: every TPM is > 0)
       mean TPM        = mean(TPM)
  4. ranking: CV ascending, ties -> max fold change ascending, ties -> SD log2 ascending,
     all compared at full precision. Exact ties on all three keep the order of the TPM file.
     "top50": the first TOP_N.   "cv25": every transcript with CV < CV_LIMIT, same order.

WHY IT IS FAST
  build_cache.py computes steps 2-3 once per species / transcript set / outlier level and
  stores the numbers of the considered transcripts; the website only sorts and cuts them.

FILE in the cache folder of each transcript set (cache/<Species>/<version>/ or .../repr/)
  stable.npz, stable_1SD.npz, ...  for every tissue with >= MIN_SAMPLES samples:
      rows<i>  row numbers (in genes.txt) of the considered transcripts
      cv<i>, fc<i>, sdlog<i>, mean<i>   their measures
      tissues  the tissue names (i = position in this list), n_genes = all transcripts
  Sample counts per tissue: tissue_counts*.tsv (shared with markers.py).
"""

from dataclasses import dataclass

import numpy as np

from . import annotation as an
from . import expression as ex
from . import markers

MIN_SAMPLES = 10        # a tissue needs at least this many samples
MIN_TPM = 10            # ... and a transcript TPM >= this ...
MIN_FRACTION = 0.8      # ... in at least this fraction of the samples (and TPM > 0 in all)
TOP_N = 50              # "Rank by CV (%) (top 50)"
CV_LIMIT = 25           # "Filter by CV (< 25%) threshold"
RANKINGS = {"top50": f"Rank by CV (%) (top {TOP_N})", "cv25": f"Filter by CV (< {CV_LIMIT}%) threshold"}


def file_name(level="none"):
    """stable.npz for "none", stable_1SD.npz for "1SD", ..."""
    return f"stable_{level}.npz" if level in ex.OUTLIER_LEVELS else "stable.npz"


# ============================================================ used by build_cache.py =====
def stable_tables(matrix, samples, labels, dropped=frozenset()):
    """
    Steps 1-3 for every tissue with >= MIN_SAMPLES samples.
    Returns {tissue: dict(rows=..., cv=..., fc=..., sdlog=..., mean=...)}.
    """
    columns = {}                                       # tissue -> column numbers of its samples
    for j, s in enumerate(samples):
        if s in labels and s not in dropped:           # unlabelled samples are never used
            columns.setdefault(labels[s], []).append(j)
    tables = {}
    for tissue, cols in sorted(columns.items()):
        if len(cols) < MIN_SAMPLES:
            continue
        x = np.nan_to_num(matrix[:, cols].astype(np.float64))     # genes x this tissue's samples
        passing = ((x >= MIN_TPM).mean(axis=1) >= MIN_FRACTION) & (x > 0).all(axis=1)
        rows = np.flatnonzero(passing)
        x = x[rows]
        mean = x.mean(axis=1)
        sd = x.std(axis=1, ddof=1)                     # ddof=1: sample SD, divided by n - 1
        tables[tissue] = dict(rows=rows.astype(np.int32), cv=sd / mean * 100,
                              fc=x.max(axis=1) / x.min(axis=1),
                              sdlog=np.log2(x).std(axis=1, ddof=1), mean=mean)
        del x
    return tables


def write_tables(out, level, tables, n_genes):
    """Save the result of stable_tables() as one .npz file in the cache folder `out`."""
    arrays = {"tissues": np.array(list(tables), dtype=str), "n_genes": np.array(n_genes)}
    for i, table in enumerate(tables.values()):
        for key, values in table.items():
            arrays[f"{key}{i}"] = values
    np.savez(out / file_name(level), **arrays)


# ================================================================ used by the website =====
@dataclass
class StableData:
    counts: list           # [(tissue, n samples)] all labelled tissues, largest first
    tissues: list          # tissues with >= MIN_SAMPLES samples (the ones that can be chosen)
    n_genes: int           # number of transcripts in the expression file
    npz: object            # the opened stable*.npz
    genes: list            # IDs, row order of the expression file

    @property
    def n_samples(self):
        return dict(self.counts)


def load(sp, level="none", transcripts="all"):
    """The precomputed tables of one species / outlier level / transcript set, or None."""
    folder = ex.pca_dir(sp, transcripts)
    counts_name, _ = markers.file_names(level)
    path = folder / file_name(level)
    if not (folder / counts_name).is_file() or not path.is_file():
        return None
    counts = [(t, int(n)) for t, n in (line.split("\t") for line in
                                        (folder / counts_name).read_text().splitlines() if line)]
    npz = np.load(path)
    tissues = [str(t) for t in npz["tissues"]]
    genes = (folder / "genes.txt").read_text().splitlines() if tissues else []
    return StableData(counts, tissues, int(npz["n_genes"]), npz, genes)


def ranked(data, tissue, ranking="top50"):
    """
    Step 4: [(ID, CV %, max fold change, SD log2, mean TPM), ...] best first, and the
    number of transcripts that passed the expression filter.
    """
    i = data.tissues.index(tissue)
    rows, cv, fc, sdlog, mean = (data.npz[f"{k}{i}"] for k in ("rows", "cv", "fc", "sdlog", "mean"))
    order = np.lexsort((sdlog, fc, cv))        # last key = main key: CV, then fold change, then SD log2
    if ranking == "cv25":
        order = order[cv[order] < CV_LIMIT]
    else:
        order = order[:TOP_N]
    result = [(data.genes[rows[k]], float(cv[k]), float(fc[k]), float(sdlog[k]), float(mean[k]))
              for k in order]
    return result, len(rows)


def stable_tsv(rows, annot=None):
    """annot = annotation table (Primary only): adds the 4 functional annotation columns."""
    extra = ("\t" + "\t".join(an.TSV_HEADER)) if annot else ""
    lines = ["transcript_id\tCV_percent\tmax_fold_change\tSD_log2_TPM\tmean_TPM" + extra]
    for g, cv, fc, sd, m in rows:
        ann = ("\t" + "\t".join(an.lookup(annot, g).tsv())) if annot else ""
        lines.append(f"{g}\t{cv:.10g}\t{fc:.10g}\t{sd:.10g}\t{m:.10g}" + ann)
    return "\n".join(lines) + "\n"