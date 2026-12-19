"""
coexp.py  --  co-expression analysis (no web code in here; testable from a Python shell).

THE METHOD = coexp3.py v0.25 (Boas Pucker; fast Spearman version), without annotation/NCBI:
  For a candidate transcript and EVERY other transcript of the chosen expression file
  (.tpms.tsv or .repr.tpms.tsv), over ALL samples of that file (labelled or not):
    Spearman r; p-value as in scipy's spearmanr; Bonferroni: p_adj = min(p x number of
    transcripts, 1). Co-expressed if  r > R_CUT  and  p_adj < P_CUT  and the transcript's
    TPM summed over all samples > EXP_CUT. Sorted by r, highest first (like the script:
    sorted ascending, then reversed). The page shows the first TOP_N, the TSV all of them.
  Only offered for files with at least MIN_SAMPLES samples.

WHY IT IS FAST
  Spearman's r = Pearson's r on ranks. build_cache.py ranks every transcript ONCE (ties =
  average rank, like spearmanr), centres each rank row and divides it by its length, and
  stores the result (coexp_ranks.npy). r of a candidate with all transcripts is then one
  matrix multiplication on that file, read via a memory map (nothing loaded into Python).

MISSING VALUES (NaN) -- exactly as in the script:
  * a transcript with a missing value never appears as a RESULT: the script sums its TPMs
    including the NaN, the sum is NaN, and "NaN > EXP_CUT" is false.
  * a CANDIDATE with missing values: the script uses, for every pair, only the samples where
    both have a value = the candidate's non-missing samples. For this case the raw values are
    stored (coexp_values.npy, only for files that contain missing values) and the ranking is
    redone on those samples, then the same fast multiplication.

FILES in the cache folder of each transcript set (cache/<Species>/<version>/ or .../repr/),
only when the file has >= MIN_SAMPLES samples:
  coexp_ranks.npy    transcripts x samples, prepared rank rows (64-bit)
  coexp_total.npy    TPM summed over all samples, per transcript (NaN if a value is missing)
  coexp_values.npy   the raw TPM values (64-bit) -- only if some value is missing
  genes.txt          transcript IDs (row order)
"""

import fcntl
import re
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import stats

from . import annotation as an
from . import expression as ex
from .search import JOBS_DIR

R_CUT = 0.65            # the script's defaults
P_CUT = 0.05
EXP_CUT = 5
MIN_SAMPLES = 30        # co-expression is offered only for files with at least this many samples
TOP_N = 100             # rows shown per candidate on the page (the TSV has all)
MAX_IDS = 5             # candidates per request
MAX_INPUT = 10_000      # characters of pasted / uploaded text
MAX_RUNNING = 2         # co-expression calculations at once on the whole VM
WAIT_SECONDS = 25       # how long a request waits for a free slot before "busy, try again"

RANKS, TOTAL, VALUES = "coexp_ranks.npy", "coexp_total.npy", "coexp_values.npy"


# ============================================================ used by build_cache.py =====
def prepare(matrix):
    """Rank every row once (ties = average rank, like spearmanr), centre it, divide by its length."""
    ranks = stats.rankdata(matrix, axis=1)                  # rows with a missing value -> all NaN
    ranks -= ranks.mean(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):    # constant rows: 0 / 0 = NaN, like spearmanr
        ranks /= np.sqrt((ranks ** 2).sum(axis=1, keepdims=True))
    return ranks


def write_tables(out, matrix):
    """Write the co-expression files of one transcript set (matrix = genes x samples, 64-bit)."""
    if matrix.shape[1] < MIN_SAMPLES:
        return f"{matrix.shape[1]} samples, no co-expression (< {MIN_SAMPLES})"
    np.save(out / TOTAL, matrix.sum(axis=1))
    incomplete = int(np.isnan(matrix).any(axis=1).sum())
    if incomplete:                                          # needed only for candidates with missing values
        np.save(out / VALUES, matrix)
    np.save(out / RANKS, prepare(matrix))
    return f"co-expression ready ({incomplete} transcripts with missing values)"


# ================================================================ used by the website =====
def available(sp, transcripts):
    """True if the co-expression files of this transcript set exist."""
    return (ex.pca_dir(sp, transcripts) / RANKS).is_file()


def n_samples(sp, transcripts):
    """Number of samples in this transcript set's file (from the cache)."""
    path = ex.pca_dir(sp, transcripts) / RANKS
    if path.is_file():
        return np.load(path, mmap_mode="r").shape[1]
    samples = ex.cache_dir(sp) / "samples.txt"              # all transcripts: known even below the minimum
    return len(samples.read_text().split()) if transcripts == "all" and samples.is_file() else None


@lru_cache(maxsize=32)
def _id_tables(folder, stamp):
    """IDs of one transcript set: list, ID -> row, normalized keys for forgiving matching."""
    genes = (Path(folder) / "genes.txt").read_text().splitlines()
    return genes, {g: i for i, g in enumerate(genes)}, [(ex.normalize(g), g) for g in genes]


def id_tables(sp, transcripts):
    folder = ex.pca_dir(sp, transcripts)
    return _id_tables(str(folder), (folder / "genes.txt").stat().st_mtime)


# -------------------------------------------------------------------- input ---------------
ID_RE = re.compile(r"^[A-Za-z0-9_.:|][A-Za-z0-9_.:|-]{0,99}$")     # no spaces, quotes, < > = + @ ; not starting with -


def parse_ids(text, max_ids=MAX_IDS, max_input=MAX_INPUT):
    """
    Pasted / uploaded text -> (ids, errors). One ID per line; anything after a tab is ignored
    (as in coexp3.py); blank lines are ignored; duplicates are removed.
    Nothing in the text is ever executed or used as a file name: valid IDs are only looked up.
    max_ids / max_input: the limits of the tab using it (Coexpression: 5 IDs, Expression: 50).
    """
    text = text or ""
    if len(text) > max_input:
        return [], [f"The input is too long (more than {max_input:,} characters). At most {max_ids} IDs are allowed."]
    if "\x00" in text or "�" in text:
        return [], ["The input contains unreadable characters. Is it a plain text file?"]
    ids, invalid = [], []
    for line in text.splitlines():
        value = line.split("\t")[0].strip()
        if not value:
            continue
        if not ID_RE.match(value):
            invalid.append(value[:40] + ("..." if len(value) > 40 else ""))
        elif value not in ids:
            ids.append(value)
    errors = []
    if invalid:
        errors.append("Not valid IDs (only letters, digits and . _ - : | are allowed, 1-100 characters): "
                      + ", ".join(invalid[:5]) + (" ..." if len(invalid) > 5 else ""))
    if not ids and not invalid:
        errors.append("Please enter at least one transcript ID.")
    if len(ids) > max_ids:
        errors.append(f"At most {max_ids} IDs can be analysed at once (found {len(ids)}).")
    return ids, errors


def resolve_ids(sp, transcripts, ids):
    """
    Typed IDs -> [(typed, real ID or None, suggestions)]. Exact match first, otherwise the
    forgiving matching of the Expression tab (case and punctuation ignored, part of an ID).
    """
    genes, index, keys = id_tables(sp, transcripts)
    resolved = []
    for typed in ids:
        if typed in index:
            resolved.append((typed, typed, []))
        else:
            real = ex.resolve_gene(keys, typed)
            resolved.append((typed, real, [] if real else ex.match_ids(keys, typed, 5)))
    return resolved


# -------------------------------------------------------------------- slots ---------------
class Busy(Exception):
    """All co-expression slots stayed taken for WAIT_SECONDS."""


def acquire_slot():
    """
    One of MAX_RUNNING slots, shared by all website workers (a lock on a small file, as for the
    sequence search; the operating system frees it if a process dies). Waits up to WAIT_SECONDS.
    """
    JOBS_DIR.mkdir(parents=True, exist_ok=True)
    deadline = time.time() + WAIT_SECONDS
    while True:
        for i in range(MAX_RUNNING):
            fh = open(JOBS_DIR / f".coexp_slot{i}.lock", "w")
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return fh                                   # keep it open = keep the slot
            except BlockingIOError:
                fh.close()
        if time.time() > deadline:
            raise Busy()
        time.sleep(0.5)


# -------------------------------------------------------------------- analysis ------------
def p_values(r, n):
    """Two-sided p-values of Spearman's r from n values, the same formula as scipy's spearmanr."""
    dof = n - 2
    with np.errstate(divide="ignore", invalid="ignore"):
        t = r * np.sqrt((dof / ((r + 1.0) * (1.0 - r))).clip(0))
    return 2 * stats.t.sf(np.abs(t), dof)


def _correlations(folder, rows):
    """r of each candidate row with all transcripts: (genes x candidates r, n samples per candidate)."""
    ranks = np.load(folder / RANKS, mmap_mode="r")          # opens, does not read
    candidates = np.array(ranks[rows])                      # candidates x samples
    complete = ~np.isnan(candidates).any(axis=1)
    r = np.full((ranks.shape[0], len(rows)), np.nan)
    n = np.full(len(rows), ranks.shape[1])
    if complete.any():                                      # the fast path: one multiplication
        with np.errstate(invalid="ignore"):
            r[:, complete] = np.clip(ranks @ candidates[complete].T, -1.0, 1.0)   # clip like np.corrcoef
    for k in np.flatnonzero(~complete):                     # candidate with missing values (rare)
        values = np.load(folder / VALUES, mmap_mode="r")
        keep = ~np.isnan(values[rows[k]])                   # the candidate's non-missing samples
        n[k] = int(keep.sum())
        sub = prepare(np.array(values[:, keep]))            # re-rank all transcripts on those samples
        with np.errstate(invalid="ignore"):
            r[:, k] = np.clip(sub @ sub[rows[k]], -1.0, 1.0)
        del sub
    return r, n


def coexpressed(sp, transcripts, real_ids):
    """
    {real ID: (rows, number passing)} with rows = [(ID, r, adjusted p), ...] sorted like the
    script (all of them; the page shows the first TOP_N). Raises Busy if the VM is busy.
    """
    folder = ex.pca_dir(sp, transcripts)
    genes, index, _ = id_tables(sp, transcripts)
    rows = [index[g] for g in real_ids]
    slot = acquire_slot()
    try:
        r, n = _correlations(folder, rows)
    finally:
        slot.close()                                        # free the slot
    total = np.load(folder / TOTAL)
    number_of_genes = float(len(genes))
    results = {}
    for k, gene in enumerate(real_ids):
        p_adj = np.minimum(p_values(r[:, k], n[k]) * number_of_genes, 1.0)   # Bonferroni, capped at 1
        with np.errstate(invalid="ignore"):
            keep = ~np.isnan(r[:, k]) & (total > EXP_CUT) & (r[:, k] > R_CUT) & (p_adj < P_CUT)
        keep[rows[k]] = False                               # not the candidate itself
        hits = np.flatnonzero(keep)
        order = hits[np.argsort(r[hits, k], kind="stable")[::-1]]   # like sorted(...)[::-1] in the script
        results[gene] = [(genes[i], float(r[i, k]), float(p_adj[i])) for i in order]
    return results


def coexp_tsv(results, annot=None):
    """annot = annotation table (Primary only): adds the 4 functional annotation columns (of each partner)."""
    extra = ("\t" + "\t".join(an.TSV_HEADER)) if annot else ""
    lines = ["candidate\ttranscript_id\tspearman_r\tadjusted_p_value" + extra]
    for candidate, rows in results.items():
        for g, r, p in rows:
            ann = ("\t" + "\t".join(an.lookup(annot, g).tsv())) if annot else ""
            lines.append(f"{candidate}\t{g}\t{r:.10g}\t{p:.6g}" + ann)
    return "\n".join(lines) + "\n"