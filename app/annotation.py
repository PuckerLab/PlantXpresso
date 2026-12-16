"""
annotation.py  --  functional annotation of PRIMARY transcripts (no web code in here).

Only the primary transcripts (.repr.pep.fasta) were annotated, so the analysis tabs show
annotations only with "Primary only" (main.py passes them only for transcripts=repr).

FILES (same version layout as the expression data):
  <ANNOTATION_DIR>/Mercator_annotation/<Species>/<A#E#>/<Species>.tsv
      Sequence <tab> Category name <tab> Functional hierarchy <tab> Swiss-Prot annotation
      * rows may stop after 2 or 3 columns: the missing ones are read as empty
      * Category "not annotated"  -> category, hierarchy and Swiss-Prot are all None
      * any other empty value      -> None (e.g. a real Mercator bin without a Swiss-Prot match)
      * several bins are separated by ";" (shown: the first + "n more"; TSV: everything)
  <ANNOTATION_DIR>/Araport11_annotation/<Species>/<A#E#>/<Species>.tsv
      ID <tab> Anno, Anno = "SYMBOL;name;AGI" or "name;AGI"
      (a primary transcript without a line has no unique Araport11 match -> None)
  InterProScan_annotation/ is not used yet.

The files are read when first needed and kept in memory until they change on disk.
"""

import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

ANNOTATION_DIR = Path(os.environ.get("PLANTX_ANNOTATION_DIR",
                                     "/vol/data/datasets/PlantXpresso_Functional_Annotation"))
SOURCES = {"mercator": "Mercator_annotation", "araport": "Araport11_annotation"}
TSV_HEADER = ["Mercator_category", "Mercator_functional_hierarchy", "SwissProt_annotation",
              "Araport11_annotation"]


@dataclass
class Annotation:
    category: str = None       # Mercator category name(s), as in the file
    hierarchy: str = None      # Mercator functional hierarchy (or hierarchies), as in the file
    swissprot: str = None      # Swiss-Prot annotation from the Mercator file
    araport: str = None        # the Araport11 line, e.g. "NAC001;NAC domain containing protein 1;AT1G01010"

    # ---- for the compact table cells ----------------------------------------------------
    @property
    def categories(self):
        """Mercator bins as a list (several are separated by ";")."""
        return [c.strip() for c in self.category.split(";")] if self.category else []

    @property
    def top_level(self):
        """First level of the (first) hierarchy, e.g. "Photosynthesis"."""
        return self.hierarchy.split(";")[0].split(">")[0].strip() if self.hierarchy else None

    @property
    def araport_symbol(self):
        """Gene symbol of the Araport11 line ("" if the line has none, e.g. "name;AGI")."""
        parts = self.araport.split(";") if self.araport else []
        return parts[0].strip() if len(parts) >= 3 else ""

    @property
    def araport_name(self):
        """Description of the Araport11 line, without symbol and AGI."""
        if not self.araport:
            return None
        parts = self.araport.split(";")
        if len(parts) >= 3:
            return ";".join(parts[1:-1]).strip()
        return parts[0].strip()

    def tsv(self):
        """The four TSV columns, in full; "None" where there is nothing."""
        return [v if v else "None" for v in (self.category, self.hierarchy, self.swissprot, self.araport)]


NO_ANNOTATION = Annotation()                 # transcript not in the files: everything None


def _path(sp, source):
    return ANNOTATION_DIR / SOURCES[source] / sp.name / sp.version / f"{sp.name}.tsv"


def _read_mercator(path):
    table = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        fh.readline()                                       # header line
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts[0].strip():
                continue
            parts += [""] * (4 - len(parts))                # rows with only 2 or 3 columns
            seq_id, category, hierarchy, swissprot = (p.strip() for p in parts[:4])
            if category == "not annotated":
                category = hierarchy = swissprot = ""
            table[seq_id] = (category or None, hierarchy or None, swissprot or None)
    return table


def _read_araport(path):
    table = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        fh.readline()                                       # header line
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0].strip() and parts[1].strip():
                table[parts[0].strip()] = parts[1].strip()
    return table


@lru_cache(maxsize=16)
def _load(mercator, araport, stamps):
    """{transcript ID: Annotation}; `stamps` = modification times, so a changed file is re-read."""
    m = _read_mercator(Path(mercator)) if mercator else {}
    a = _read_araport(Path(araport)) if araport else {}
    return {i: Annotation(*m.get(i, (None, None, None)), a.get(i)) for i in set(m) | set(a)}


def annotations(sp):
    """{transcript ID: Annotation} of a species' current version, or None if it has no annotation files."""
    paths = {s: _path(sp, s) for s in SOURCES}
    present = {s: p for s, p in paths.items() if p.is_file()}
    if not present:
        return None
    return _load(str(present.get("mercator", "")), str(present.get("araport", "")),
                 tuple(p.stat().st_mtime for p in present.values()))


def lookup(table, transcript_id):
    """The Annotation of one transcript (all None if it is not in the files)."""
    return table.get(transcript_id, NO_ANNOTATION)


def available(sp):
    """True if the species' current version has at least one annotation file."""
    return any(_path(sp, s).is_file() for s in SOURCES)
