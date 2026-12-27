"""
main.py  --  the PlantXpresso web application (FastAPI).

Every feature = one URL + one function below (+ optionally an HTML template).

Download levels: "species", "family", "order" (and "all" = whole collection, command line only).
For every level the user gets two options:
  * Browser:      /download/{level}/{name}   -> one compressed .tar.gz, built on the fly
  * Command line: /cli/{level}/{name}        -> a page with ready-to-copy wget commands that
                                                fetch the individual files listed by
                                                /manifest/{level}/{name} (resumable, no
                                                compression work for the server)
Both accept ?types=tpms&types=cds ... to choose file types (none given = all types).

Tabs (the bar under the header; add a tab = one line in TABS + its route + template):
  /                                       Home tab: welcome + News and Updates (app/news.py)
  /download                               Download tab: browse order -> family -> species
  /contact                                Contact tab (text from the contact file, app/news.py)
  /metadata                               Metadata tab: the webserver metadata table
  /expression                             Expression tab: violin plot for one gene
  /pca                                    PCA tab: precomputed PCA of one species
  /search                                 Sequence search tab: DIAMOND blastp / blastx
  /markers                                Tissue specific markers tab
  /stable                                 Stably expressed transcripts tab
  /coexpression                           Coexpression analysis tab (POST = form, GET = result page)

Other routes:
  /species/{name}                         one species: files, metadata, older versions
  /files/{name}/{version}/{filename}      one single file
  /archive/{name}/{archive}               an older, archived version (e.g. A1E0.tar.gz)
  /metadata/download                      the webserver metadata table as a TSV file
  /expression/plot?species=&gene=&fmt=     the violin plot as png / svg, or the values as tsv
  /api/genes?species=&q=                  autocomplete: matching gene IDs (JSON list)
  /pca/plot?species=&fmt=                  the PCA plot as png / svg, or the coordinates as tsv
  /pca/outliers?species=&transcripts=     the outlier label file of one species (TSV)
  /markers/download?species=&tissue=&ratio=   the marker gene table(s) as TSV
  /stable/download?species=&tissue=&ranking=  the stable transcript table as TSV
  /coexpression/download?species=&ids=   all co-expressed transcripts as TSV (computed again)
Analysis pages and plots accept ?outliers=1SD|2SD|3SD (default none), see outlier_level(),
and (where the tab offers it) ?transcripts=all|repr (default all), see transcript_set().
  /search/{job_id}                        one search: queued / running / results
  /logo.png                               the site logo
  /news-logo.png                          the logo of the News and Updates section
  /api/species                            the catalog as JSON
  /status                                 health check + warnings
"""

import os
import re
import shutil
import subprocess
import threading
from pathlib import Path
from typing import List
from urllib.parse import quote, urlencode, urlparse

from fastapi import FastAPI, Form, HTTPException, Query, Request
from fastapi.responses import (FileResponse, HTMLResponse, PlainTextResponse, RedirectResponse,
                               Response, StreamingResponse)
from fastapi.templating import Jinja2Templates
from starlette.concurrency import run_in_threadpool

from . import annotation
from . import coexp
from . import expression as ex
from . import news
from . import markers as mk
from . import search
from . import stable as st
from . import visitors
from .catalog import DATA_DIR, FILE_TYPES, WEBSERVER_TSV, catalog, metadata_table

# ---- Settings (override with environment variables, see INSTRUCTIONS) -------------
LOGO_PATH = Path(os.environ.get("PLANTX_LOGO", "/vol/data/datasets/PlantXpresso_logo.png"))
NEWS_LOGO_PATH = Path(os.environ.get("PLANTX_NEWS_LOGO", "/vol/data/datasets/PlantXpresso_news_logo.png"))
# the credit line at the bottom of every page, shown after a "©" (set PLANTX_CREDIT in plantxpresso.env)
CREDIT = os.environ.get("PLANTX_CREDIT", "PlantXpresso")
PUBLIC_URL = os.environ.get("PLANTX_PUBLIC_URL", "").rstrip("/")   # only needed if CLI links look wrong
MAX_ARCHIVES = int(os.environ.get("PLANTX_MAX_ARCHIVES", "3"))      # parallel .tar.gz builds per worker

LEVELS = ("species", "family", "order", "all")

# The tab bar: (key, label, URL). To add a tab later: add a line here, a route, a template.
TABS = [
    ("home", "Home", "/"),
    ("download", "Download", "/download"),
    ("expression", "Expression analysis", "/expression"),
    ("pca", "PCA", "/pca"),
    ("markers", "Tissue specific markers", "/markers"),
    ("stable", "Stably expressed transcripts", "/stable"),
    ("coexpression", "Coexpression analysis", "/coexpression"),
    ("metadata", "Species metadata", "/metadata"),
    ("contact", "Contact", "/contact"),                  # keep this the last tab
]

app = FastAPI(title="PlantXpresso")
templates = Jinja2Templates(directory=Path(__file__).parent / "templates")


@app.middleware("http")
async def count_visitors(request: Request, call_next):
    """Visitor map (app/visitors.py): count a visitor when a page (HTML) is shown. Stores no IP address."""
    response = await call_next(request)
    if (request.method == "GET" and response.status_code == 200 and request.client
            and response.headers.get("content-type", "").startswith("text/html")):
        await run_in_threadpool(visitors.record, request.client.host)
    return response


# =============================================================== helpers ============
def render(request, template, active, **context):
    """
    Fill an HTML template. `active` = which tab is highlighted ("download", "metadata", ...).
    `base` = URL prefix, in case the site runs under a sub-path.
    """
    species = catalog.get().species
    context.update(request=request, base=request.scope.get("root_path", ""), file_types=FILE_TYPES,
                   tabs=TABS, active=active, credit=CREDIT,
                   # for the drop-down menus: which species can use which toggle option
                   #   outlier_species["all"] / ["repr"]: species with outlier labels for that set
                   #   repr_species: species that have a primary-transcript file (.repr.tpms.tsv)
                   outlier_species={t: {n for n, sp in species.items() if ex.has_outliers(sp, t)}
                                    for t in ex.TRANSCRIPT_SETS},
                   repr_species={n for n, sp in species.items() if ex.has_transcripts(sp, "repr")})
    # every page gets the toggle settings, so the toggle templates work on any (future) tab
    context.setdefault("outliers", "none")
    context.setdefault("outliers_ok", False)
    context.setdefault("transcripts", "all")
    context.setdefault("transcripts_ok", False)
    # functional annotation (Primary only, see annotation_for): the table, and the hint in All mode
    context.setdefault("annot", None)
    context.setdefault("annot_note", False)
    context["lookup"] = annotation.lookup
    return templates.TemplateResponse(request, template, context)


def public_base(request):
    # scheme + host from the request, plus the sub-path the site lives under ({{ base }})
    return PUBLIC_URL or f"{request.url.scheme}://{request.url.netloc}{request.scope.get('root_path', '')}"


def members_for(level, name):
    """The Species objects belonging to one download level, e.g. ('family', 'Fabaceae')."""
    cat = catalog.get()
    if level == "species":
        members = [cat.species[name]] if name in cat.species else []
    elif level == "family":
        members = cat.in_group(family=name)
    elif level == "order":
        members = cat.in_group(order=name)
    elif level == "all":
        members = list(cat.species.values())
    else:
        raise HTTPException(404, f"Unknown level '{level}'. Use one of {LEVELS}")
    if not members:
        raise HTTPException(404, f"No {level} called '{name}'")
    return sorted(members, key=lambda s: s.name)


def check_types(types):
    bad = [t for t in types if t not in FILE_TYPES]
    if bad:
        raise HTTPException(400, f"Unknown file type(s): {bad}. Allowed: {list(FILE_TYPES)}")
    return types


def archive_name(level, name, members, types):
    """e.g. Lotus_japonicus_A1E0  /  PlantXpresso_Fabaceae_tpms_cds"""
    stem = f"{name}_{members[0].version}" if level == "species" else f"PlantXpresso_{name}"
    if types and set(types) != set(FILE_TYPES):
        stem += "_" + "_".join(types)
    return stem


def file_url_path(sp, path):
    """URL path of one file: /files/<species>/<version>/<filename>"""
    return f"/files/{sp.name}/{sp.version}/{path.name}"


# ---- streaming .tar.gz (browser option) --------------------------------------------
_active = 0                      # .tar.gz downloads currently running in this worker
_active_lock = threading.Lock()  # so two threads don't change _active at the same moment


def stream_tar_gz(files, name):
    """
    Stream a .tar.gz to the browser while it is being created: no temporary file on disk,
    and the download starts immediately. At most MAX_ARCHIVES run at once per worker;
    beyond that users get a friendly "try again" message instead of everyone slowing down.
    """
    if not files:
        raise HTTPException(404, "No files match this selection.")
    if _active >= MAX_ARCHIVES:
        raise HTTPException(503, "Many downloads are running right now - please try again in a few "
                                 "minutes, or use the command-line download.")
    # paths inside the archive look like  Lotus_japonicus/A1E0/Lotus_japonicus.tpms.tsv
    rel_paths = [str(p.relative_to(DATA_DIR)) for p in files]
    compress = ["--use-compress-program=pigz -p 2"] if shutil.which("pigz") else ["-z"]
    cmd = ["tar", "-c", *compress, "-f", "-", "-C", str(DATA_DIR), "--", *rel_paths]

    def generate():
        global _active
        with _active_lock:
            _active += 1
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
        try:
            while chunk := proc.stdout.read(1024 * 1024):     # 1 MB at a time
                yield chunk
        finally:                                              # also runs if the user cancels
            if proc.poll() is None:
                proc.kill()
            proc.wait()
            with _active_lock:
                _active -= 1

    return StreamingResponse(
        generate(),
        media_type="application/gzip",
        headers={"Content-Disposition": f'attachment; filename="{name}.tar.gz"'},
    )


# ================================================================= pages ============
@app.get("/", response_class=HTMLResponse)
def home(request: Request):
    """Home tab: welcome + News and Updates (from the news file, re-read at every visit)
    + collection counts + visitor map."""
    return render(request, "home.html", "home", news_items=news.read_news(),
                  news_logo=NEWS_LOGO_PATH.is_file(), counts=collection_counts(),
                  extras=species_extras(),
                  world=visitors.world_map())


def collection_counts():
    """Live counts for the Home tab, from the catalog (= metadata TSV + synced folders, reloaded
    within 10 min of a change): only species users can download, each counted once (current version).
    Species without an Order / Family in the TSV are counted as species, but "Unassigned" is not
    counted as an order or family."""
    species = catalog.get().species.values()
    orders = {sp.order for sp in species} - {"Unassigned"}
    families = {sp.family for sp in species} - {"Unassigned"}
    return {"Orders": len(orders), "Families": len(families), "Species": len(species)}


def species_extras():
    """
    Home tab: how many species have tissue type metadata, how many have functional annotation,
    and how many species there are. Live like the counts: it checks each species' current
    version for a tissue metadata file and for at least one annotation file (Mercator or
    Araport11), so a newly synced folder is counted on the next page load.
    """
    species = list(catalog.get().species.values())
    return {"tissue": sum(1 for sp in species if ex.tissue_metadata_path(sp).is_file()),
            "annotation": sum(1 for sp in species if annotation.available(sp)),
            "total": len(species)}


@app.get("/contact", response_class=HTMLResponse)
def contact(request: Request):
    """Contact tab: read from the contact file (app/news.py, read_contact) at every visit."""
    return render(request, "contact.html", "contact", blocks=news.read_contact())


@app.get("/download", response_class=HTMLResponse)
def index(request: Request):
    cat = catalog.get()
    return render(request, "index.html", "download", tree=cat.tree, n_species=len(cat.species))


@app.get("/species/{name}", response_class=HTMLResponse)
def species_page(request: Request, name: str):
    sp = catalog.get().species.get(name)
    if sp is None:
        raise HTTPException(404, f"Species '{name}' not found")
    table = metadata_table.get()
    return render(request, "species.html", "download", sp=sp,
                  meta_columns=table.columns, meta_row=table.row_for(sp),
                  file_url=lambda p: file_url_path(sp, p))


@app.get("/metadata", response_class=HTMLResponse)
def metadata_page(request: Request):
    """Metadata tab: the whole webserver metadata table, searchable and sortable."""
    table = metadata_table.get()
    known = catalog.get().species
    rows = []
    for r in table.rows:
        name = table.species_name(r)
        sp = known.get(name)
        # (row, species name to link to or None, order, family): order and family from the catalog,
        # or from the row's own Order / Family columns for species without downloadable data
        rows.append((r, name if sp else None,
                     sp.order if sp else (r.get("Order") or "Unassigned"),
                     sp.family if sp else (r.get("Family") or "Unassigned")))
    return render(request, "metadata.html", "metadata",
                  columns=table.columns, key_column=table.key_column, rows=rows)


@app.get("/cli/{level}/{name}", response_class=HTMLResponse)
def cli_page(request: Request, level: str, name: str, types: List[str] = Query(default=[])):
    """Page with copy-paste wget commands for one level."""
    members = members_for(level, name)
    check_types(types)
    files = [p for sp in members for p in sp.files_of_types(types)]
    site = public_base(request)
    query = ("?" + urlencode([("types", t) for t in types])) if types else ""
    stem = "PlantXpresso_all" if level == "all" else archive_name(level, name, members, types)
    return render(
        request, "cli.html", "download",
        level=level, name=name, stem=stem, n_species=len(members), n_files=len(files),
        size_gb=sum(p.stat().st_size for p in files) / 1e9,
        types=[FILE_TYPES[t][1] for t in types] or ["all file types"],
        manifest_url=f"{site}/manifest/{level}/{quote(name)}{query}",
        metadata_url=f"{site}/metadata/download",
        # wget --cut-dirs: drop the leading "files/" (and any sub-path) from saved file paths
        cut_dirs=1 + len([p for p in urlparse(site).path.split("/") if p]),
    )


# ===================================================== expression + PCA tabs ========
def species_or_404(name):
    sp = catalog.get().species.get(name)
    if sp is None:
        raise HTTPException(404, f"Species '{name}' not found")
    return sp


def all_species():
    """Species for the drop-down menus, sorted by name."""
    return sorted(catalog.get().species.values(), key=lambda s: s.name)


def send(content, media_type, filename, download):
    """Return bytes to the browser; download=True makes it a "save as" file."""
    headers = {"Content-Disposition": f'attachment; filename="{filename}"'} if download else {}
    return Response(content, media_type=media_type, headers=headers)


MEDIA = {"png": "image/png", "svg": "image/svg+xml", "tsv": "text/tab-separated-values"}

# Expression tab, several transcripts: at most ex.MAX_TRANSCRIPTS IDs, and at most this many
# characters of pasted / loaded text (5,000 = 50 typical lines of ID, tab, symbol; it also keeps the
# page and plot addresses below the ~8,000 characters the SimpleVM proxy accepts).
MULTI_MAX_INPUT = 5000
# A gene symbol (optional 2nd column): letters, digits, space and . _ - : | / + ( ) '
# (no < > & $ ; quotes or other characters that could mean something to a browser, shell or plot).
SYMBOL_RE = re.compile(r"^[A-Za-z0-9 ._\-:|/+()']{1,40}$")


def parse_multi_input(text):
    """
    The ID list of the Expression tab (pasted or from a .tsv file) -> (ids, symbols, errors).
    Each line: a transcript ID, optionally followed by a TAB and a gene symbol:
        AT5G08640.1<TAB>FLS1
        AT1G01010.1
    The IDs (1st column) get the same checks as on the Coexpression tab (length of the text,
    unreadable characters, allowed characters, at most 30); the symbols are checked here.
    symbols = {ID: symbol} for the lines that have one. Nothing is executed or used as a file name.
    """
    ids, errors = coexp.parse_ids(text, ex.MAX_TRANSCRIPTS, MULTI_MAX_INPUT)
    if errors:
        return [], {}, errors
    symbols, bad, too_many = {}, [], []
    for line in text.splitlines():
        fields = [f.strip() for f in line.split("\t")]
        if not fields[0]:
            continue                                     # blank line
        if len(fields) > 2:
            too_many.append(fields[0])
        elif len(fields) == 2 and fields[1]:
            if SYMBOL_RE.match(fields[1]):
                symbols.setdefault(fields[0], fields[1])     # first symbol given for an ID wins
            else:
                bad.append(fields[1])
    if too_many:
        errors.append("These lines have more than 2 columns: " + ", ".join(too_many[:5])
                      + ". Use 1 column (transcript ID) or 2 (transcript ID, tab, gene symbol).")
    if bad:
        errors.append("Not valid gene symbols (only letters, digits, spaces and . _ - : | / + ( ) ' are "
                      "allowed, 1-40 characters): " + ", ".join(bad[:5]))
    return ([], {}, errors) if errors else (ids, symbols, [])


def transcript_set(sp, transcripts):
    """
    The transcript toggle of one page: "repr" (primary transcripts, .repr.tpms.tsv) if that
    was asked for AND this species has that file, otherwise "all" (.tpms.tsv).
    Like the outlier toggle, it lives only in the URL of a page (?transcripts=repr).
    """
    if transcripts == "repr" and sp is not None and ex.has_transcripts(sp, "repr"):
        return "repr"
    return "all"


def annotation_for(sp, transcripts):
    """
    (annotation table, show the hint) for an analysis page. Only primary transcripts were annotated,
    so the table is given only for transcripts="repr"; in All mode the page shows a one-line hint
    instead (if the species has annotation files at all).
    """
    if transcripts == "repr":
        return annotation.annotations(sp), False
    return None, annotation.available(sp)


def outlier_level(sp, outliers, transcripts="all"):
    """
    The outlier toggle of one page: "1SD", "2SD" or "3SD" if that was asked for AND this
    species has outlier labels for this transcript set, otherwise "none" (= use all samples).
    The toggle value lives only in the URL of a page (?outliers=1SD), and the tab links
    carry no ?outliers=..., so every tab starts at "none" and tabs never share the setting.
    """
    if outliers in ex.OUTLIER_LEVELS and sp is not None and ex.has_outliers(sp, transcripts):
        return outliers
    return "none"


def gene_block(sp, gene, outliers="none", transcripts="all"):
    """
    Everything the shared gene block (_gene_block.html) needs: the expression result
    and its statistics table. Used by the Expression tab and by search results.
    """
    result = ex.gene_expression(sp, gene, outliers, transcripts)  # raises LookupError if not found
    stats = [("All samples", ex.summary(result.values))]
    if result.tissue_wise:
        stats += [(label, ex.summary(values)) for label, values in result.groups]
    return {"result": result, "stats": stats}


def multi_block(sp, text, outliers, transcripts, stat="median", gene_order="input",
                tissue_order="alpha", standardize=False):
    """
    Several transcripts (Expression tab, "Multiple"): check the text, find the IDs, summarise.
    Returns what expression.html needs: the result (or None), the IDs that were not found
    (with suggestions), and error messages.
    """
    block = {"multi": None, "multi_missing": [], "multi_errors": [], "multi_notes": []}
    typed, symbols, errors = parse_multi_input(text)                   # checks the text
    if errors:
        block["multi_errors"] = errors
        return block
    try:
        found = ex.resolve_many(sp, typed, transcripts)
        genes = {}                                       # real ID -> symbol, found ones, no repeats
        for t, real, _ in found:
            if real and real not in genes:
                genes[real] = symbols.get(t, "")
        block["multi_missing"] = [(t, sug) for t, real, sug in found if not real]
        if genes:
            block["multi"] = ex.multi_expression(sp, list(genes), outliers, transcripts,
                                                 list(genes.values()))
            # only for the notes (e.g. "clustering needs at least 3 ..."): the plot and the
            # downloads arrange the transcripts themselves, from the order given here
            block["multi_notes"] = ex.arrange(block["multi"], stat, gene_order, tissue_order,
                                              standardize)[1]
        else:
            block["multi_errors"] = ["None of these IDs were found in this species."]
    except LookupError as e:
        block["multi_errors"] = [str(e)]
    return block


def choice(value, allowed):
    """value if it is one of the allowed options, otherwise the first (default) option."""
    return value if value in allowed else allowed[0]


@app.get("/expression", response_class=HTMLResponse)
def expression_page(request: Request, species: str = "", gene: str = "", scale: bool = False,
                    outliers: str = "none", transcripts: str = "all", mode: str = "single",
                    ids: str = Query("", max_length=MULTI_MAX_INPUT * 2), stat: str = "median",
                    plot: str = "heatmap", order: str = "input", tissue_order: str = "alpha",
                    dendrogram: bool = False, zscore: bool = False):
    """
    Expression tab.
      mode=single: one gene (gene=...)       -> stats + violin plot + downloads
      mode=multi : up to 50 IDs (ids=...)    -> heatmap or dot plot of mean/median TPM per tissue
                   order / tissue_order: how transcripts / tissues are ordered (clustering possible
                   on both); dendrogram=true: show the trees of the clustered axes;
                   zscore=true: cluster on z-scored log2(TPM + 1) values (pattern only)
    Without input: just the form. transcripts / outliers: the two toggles (as on the other tabs).
    """
    mode = choice(mode, ("single", "multi"))
    context = dict(species_list=all_species(), species=species, gene=gene.strip(), scale=scale,
                   result=None, stats=[], error=None, suggestions=[], mode=mode, ids=ids,
                   stat=choice(stat, ex.STATS), plot=choice(plot, ex.PLOTS),
                   order=choice(order, ex.GENE_ORDERS), tissue_order=choice(tissue_order, ex.TISSUE_ORDERS),
                   dendrogram=dendrogram, zscore=zscore, max_transcripts=ex.MAX_TRANSCRIPTS, max_input=MULTI_MAX_INPUT,
                   multi=None, multi_missing=[], multi_errors=[], multi_notes=[], **search_form())
    if species:
        sp = species_or_404(species)
        t = transcript_set(sp, transcripts)
        context.update(transcripts=t, transcripts_ok=ex.has_transcripts(sp, "repr"),
                       outliers=outlier_level(sp, outliers, t), outliers_ok=ex.has_outliers(sp, t))
        if mode == "single" and gene.strip():
            try:
                context.update(gene_block(sp, gene.strip(), context["outliers"], t))
                context["gene"] = context["result"].gene     # the real ID, if the typed one was resolved
            except LookupError as e:
                context["error"] = str(e)
                context["suggestions"] = ex.suggest_genes(sp, gene.strip(), transcripts=t)
        elif mode == "multi" and ids.strip():
            context.update(multi_block(sp, ids, context["outliers"], t, context["stat"],
                                       context["order"], context["tissue_order"], zscore))
    return render(request, "expression.html", "expression", **context)


@app.get("/api/genes")
def api_genes(species: str, q: str = "", transcripts: str = "all"):
    """
    Autocomplete (Expression and Coexpression tabs): up to 20 IDs of this species matching what was
    typed (anywhere in the ID, ignoring case and punctuation). The browser calls this while the user
    types. transcripts=repr: IDs of the primary-transcript file instead of all transcripts.
    """
    sp = catalog.get().species.get(species)
    if sp is None:
        return []
    if transcript_set(sp, transcripts) == "all":
        return ex.suggest_genes(sp, q)
    try:                                                 # primary transcripts: their own ID list
        return ex.match_ids(coexp.id_tables(sp, "repr")[2], q)
    except FileNotFoundError:                            # cache not built yet for this set
        return []


@app.get("/expression/plot")
def expression_plot(species: str, gene: str, fmt: str = "png", dpi: int = 110,
                    scale: bool = False, download: bool = False, outliers: str = "none",
                    transcripts: str = "all"):
    sp = species_or_404(species)
    if fmt not in MEDIA:
        raise HTTPException(400, "fmt must be png, svg or tsv")
    t = transcript_set(sp, transcripts)
    level = outlier_level(sp, outliers, t)
    try:
        result = ex.gene_expression(sp, gene, level, t)
    except LookupError as e:
        raise HTTPException(404, str(e))
    stem = f"{sp.name}_{sp.version}_{result.gene}_expression"
    if t == "repr":
        stem += "_primary"
    if level != "none":
        stem += f"_no_{level}_outliers"
    if fmt == "tsv":   # the numbers behind the plot: one line per sample
        labels = ex.read_tissue_labels(ex.tissue_metadata_path(sp))
        lines = ["run_accession\ttissue\tTPM"] + [
            f"{s}\t{ex.tissue_column(s, labels, result.tissue_wise)}\t{v:g}"
            for s, v in zip(result.samples, result.values)]
        content = "\n".join(lines) + "\n"
    else:
        content = ex.figure_bytes(ex.violin_figure(result, scale), fmt, min(dpi, 600))
    return send(content, MEDIA[fmt], f"{stem}.{fmt}", download)


@app.get("/expression/multiplot")
def expression_multiplot(species: str, ids: str = Query(..., max_length=MULTI_MAX_INPUT * 2),
                         fmt: str = "png", dpi: int = 110, download: bool = False,
                         outliers: str = "none", transcripts: str = "all", stat: str = "median",
                         plot: str = "heatmap", values: str = "summary", order: str = "input",
                         tissue_order: str = "alpha", dendrogram: bool = False, zscore: bool = False):
    """
    The multi-transcript plot (or its numbers). ids = the real IDs, one per line (the page
    passes the IDs it found, each with its symbol after a tab if one was given).
    values=samples (with fmt=tsv): every sample instead of the summary.
    order / tissue_order / dendrogram / zscore: as on the page; the TSVs follow the same order.
    """
    sp = species_or_404(species)
    if fmt not in MEDIA:
        raise HTTPException(400, "fmt must be png, svg or tsv")
    t = transcript_set(sp, transcripts)
    level = outlier_level(sp, outliers, t)
    stat, plot = choice(stat, ex.STATS), choice(plot, ex.PLOTS)
    order, tissue_order = choice(order, ex.GENE_ORDERS), choice(tissue_order, ex.TISSUE_ORDERS)
    genes, symbols, errors = parse_multi_input(ids)
    if errors:
        raise HTTPException(400, " ".join(errors))
    try:
        result = ex.multi_expression(sp, genes, level, t, [symbols.get(g, "") for g in genes])
        result, _ = ex.arrange(result, stat, order, tissue_order, zscore)   # transcript / tissue order
    except LookupError as e:
        raise HTTPException(404, str(e))
    stem = f"{sp.name}_{sp.version}_{len(genes)}_transcripts"
    if t == "repr":
        stem += "_primary"
    if level != "none":
        stem += f"_no_{level}_outliers"
    if fmt == "tsv" and values == "samples":
        content = ex.multi_samples_tsv(result, ex.read_tissue_labels(ex.tissue_metadata_path(sp)))
        stem += "_per_sample"
    elif fmt == "tsv":
        content = ex.multi_tsv(result)
    else:
        content = ex.figure_bytes(ex.multi_figure(result, stat, plot, dendrogram), fmt, min(dpi, 600))
        stem += f"_{stat}_{plot}"
    return send(content, MEDIA[fmt], f"{stem}.{fmt}", download)


def pca_missing_reason(sp, level, transcripts="all"):
    """Why there is no PCA for this species / outlier level / transcript set: a message for the user."""
    folder = ex.cache_dir(sp)
    built = folder / "sources.txt"                       # written last by build_cache.py
    if not built.is_file():
        return f"The PCA for {sp.display_name} is still being prepared. Please try again later."
    if not ex.pca_dir(sp, transcripts).is_dir():         # built before this transcript set existed
        return (f"The PCA of {ex.TRANSCRIPT_SETS[transcripts]['label'].lower()} for {sp.display_name} "
                "is still being prepared. Please try again later.")
    if level != "none" and ex.outlier_path(sp, transcripts).stat().st_mtime > built.stat().st_mtime:
        return (f"The PCA without {level} outliers for {sp.display_name} is still being prepared "
                "(new outlier labels). Please try again later.")
    samples = set((folder / "samples.txt").read_text().split())
    labels = ex.read_tissue_labels(ex.tissue_metadata_path(sp))
    if not labels:                                       # no labels: build_cache.py uses all samples
        return f"No PCA for {sp.display_name}: too few samples ({len(samples)} samples, at least 3 are needed)."
    labelled = {s for s in samples if s in labels}
    if level == "none":
        return (f"No PCA for {sp.display_name}: too few labelled samples "
                f"({len(labelled)} labelled samples, at least 3 are needed).")
    left = len(labelled - ex.outlier_samples(sp, level, transcripts))
    return (f"No PCA for {sp.display_name} without {level} outliers: too few labelled samples left "
            f"({left} labelled samples after removing the outliers, at least 3 are needed).")


@app.get("/pca", response_class=HTMLResponse)
def pca_page(request: Request, species: str = "", outliers: str = "none", transcripts: str = "all"):
    context = dict(species_list=all_species(), species=species, pca=None, error=None)
    if species:
        sp = species_or_404(species)
        t = transcript_set(sp, transcripts)
        level = outlier_level(sp, outliers, t)
        context.update(transcripts=t, transcripts_ok=ex.has_transcripts(sp, "repr"),
                       outliers=level, outliers_ok=ex.has_outliers(sp, t))
        full, pca = ex.load_pca(sp, "none", t), ex.load_pca(sp, level, t)   # all samples / chosen level
        if full is None or pca is None:
            context["error"] = pca_missing_reason(sp, "none" if full is None else level, t)
        else:
            rows, variance = pca
            context["pca"] = dict(n_samples=len(rows), removed=len(full[0]) - len(rows),
                                  n_tissues=len({r["tissue"] for r in rows}),
                                  variance=[v * 100 for v in variance])
    return render(request, "pca.html", "pca", **context)


@app.get("/pca/plot")
def pca_plot(species: str, fmt: str = "png", dpi: int = 110, download: bool = False,
             outliers: str = "none", transcripts: str = "all"):
    sp = species_or_404(species)
    if fmt not in MEDIA:
        raise HTTPException(400, "fmt must be png, svg or tsv")
    t = transcript_set(sp, transcripts)
    level = outlier_level(sp, outliers, t)
    full, pca = ex.load_pca(sp, "none", t), ex.load_pca(sp, level, t)   # all samples / chosen level
    if full is None or pca is None:
        raise HTTPException(404, pca_missing_reason(sp, "none" if full is None else level, t))
    rows, variance = pca
    stem = (f"{sp.name}_{sp.version}_PCA" + ("_primary_transcripts" if t == "repr" else "")
            + (f"_no_{level}_outliers" if level != "none" else ""))
    if fmt == "tsv":   # the precomputed coordinates of this level, exactly as stored
        pca_name, _ = ex.pca_file_names(level)
        return send((ex.pca_dir(sp, t) / pca_name).read_bytes(), MEDIA["tsv"], f"{stem}.tsv", download)
    fig = ex.pca_figure(sp, rows, variance, full[0], len(full[0]) - len(rows), level, t)
    content = ex.figure_bytes(fig, fmt, min(dpi, 600))
    return send(content, MEDIA[fmt], f"{stem}.{fmt}", download)


@app.get("/pca/outliers")
def pca_outliers_file(species: str, transcripts: str = "all"):
    """The outlier label file (run_accession, 1SD_outlier, 2SD_outlier, 3SD_outlier)."""
    sp = species_or_404(species)
    t = transcript_set(sp, transcripts)
    if not ex.has_outliers(sp, t):
        raise HTTPException(404, "No outlier labels for this species")
    name = f"{sp.name}_{sp.version}" + ("_primary_transcripts" if t == "repr" else "") + "_outlier_labels.tsv"
    return FileResponse(ex.outlier_path(sp, t), media_type="text/tab-separated-values", filename=name)


# ======================================================= marker genes tab ===========
ALL_TISSUES = "ALL_TISSUES"      # value of the "All tissue types" choice in the tissue drop-down


def marker_data(sp, level, transcripts):
    """(MarkerData, None) if marker genes can be computed, otherwise (None, message for the user)."""
    name = sp.display_name
    if not ex.read_tissue_labels(ex.tissue_metadata_path(sp)):
        return None, f"No marker genes for {name}: this species has no tissue labels."
    data = mk.load(sp, level, transcripts)
    if data is None:                                     # cache not (re)built yet for this setting
        return None, f"The marker gene tables for {name} are still being prepared. Please try again later."
    if data.medians is None:
        setting = f" without {level} outliers" if level != "none" else ""
        n_eff = sum(n >= mk.MIN_SAMPLES for _, n in data.counts)
        labelled = ", ".join(f"{t} ({n})" for t, n in data.counts)
        return None, (f"No marker genes for {name}{setting}: only {n_eff} tissue type(s) have at least "
                      f"{mk.MIN_SAMPLES} samples, at least {mk.MIN_TISSUES} are needed. "
                      f"Labelled samples per tissue type: {labelled}.")
    return data, None


def marker_results(data, tissue, ratio):
    """[(tissue, marker rows), ...] for one tissue or for all effective tissues."""
    chosen = data.tissues if tissue == ALL_TISSUES else [tissue]
    return [(t, mk.find_markers(data, t, ratio)) for t in chosen]


def marker_settings(sp, outliers, transcripts, ratio):
    """Check the toggles of the marker tab: (transcript set, outlier level, ratio)."""
    t = transcript_set(sp, transcripts)
    return t, outlier_level(sp, outliers, t), ratio if ratio in mk.RATIOS else mk.RATIOS[0]


@app.get("/markers", response_class=HTMLResponse)
def markers_page(request: Request, species: str = "", tissue: str = "", ratio: int = 2,
                 outliers: str = "none", transcripts: str = "all"):
    """Tissue specific markers tab: species, tissue, toggles -> table(s) of marker genes."""
    context = dict(species_list=all_species(), species=species, tissue="", ratio=ratio,
                   ratios=mk.RATIOS, all_tissues=ALL_TISSUES, data=None, results=[], error=None,
                   note=None, min_tpm=mk.MIN_TPM, min_samples=mk.MIN_SAMPLES, min_tissues=mk.MIN_TISSUES)
    if species:
        sp = species_or_404(species)
        t, level, ratio = marker_settings(sp, outliers, transcripts, ratio)
        context.update(transcripts=t, transcripts_ok=ex.has_transcripts(sp, "repr"),
                       outliers=level, outliers_ok=ex.has_outliers(sp, t), ratio=ratio)
        data, error = marker_data(sp, level, t)
        annot, annot_note = annotation_for(sp, t)
        context.update(data=data, error=error, annot=annot, annot_note=annot_note)
        if data is not None and tissue:
            if tissue == ALL_TISSUES or tissue in data.tissues:
                context.update(tissue=tissue, results=marker_results(data, tissue, ratio))
            else:                                        # e.g. too few samples left at this outlier level
                context["note"] = (f"'{tissue}' is not available with these settings "
                                   f"(fewer than {mk.MIN_SAMPLES} samples). Please choose another tissue.")
    return render(request, "markers.html", "markers", **context)


@app.get("/markers/download")
def markers_download(species: str, tissue: str, ratio: int = 2, outliers: str = "none",
                     transcripts: str = "all"):
    """The marker table(s) of the page, as TSV (all genes passing the cutoff)."""
    sp = species_or_404(species)
    t, level, ratio = marker_settings(sp, outliers, transcripts, ratio)
    data, error = marker_data(sp, level, t)
    if data is None:
        raise HTTPException(404, error)
    if tissue != ALL_TISSUES and tissue not in data.tissues:
        raise HTTPException(404, f"Tissue '{tissue}' is not available with these settings")
    name = (f"{sp.name}_{sp.version}_markers_" + ("all_tissues" if tissue == ALL_TISSUES else re.sub(r"[^A-Za-z0-9]+", "_", tissue))
            + f"_{ratio}x" + ("_primary_transcripts" if t == "repr" else "")
            + (f"_no_{level}_outliers" if level != "none" else "") + ".tsv")
    annot, _ = annotation_for(sp, t)
    return send(mk.markers_tsv(marker_results(data, tissue, ratio), annot), MEDIA["tsv"], name, True)


# =============================================== stably expressed transcripts tab ===
def stable_data(sp, level, transcripts):
    """(StableData, None) if at least one tissue can be analysed, otherwise (None, message)."""
    name = sp.display_name
    if not ex.read_tissue_labels(ex.tissue_metadata_path(sp)):
        return None, f"No stably expressed transcripts for {name}: this species has no tissue labels."
    data = st.load(sp, level, transcripts)
    if data is None:                                     # cache not (re)built yet for this setting
        return None, f"The tables for {name} are still being prepared. Please try again later."
    if not data.tissues:
        setting = f" without {level} outliers" if level != "none" else ""
        labelled = ", ".join(f"{t} ({n})" for t, n in data.counts)
        return None, (f"No stably expressed transcripts for {name}{setting}: no tissue type has at least "
                      f"{st.MIN_SAMPLES} samples. Labelled samples per tissue type: {labelled}.")
    return data, None


def stable_settings(sp, outliers, transcripts, ranking):
    """Check the toggles of the stable tab: (transcript set, outlier level, ranking)."""
    t = transcript_set(sp, transcripts)
    return t, outlier_level(sp, outliers, t), ranking if ranking in st.RANKINGS else "top50"


@app.get("/stable", response_class=HTMLResponse)
def stable_page(request: Request, species: str = "", tissue: str = "", ranking: str = "top50",
                outliers: str = "none", transcripts: str = "all"):
    """Stably expressed transcripts tab: species, tissue, toggles -> ranked table."""
    context = dict(species_list=all_species(), species=species, tissue="", ranking="top50",
                   rankings=st.RANKINGS, data=None, rows=[], n_pass=0, error=None, note=None,
                   min_samples=st.MIN_SAMPLES, min_tpm=st.MIN_TPM, min_percent=round(st.MIN_FRACTION * 100))
    if species:
        sp = species_or_404(species)
        t, level, ranking = stable_settings(sp, outliers, transcripts, ranking)
        context.update(transcripts=t, transcripts_ok=ex.has_transcripts(sp, "repr"),
                       outliers=level, outliers_ok=ex.has_outliers(sp, t), ranking=ranking)
        data, error = stable_data(sp, level, t)
        annot, annot_note = annotation_for(sp, t)
        context.update(data=data, error=error, annot=annot, annot_note=annot_note)
        if data is not None and tissue:
            if tissue in data.tissues:
                rows, n_pass = st.ranked(data, tissue, ranking)
                context.update(tissue=tissue, rows=rows, n_pass=n_pass)
            else:                                        # e.g. too few samples left at this outlier level
                context["note"] = (f"'{tissue}' is not available with these settings "
                                   f"(fewer than {st.MIN_SAMPLES} samples). Please choose another tissue.")
    return render(request, "stable.html", "stable", **context)


@app.get("/stable/download")
def stable_download(species: str, tissue: str, ranking: str = "top50", outliers: str = "none",
                    transcripts: str = "all"):
    """The table of the page, as TSV."""
    sp = species_or_404(species)
    t, level, ranking = stable_settings(sp, outliers, transcripts, ranking)
    data, error = stable_data(sp, level, t)
    if data is None:
        raise HTTPException(404, error)
    if tissue not in data.tissues:
        raise HTTPException(404, f"Tissue '{tissue}' is not available with these settings")
    rows, _ = st.ranked(data, tissue, ranking)
    name = (f"{sp.name}_{sp.version}_stable_{re.sub(r'[^A-Za-z0-9]+', '_', tissue)}_"
            + ("top50_by_CV" if ranking == "top50" else "CV_below_25")
            + ("_primary_transcripts" if t == "repr" else "")
            + (f"_no_{level}_outliers" if level != "none" else "") + ".tsv")
    annot, _ = annotation_for(sp, t)
    return send(st.stable_tsv(rows, annot), MEDIA["tsv"], name, True)


# ======================================================= coexpression tab ===========
def coexp_context(species="", text="", errors=None):
    """What coexpression.html needs; the analysis parts are filled in by coexpression_page()."""
    return dict(species_list=all_species(), species=species, text=text, errors=errors or [],
                message=None, resolved=[], results=None, query="", top_n=coexp.TOP_N,
                max_ids=coexp.MAX_IDS, min_samples=coexp.MIN_SAMPLES, max_input=coexp.MAX_INPUT,
                r_cut=coexp.R_CUT, p_cut=coexp.P_CUT, exp_cut=coexp.EXP_CUT)


def coexp_unavailable(sp, transcripts):
    """Message if co-expression can't be run for this species / transcript set, else None."""
    if coexp.available(sp, transcripts):
        return None
    n = coexp.n_samples(sp, transcripts)
    label = ex.TRANSCRIPT_SETS[transcripts]["label"].lower()
    if n is not None and n < coexp.MIN_SAMPLES:
        return (f"Co-expression analysis needs at least {coexp.MIN_SAMPLES} samples; {sp.display_name} "
                f"has {n} ({label}).")
    return f"The co-expression data of {sp.display_name} ({label}) are still being prepared. Please try again later."


def run_coexpression(sp, transcripts, typed_ids):
    """(resolved IDs, results or None, message or None) for a checked list of typed IDs."""
    message = coexp_unavailable(sp, transcripts)
    if message:
        return [], None, message
    resolved = coexp.resolve_ids(sp, transcripts, typed_ids)
    real_ids = list(dict.fromkeys(real for _, real, _ in resolved if real))   # unique, in input order
    if not real_ids:
        return resolved, None, None
    try:
        return resolved, coexp.coexpressed(sp, transcripts, real_ids), None
    except coexp.Busy:
        return resolved, None, ("Many co-expression analyses are running right now. "
                                "Please try again in a minute.")


@app.post("/coexpression", response_class=HTMLResponse)
def coexpression_submit(request: Request, species: str = Form(""), transcripts: str = Form("all"),
                        ids: str = Form("", max_length=5 * coexp.MAX_INPUT)):   # hard limit; parse_ids explains the real one
    """The form: check the input; if fine, go to the result page (an address that can be bookmarked)."""
    sp = catalog.get().species.get(species)
    typed, errors = coexp.parse_ids(ids)
    if sp is None:
        errors.insert(0, "Choose a species from the list.")
    if errors:
        t = transcript_set(sp, transcripts)
        context = coexp_context(species if sp else "", ids, errors)
        context.update(transcripts=t, transcripts_ok=sp is not None and ex.has_transcripts(sp, "repr"))
        return render(request, "coexpression.html", "coexpression", **context)
    query = urlencode([("species", sp.name), ("transcripts", transcript_set(sp, transcripts)),
                       ("ids", ",".join(typed))])
    # 303 = "now go to this page with GET"; refreshing it never resubmits the form
    return RedirectResponse(f"{request.scope.get('root_path', '')}/coexpression?{query}", status_code=303)


@app.get("/coexpression", response_class=HTMLResponse)
def coexpression_page(request: Request, species: str = "", transcripts: str = "all", ids: str = ""):
    """Without ids: the empty form. With ids: compute and show the co-expressed transcripts."""
    context = coexp_context(species)
    if species:
        sp = species_or_404(species)
        t = transcript_set(sp, transcripts)
        context.update(transcripts=t, transcripts_ok=ex.has_transcripts(sp, "repr"))
        if ids:
            typed, errors = coexp.parse_ids(ids.replace(",", "\n"))
            context.update(text="\n".join(typed), errors=errors)
            if not errors:
                resolved, results, message = run_coexpression(sp, t, typed)
                annot, annot_note = annotation_for(sp, t)
                context.update(resolved=resolved, results=results, message=message,
                               annot=annot, annot_note=annot_note,
                               query=urlencode([("species", sp.name), ("transcripts", t), ("ids", ",".join(typed))]))
    return render(request, "coexpression.html", "coexpression", **context)


@app.get("/coexpression/download")
def coexpression_download(species: str, ids: str, transcripts: str = "all"):
    """All co-expressed transcripts of the result page as TSV (computed again, nothing is stored)."""
    sp = species_or_404(species)
    t = transcript_set(sp, transcripts)
    typed, errors = coexp.parse_ids(ids.replace(",", "\n"))
    if errors:
        raise HTTPException(400, " ".join(errors))
    resolved, results, message = run_coexpression(sp, t, typed)
    if results is None:
        raise HTTPException(503 if message and "try again in a minute" in message else 404,
                            message or "None of the IDs was found.")
    name = f"{sp.name}_{sp.version}_coexpression" + ("_primary_transcripts" if t == "repr" else "") + ".tsv"
    annot, _ = annotation_for(sp, t)
    return send(coexp.coexp_tsv(results, annot), MEDIA["tsv"], name, True)


# =========================================================== sequence search ========
SEARCH_NOTE = ("This search finds the most similar gene in the selected species. Use it for a "
               "sequence from that same species (e.g. a gene known under another ID). It is "
               "based on local alignment and is not suitable for finding orthologs in other species.")


def search_species():
    """Species that have a DIAMOND database (others can't be searched yet)."""
    return [sp for sp in all_species() if search.database(sp).is_file()]


def search_form(species="", seq_type="cds", sequence="", errors=None):
    """What the sequence-search form on the Expression analysis tab needs."""
    return dict(search_species_list=search_species(), search_species=species,
                seq_type=seq_type, sequence=sequence, search_errors=errors or [], note=SEARCH_NOTE)


@app.get("/search")
def search_page(request: Request):
    """Old address of the Sequence search tab, which is now part of Expression analysis."""
    return RedirectResponse(f"{request.scope.get('root_path', '')}/expression#sequence", status_code=303)


@app.post("/search", response_class=HTMLResponse)
def search_submit(request: Request, species: str = Form(""), seq_type: str = Form(""),
                  sequence: str = Form("", max_length=200_000)):
    """Check the input; if valid, create a job, start it, and send the user to its page."""
    sp = catalog.get().species.get(species)
    header, seq, errors, warnings = search.check_query(sequence, seq_type)
    if sp is None or not search.database(sp).is_file():
        errors.insert(0, "Choose a species from the list.")
    if errors:  # show the Expression analysis tab again, with the user's input and what's wrong
        return render(request, "expression.html", "expression",
                      species_list=all_species(), species="", gene="", scale=False,
                      result=None, stats=[], error=None, suggestions=[], mode="single", ids="",
                      stat="median", plot="heatmap", order="input", tissue_order="alpha",
                      dendrogram=False, zscore=False, max_transcripts=ex.MAX_TRANSCRIPTS, max_input=MULTI_MAX_INPUT,
                      multi=None, multi_missing=[], multi_errors=[], multi_notes=[],
                      **search_form(species, seq_type, sequence, errors))
    job_id = search.create_job(sp, header, seq, seq_type, warnings)
    search.start_job(sp, job_id)
    # 303 = "now go to this page with GET"; refreshing it never resubmits the search
    return RedirectResponse(f"{request.scope.get('root_path', '')}/search/{job_id}", status_code=303)


@app.get("/search/{job_id}", response_class=HTMLResponse)
def search_job_page(request: Request, job_id: str, scale: bool = False, outliers: str = "none"):
    job = search.read_job(job_id)
    if job is None:
        raise HTTPException(404, "Search not found (results are kept for 7 days).")
    sp = catalog.get().species.get(job["species"])
    context = dict(job=job, sp=sp, note=SEARCH_NOTE, block=None, block_error=None, scale=scale,
                   outliers=outlier_level(sp, outliers), outliers_ok=sp is not None and ex.has_outliers(sp))
    if job["status"] == "done" and job["hits"] and sp is not None:
        top = job["hits"][0]["id"]               # highest bit score
        try:
            block = gene_block(sp, top, context["outliers"])
            block.update(species=sp.name, gene=top)
            context["block"] = block
        except LookupError as e:
            context["block_error"] = f"Top hit {top}: {e}"
    return render(request, "search_job.html", "expression", **context)

# ============================================================= downloads ============
@app.get("/download/{level}/{name}")
def download_archive_of_level(level: str, name: str, types: List[str] = Query(default=[])):
    """Browser option: one .tar.gz for a species, family or order."""
    if level == "all":
        raise HTTPException(400, "The whole collection is too large for one browser download - "
                                 "please use the command-line download.")
    members = members_for(level, name)
    check_types(types)
    files = [p for sp in members for p in sp.files_of_types(types)]
    return stream_tar_gz(files, archive_name(level, name, members, types))


@app.get("/manifest/{level}/{name}", response_class=PlainTextResponse)
def manifest(request: Request, level: str, name: str, types: List[str] = Query(default=[])):
    """Command-line option: plain list of file URLs, one per line (input for wget -i)."""
    members = members_for(level, name)
    check_types(types)
    site = public_base(request)
    return "\n".join(site + file_url_path(sp, p) for sp in members for p in sp.files_of_types(types)) + "\n"


@app.get("/files/{name}/{version}/{filename}")
def download_file(name: str, version: str, filename: str):
    sp = catalog.get().species.get(name)
    # Only serve files the catalog knows about -> users can never reach other paths.
    path = None
    if sp and sp.version == version:
        path = next((p for p in sp.files.values() if p.name == filename), None)
    if path is None:
        raise HTTPException(404, "File not found (it may have been replaced by a newer version)")
    return FileResponse(path, filename=filename)


@app.get("/archive/{name}/{archive}")
def download_old_version(name: str, archive: str):
    sp = catalog.get().species.get(name)
    path = next((p for p in sp.archives if p.name == archive), None) if sp else None
    if path is None:
        raise HTTPException(404, "Archived version not found")
    return FileResponse(path, filename=f"{name}_{archive}")


@app.get("/metadata/download")
def download_metadata():
    """The webserver metadata table, exactly as the file on disk."""
    if not WEBSERVER_TSV.is_file():
        raise HTTPException(404, "Metadata table not found")
    return FileResponse(WEBSERVER_TSV, media_type="text/tab-separated-values",
                        filename="PlantXpresso_species_metadata.tsv")


@app.get("/logo.png")
def logo():
    if not LOGO_PATH.is_file():
        raise HTTPException(404, "Logo not found")
    return FileResponse(LOGO_PATH, headers={"Cache-Control": "public, max-age=86400"})


@app.get("/news-logo.png")
def news_logo():
    if not NEWS_LOGO_PATH.is_file():
        raise HTTPException(404, "News logo not found")
    return FileResponse(NEWS_LOGO_PATH, headers={"Cache-Control": "public, max-age=3600"})


# ============================================================ API/status ============
@app.get("/api/species")
def api_species():
    return [
        {"species": sp.name, "version": sp.version, "order": sp.order, "family": sp.family,
         "files": {t: p.name for t, p in sp.files.items()},
         "archived_versions": [a.name for a in sp.archives]}
        for sp in sorted(catalog.get().species.values(), key=lambda s: s.name)
    ]


@app.get("/status")
def status():
    cat = catalog.get()
    return {"species": len(cat.species), "orders": len(cat.tree),
            "families": sum(len(f) for f in cat.tree.values()),
            "metadata_tsv_found": catalog.columns != [],
            "metadata_webserver_tsv_found": WEBSERVER_TSV.is_file(),
            "logo_found": LOGO_PATH.is_file(),
            "news_logo_found": NEWS_LOGO_PATH.is_file(),
            "news_file_found": news.NEWS_FILE.is_file(),
            "contact_file_found": news.CONTACT_FILE.is_file(),
            "species_with_annotation": sum(annotation.available(sp) for sp in cat.species.values()),
            "expression_cache_missing": [s for s in sorted(cat.species)
                                         if not (ex.cache_dir(cat.species[s]) / "expr.npy").is_file()],
            # outlier labels made before the tissue labels last changed: re-run do_pca.py for these
            # (" (primary)" = the repr/ labels of the primary transcripts)
            "outlier_labels_outdated": [s + ("" if t == "all" else " (primary)")
                                        for s, sp in sorted(cat.species.items()) for t in ex.TRANSCRIPT_SETS
                                        if ex.has_outliers(sp, t) and ex.tissue_metadata_path(sp).is_file()
                                        and ex.outlier_path(sp, t).stat().st_mtime
                                        < ex.tissue_metadata_path(sp).stat().st_mtime],
            "warnings": cat.problems}
# ================================================== serving under a sub-path =======
# SimpleVM forwards  https://simplevm.bi.denbi.de/<name>/...  to this app WITH "/<name>"
# still at the start of the address. PLANTX_URL_PREFIX (in plantxpresso.env) tells the
# app that prefix: the whole site defined above is then placed ("mounted") under it,
# and every link on every page automatically includes it (that is what {{ base }} does).
# Without PLANTX_URL_PREFIX, nothing changes: the site is served at "/" as before.
URL_PREFIX = os.environ.get("PLANTX_URL_PREFIX", "").rstrip("/")
if URL_PREFIX:
    plantxpresso = app                    # the site with all its pages, built above
    app = FastAPI(title="PlantXpresso")   # a new outer app: this is what uvicorn runs
    app.mount(URL_PREFIX, plantxpresso)   # the site now lives under the prefix