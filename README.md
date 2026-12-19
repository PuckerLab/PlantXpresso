# PlantXpresso


<p align="center">
  <img width="200" height="200" alt="PlantXpresso_Botanical_RNA_Coffee_Cup-removebg-preview" src="https://github.com/user-attachments/assets/e45d4c35-2973-49ec-a867-0a41ee51d3c6" />
</p>

Scripts for backend development of PlantXpresso webserver hosting the plant species datasets from the PanXpresso data collection.

PlantXpresso is a FastAPI web application running on a de.NBI SimpleVM

## PlantXpresso access link

https://simplevm.bi.denbi.de/panxpressowebserver_100

Access requires Life Science AAI Login


## Tabs

| Tab | What users can do |
|---|---|
| **Home** | Welcome page with the PlantXpresso logo, **News and Updates** read from an editable text file (see *Editable text files* below), and a **visitor map**: a flat world map with countries coloured by unique visitors per day. |
| **Download** | Browse order → family → species; choose file types; download a species, family or order as one `.tar.gz` (browser) or with ready-made `wget` commands (command line, also for the entire collection). |
| **Expression analysis** | **Single transcript (by gene ID):** pick a species, type part of an ID (autocomplete matches anywhere in the ID, ignoring case and punctuation) → violin plot of log2(TPM + 1) per tissue (or across all samples if no tissue labels exist) + min/max/mean/median TPM table; download PNG (600 dpi), SVG or values (TSV). Transcript (All / Primary only) and outlier toggles. **Multiple transcripts:** up to 50 IDs (at most 5,000 characters), one per line, optionally followed by a tab and a gene symbol; typed into the box (suggestions for the ID being typed; the Tab key types a tab) or loaded from a `.tsv` file with 1 column (transcript ID) or 2 columns (transcript ID, gene symbol) (read in the browser; the server checks the text again). **Heatmap** (default; the mean or median TPM per tissue written in each cell) or **dot plot** (colour = the same value, circle area = fraction of the tissue's samples with TPM > 1); value per tissue: **Median TPM** or **Mean TPM**. Colours on a log10 scale (10⁻³ to 10³ TPM: light blue, white at 1 TPM, red), colour bar at the bottom. Transcripts down the side as `ID (symbol)` with the symbol in italics, tissues across the top with their sample numbers; all transcripts are compared on the same samples. **Transcript order:** User-defined (as pasted/uploaded) / Alphabetical (ID) / Clustered; **tissue order:** Alphabetical / Clustered (both axes can be clustered); clustering = hierarchical clustering (average linkage, Euclidean distance) of log2(TPM + 1) values, optionally **z-score** standardized per transcript (pattern only), needs at least 3 transcripts or 3 tissue types; optional **dendrogram**. The displayed numbers and colours are not changed by the clustering. IDs that are not found are listed with similar IDs. Download PNG (600 dpi), SVG, values per tissue (TSV, with gene symbols) or values per sample (TSV). Transcript and outlier toggles. **By sequence** (only for single transcript plotting): paste one CDS (DIAMOND blastx) or protein (DIAMOND blastp) in FASTA format → hits with e-value ≤ 1e-5 ranked by bit score; the best hit's expression is plotted (with the outlier toggle). For identifying genes within the same species only, not for ortholog search. |
| **PCA** | Precomputed PCA per species (labelled samples, genes with mean TPM ≥ 1, log2(TPM + 1), z-scored); PC1 vs PC2 coloured by tissue. Transcript and outlier toggles: with 3SD / 2SD / 1SD the outliers are removed **before** the PCA is computed. Download PNG, SVG, PC coordinates or the outlier labels (TSV). |
| **Tissue specific markers** | Markers per tissue: median TPM per tissue; a marker has median TPM ≥ 10 in its tissue and (median + 1) more than 2x / 3x / 4x / 5x higher than in **every** other tissue. Columns: transcript ID, tau, min ratio, mean ratio (+ functional annotation with *Primary only*); sorted by tau. One tissue or all tissues; download TSV. Needs ≥ 3 tissue types with ≥ 3 labelled samples each. Transcript and outlier toggles. |
| **Stably expressed transcripts** | Putative reference transcripts within one tissue (needs ≥ 10 labelled samples). Transcripts with TPM ≥ 10 in ≥ 80 % of the samples and TPM > 0 in all; CV (%), max fold change, SD of log2(TPM) (sample SD, n − 1) and mean TPM (+ functional annotation with *Primary only*); ranked by CV, then fold change, then SD log2. **Rank by CV (%) (top 50)** or **Filter by CV (< 25%) threshold** (all below 25 %). Download TSV. Transcript and outlier toggles. |
| **Coexpression analysis** | Up to 5 transcript IDs (pasted, or loaded from a `.txt` file in the browser) → Spearman co-expression with every transcript of the species over **all** samples: r > 0.65, Bonferroni-adjusted p (capped at 1) < 0.05, TPM sum > 5; top 100 per ID on the page, all in the TSV (+ functional annotation of the query and the hits with *Primary only*). Forgiving ID matching. Only for species with ≥ 30 samples. Transcript toggle (no outlier toggle). Results page is bookmarkable. |
| **Species metadata** | One row per species (assembly, annotation, BUSCO, samples …); search, filter by order and family, sort, download as TSV. |
| **Contact** | Contact details. |

Each species also has a page (`/species/<name>`) with its files, older archived versions and metadata.


### Species picker (shared by the analysis tabs)

Instead of one long drop-down list, the analysis tabs choose a species with:
- two optional filters, **Order** and **Family** (choosing an order narrows the family list);
- a **type-ahead search box**: typing part of a species, order or family name lists the matching species (at most 50 shown); click one to choose it.

Changing a filter clears a species that no longer fits it. The form can only be sent with a species chosen from the list.

### Toggles (shared by the analysis tabs)

| Toggle | Options | Meaning |
|---|---|---|
| **Transcripts** | All / Primary only | `<Species>.tpms.tsv` (all transcripts) or `<Species>.repr.tpms.tsv` (one primary transcript per gene). Each set has its own outlier labels. |
| **Outlier removal** | None / 3SD / 2SD / 1SD | Leave out samples flagged as outliers at that level (distance to their tissue's centroid in PCA space > mean + k·SD). Disabled for species without outlier labels. |


### Functional annotation

Only the primary transcripts were functionally annotated, so the annotation columns appear in the Tissue specific markers, Stably expressed transcripts and Coexpression tabs **only with *Primary only***. With *All*, a short hint says so (for species that have annotations).

| Column | Source |
|---|---|
| Mercator category, functional hierarchy, Swiss-Prot annotation | Mercator v9 (`Mercator_annotation/`) |
| Araport11 symbol and name | best DIAMOND match to Araport11 (`Araport11_annotation/`) |

- A Mercator row with category `not annotated` shows **None** for category, hierarchy and Swiss-Prot; any other empty value is also None.
- A primary transcript without a unique Araport11 match shows None.
- On the page, a cell shows the first entry (+ "n more"); click a row for the full annotation (with a Copy button). The TSV always has everything.




## Code layout

```
plantxpresso/
├── app/
│   ├── catalog.py         # metadata TSV + species folders -> catalog (current version per species)
│   ├── expression.py      # gene lookup from the cache, ID matching/autocomplete, stats, outlier labels,
│   │                      #   transcript sets, violin + PCA figures (no web code)
│   ├── markers.py         # tissue specific markers: tissue medians (build) + markers, tau (web)
│   ├── stable.py          # stably expressed transcripts: CV, fold change, SD log2 (build) + ranking (web)
│   ├── coexp.py           # coexpression: prepared rank matrices (build), input checks, ID matching,
│   │                      #   request slots, Spearman + Bonferroni (web)
│   ├── annotation.py      # functional annotation (Mercator, Araport11) of primary transcripts
│   ├── search.py          # sequence checks, search jobs, DIAMOND runs, hit ranking (no web code)
│   ├── news.py            # reads the News and Contact text files
│   ├── visitors.py        # visitor map: country lookup, daily fingerprints, counts, SVG world map
│   ├── main.py            # web routes: pages, downloads, plots, search, analyses, API, visitor counting
│   └── templates/
│       ├── base.html                # header, logo, tab bar, footer, shared CSS
│       ├── home.html                # Home tab (welcome + news + visitor map)
│       ├── index.html               # Download tab
│       ├── expression.html          # Expression analysis tab (gene ID form + sequence form)
│       ├── _gene_block.html         # stats table + violin + downloads (expression and search results)
│       ├── search_job.html          # sequence search: queued / running / results
│       ├── pca.html                 # PCA tab
│       ├── markers.html             # Tissue specific markers tab
│       ├── stable.html              # Stably expressed transcripts tab
│       ├── coexpression.html        # Coexpression analysis tab
│       ├── _species_picker.html     # Order / Family filters + type-ahead species search
│       ├── _species_options.html    # species options (tell the toggles what each species offers)
│       ├── _transcripts_toggle.html # All / Primary only
│       ├── _outlier_toggle.html     # None / 3SD / 2SD / 1SD
│       ├── _annotation.html         # annotation columns, click-to-open detail row, "Primary only" hint
│       ├── metadata.html            # Species metadata tab
│       ├── contact.html             # Contact tab
│       ├── species.html             # one species
│       └── cli.html                 # command-line download instructions
├── build_cache.py         # nightly: expression cache, PCAs, marker / stable / coexpression tables,
│                          #   DIAMOND databases
├── make_outlier_labels.sh # (storage VM) runs do_pca.py per species -> Outlier_labels.tsv
├── do_pca.py              # (storage VM) PCA + per-tissue centroid outlier flags (memory-saving version)
├── plantxpresso.env       # ALL paths/settings, read by the service, cron and run.sh
├── plantxpresso.service   # systemd: the always-on public server (port 3838)
├── run.sh                 # start by hand for development/testing
└── requirements.txt       # packages for the web server (do_pca.py also needs pandas, seaborn)
```

Every feature = a route in `main.py` (+ a template). New tab = one line in `TABS` (main.py) + a route + a template. Calculations live in their own module (`markers.py`, `stable.py`, `coexp.py` …) without web code, so they can be tested from a Python shell.

## Limits and safety

- Sequence search: at most 3 DIAMOND runs at once on the VM (queue with job page, results kept 7 days).
- Coexpression: at most 5 IDs per request, 10,000 characters of input, IDs only `A–Z a–z 0–9 . _ - : |`; at most 2 calculations at once on the VM (a request waits up to 25 s, then "please try again"). Input is only ever looked up, never executed or used as a file name; uploaded files are read in the browser, the server only receives text.
- All values shown on pages are escaped (no HTML/JavaScript from data or input reaches the browser).
- Visitor map: no IP addresses or cookies are stored.

#### AI Statement
The expression plot, tissue-specific marker identification, coexpression analysis, and PCA code 
blocks were manually scripted. Claude Sonnet 5.5 and Opus 5.5 were used to debug and optimize 
the scripts. The tissue metadata annotations were done manually and PlantScience.ai was used to 
obtain information about some specific plant tissue types and anatomical structures. 
Claude Opus 5.5 was used to construct the web browser backend scripts involving FastAPI, 
Uvicorn, and Jinja2. ChatGPT's GPT-6.0 was used to design the logos of the web browser based 
on manually described concept prompts.
