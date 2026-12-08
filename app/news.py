"""
news.py  --  the "News and Updates" section of the Home tab, read from a plain text file.

Edit the file whenever you like; the Home page shows the new version at the next page load
(no restart, no code change). The file format, e.g.:

    # Lines starting with ONE "#" are notes for you and are never shown.
    # One news item = a line starting with "##" (date | title), then its text.
    # Put the newest item first: the page shows the items in file order.

    ## 2026-12-08 | New tab: Stably expressed transcripts
    Putative reference transcripts for every tissue with at least 10 samples.
    A blank line starts a new paragraph. Links like https://example.org become clickable.

    ## 2026-11-20 | PCA with outlier removal
    ...

Everything in the file is shown as plain text (HTML in it is NOT interpreted), so nothing in
the file can break the page or run code in a visitor's browser.
"""

import os
import re
from pathlib import Path

from markupsafe import Markup, escape

NEWS_FILE = Path(os.environ.get("PLANTX_NEWS", "/vol/data/datasets/PlantXpresso_news.txt"))
URL_RE = re.compile(r"https?://[^\s<>\"']+[^\s<>\"'.,;:!?)]")      # a web address, without trailing punctuation


def _linkify(text):
    """Escape the text (so it is shown, never interpreted), then make web addresses clickable."""
    safe = str(escape(text))
    return Markup(URL_RE.sub(lambda m: f'<a href="{m.group(0)}" target="_blank" rel="noopener">{m.group(0)}</a>', safe))


def read_news(path=NEWS_FILE):
    """[{"date": ..., "title": ..., "paragraphs": [Markup, ...]}, ...] in file order; [] if no file."""
    if not path.is_file():
        return []
    items, item, lines = [], None, []

    def close_paragraph():
        if item is not None and lines:
            item["paragraphs"].append(_linkify(" ".join(lines)))
        lines.clear()

    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if line.startswith("##"):                       # a new item: "## date | title"
            close_paragraph()
            date, _, title = line[2:].strip().partition("|")
            if not title:                               # no "|": the whole line is the title
                date, title = "", date
            item = {"date": date.strip(), "title": title.strip(), "paragraphs": []}
            items.append(item)
        elif line.startswith("#"):                      # a note for the editor, never shown
            continue
        elif not line:                                  # blank line = end of a paragraph
            close_paragraph()
        else:
            lines.append(line)
    close_paragraph()
    return items
