"""
news.py  --  pages whose text you edit in plain text files (no code change, no restart):
  * the "News and Updates" section of the Home tab   (NEWS_FILE)
  * the Contact tab                                   (CONTACT_FILE, format at read_contact)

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
CONTACT_FILE = Path(os.environ.get("PLANTX_CONTACT", "/vol/data/datasets/PlantXpresso_contact.txt"))
# a web address (without trailing punctuation) OR an e-mail address
LINK_RE = re.compile(r"(?P<url>https?://[^\s<>\"']+[^\s<>\"'.,;:!?)])|(?P<mail>[\w.+-]+@[\w-]+(\.[\w-]+)+)")


def _linkify(text):
    """Escape the text (so it is shown, never interpreted), then make web and e-mail addresses clickable."""
    def link(m):
        if m.group("url"):
            return f'<a href="{m.group("url")}" target="_blank" rel="noopener">{m.group("url")}</a>'
        return f'<a href="mailto:{m.group("mail")}">{m.group("mail")}</a>'
    return Markup(LINK_RE.sub(link, str(escape(text))))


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


def read_contact(path=CONTACT_FILE):
    """
    The Contact tab: [{"heading": ...} or {"lines": [Markup, ...]}, ...] in file order; [] if no file.
    File format, e.g.:

        # Lines starting with ONE "#" are notes for you and are never shown.
        ## Contact
        Shakunthala Natarajan
        Institute ..., University ...
        name@uni.de

        ## Report a problem
        Please write to plantxpresso@example.org with the species and what you did.

    "## text" = a heading. Other lines are shown line by line (good for addresses);
    a blank line starts a new block. Web and e-mail addresses become clickable links.
    Everything is shown as plain text (HTML in the file is NOT interpreted).
    """
    if not path.is_file():
        return []
    blocks, lines = [], []

    def close_block():
        if lines:
            blocks.append({"lines": [_linkify(line) for line in lines]})
        lines.clear()

    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if line.startswith("##"):
            close_block()
            blocks.append({"heading": line[2:].strip()})
        elif line.startswith("#"):
            continue
        elif not line:
            close_block()
        else:
            lines.append(line)
    close_block()
    return blocks