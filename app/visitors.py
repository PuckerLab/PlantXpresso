"""
visitors.py  --  a privacy-friendly visitor map for the Home tab (no web code in here).

WHAT IS COUNTED: unique visitors per day and country, added up over time.
HOW, WITHOUT STORING ANYTHING PERSONAL:
  * the visitor's country is looked up on the server, in an offline file (DB-IP Lite);
    the IP address never leaves the server and is never written anywhere by this module
  * "unique per day": a one-way fingerprint = SHA-256(today's random salt + IP address).
    The salt is new every day and is deleted the next day together with that day's
    fingerprints, so a stored fingerprint can never be traced back to an address
  * kept permanently: only (country, number of visitors) and the start date
FILES (settings in plantxpresso.env, outside the synced /vol/data/datasets):
  PLANTX_GEOIP_DB    DB-IP country database (.mmdb), refreshed monthly by cron
  PLANTX_WORLD_MAP   Natural Earth 1:110m country outlines (.geojson), downloaded once
  PLANTX_VISITS_DB   the counts (SQLite, created automatically)
If the DB-IP file or the map is missing, nothing is counted / no map is shown; pages still work.
"""

import hashlib
import json
import os
import secrets
import sqlite3
from datetime import date
from functools import lru_cache
from pathlib import Path

GEOIP_DB = Path(os.environ.get("PLANTX_GEOIP_DB", "/vol/data/geoip/dbip-country-lite.mmdb"))
WORLD_MAP = Path(os.environ.get("PLANTX_WORLD_MAP", "/vol/data/geoip/ne_110m_admin_0_countries.geojson"))
VISITS_DB = Path(os.environ.get("PLANTX_VISITS_DB", "/vol/data/plantxpresso_visits.sqlite"))

# map colours: grey = no visitors; then light -> dark green with more visitors
NO_VISITS = "#e6e9e6"
STEPS = [(1, "#cfe5d3"), (5, "#9fcaa7"), (20, "#6aa977"), (100, "#3f8550"), (500, "#1f5a2e")]


# ================================================================ counting ===========
@lru_cache(maxsize=1)
def _geoip(stamp):
    import maxminddb                                    # pip install maxminddb
    return maxminddb.open_database(str(GEOIP_DB))


def country_of(ip):
    """ISO country code (e.g. "DE") of an IP address, or None."""
    if not GEOIP_DB.is_file():
        return None
    try:
        record = _geoip(GEOIP_DB.stat().st_mtime).get(ip)
        return (record or {}).get("country", {}).get("iso_code")
    except (ValueError, OSError):                       # not an IP address / unreadable file
        return None


def _connect():
    db = sqlite3.connect(VISITS_DB, timeout=5)          # 4 website workers share the file
    db.execute("CREATE TABLE IF NOT EXISTS counts (country TEXT PRIMARY KEY, visitors INTEGER)")
    db.execute("CREATE TABLE IF NOT EXISTS salts (day TEXT PRIMARY KEY, salt TEXT)")
    db.execute("CREATE TABLE IF NOT EXISTS seen (day TEXT, fingerprint TEXT, PRIMARY KEY (day, fingerprint))")
    db.execute("CREATE TABLE IF NOT EXISTS info (key TEXT PRIMARY KEY, value TEXT)")
    return db


def record(ip):
    """Count this visitor once per day for its country. Never raises (the page must not break)."""
    try:
        country = country_of(ip)
        if not country:
            return
        today = date.today().isoformat()
        db = _connect()
        with db:                                        # one transaction
            db.execute("INSERT OR IGNORE INTO info VALUES ('since', ?)", (today,))
            # yesterday's salts and fingerprints are deleted: they can no longer be linked to anyone
            db.execute("DELETE FROM salts WHERE day < ?", (today,))
            db.execute("DELETE FROM seen WHERE day < ?", (today,))
            db.execute("INSERT OR IGNORE INTO salts VALUES (?, ?)", (today, secrets.token_hex(32)))
            salt = db.execute("SELECT salt FROM salts WHERE day = ?", (today,)).fetchone()[0]
            fingerprint = hashlib.sha256((salt + ip).encode()).hexdigest()
            new = db.execute("INSERT OR IGNORE INTO seen VALUES (?, ?)", (today, fingerprint)).rowcount
            if new:                                     # first visit of this visitor today
                db.execute("INSERT INTO counts VALUES (?, 1) ON CONFLICT(country) "
                           "DO UPDATE SET visitors = visitors + 1", (country,))
        db.close()
    except Exception:
        pass


def totals():
    """({country code: visitors}, start date or None)."""
    if not VISITS_DB.is_file():
        return {}, None
    db = _connect()
    counts = dict(db.execute("SELECT country, visitors FROM counts"))
    since = db.execute("SELECT value FROM info WHERE key = 'since'").fetchone()
    db.close()
    return counts, since[0] if since else None


# ================================================================== the map ===========
def _ring(points):
    """One polygon ring as an SVG path, flat projection: x = longitude + 180, y = 84 - latitude."""
    return "M" + "L".join(f"{lon + 180:.1f},{84 - lat:.1f}" for lon, lat in points) + "Z"


@lru_cache(maxsize=1)
def _shapes(stamp):
    """[(ISO code, country name, SVG path)] from the Natural Earth file (read once)."""
    shapes = []
    for f in json.loads(WORLD_MAP.read_text())["features"]:
        p, g = f["properties"], f["geometry"]
        if p.get("NAME") == "Antarctica":
            continue
        polygons = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        path = "".join(_ring(ring) for polygon in polygons for ring in polygon)
        code = p.get("ISO_A2_EH") if p.get("ISO_A2_EH") not in (None, "-99") else p.get("ISO_A2")
        shapes.append((code, p.get("NAME", ""), path))
    return shapes


def colour(n):
    fill = NO_VISITS
    for lowest, c in STEPS:
        if n >= lowest:
            fill = c
    return fill


def world_map():
    """Everything home.html needs, or None if the map file is missing."""
    if not WORLD_MAP.is_file():
        return None
    counts, since = totals()
    countries = [dict(name=name, path=path, visitors=counts.get(code, 0), fill=colour(counts.get(code, 0)))
                 for code, name, path in _shapes(WORLD_MAP.stat().st_mtime)]
    legend = [(f"{lo}+" if i == len(STEPS) - 1 else f"{lo}–{STEPS[i + 1][0] - 1}", c) for i, (lo, c) in enumerate(STEPS)]
    return dict(countries=countries, total=sum(counts.values()), n_countries=sum(1 for v in counts.values() if v),
                since=since, legend=legend, no_visits=NO_VISITS, counting=GEOIP_DB.is_file())
