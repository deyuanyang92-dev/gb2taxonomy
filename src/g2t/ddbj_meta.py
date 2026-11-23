"""DDBJ look-ups, the third source (after ENA and NCBI): full flat files from getentry (10 ids per call, ~2 s; RefSeq
ids answer "No results.") and the runs linked to a BioSample from the DDBJ Search API (per id; last fallback only).
Direct connection (no proxy), see ``g2t.netsrc``."""
from __future__ import annotations

import json
import re
import urllib.parse
from collections.abc import Iterable

from g2t import netsrc

GETENTRY = "https://getentry.ddbj.nig.ac.jp/getentry/na/{ids}?format=flatfile&filetype=txt"
BIOSAMPLE = "https://ddbj.nig.ac.jp/search/api/entries/biosample/{id}"
CHUNK = 10
_RUN = re.compile(r"^[SED]RR\d+$")


def getentry(ids: list[str]) -> str:
    """Flat-file text of up to CHUNK accessions (no versions: DDBJ takes bare accessions)."""
    bare = [i.partition(".")[0] for i in ids]
    url = GETENTRY.format(ids=urllib.parse.quote(",".join(bare), safe=","))
    return netsrc.request("ddbj", url, timeout=60).decode("utf-8", "replace")


def fetch_text(ids: Iterable[str]) -> tuple[list[str], list[str]]:
    """-> (flat-file texts, ids that failed); chunks of 10, a failing chunk is bisected."""
    ids = list(dict.fromkeys(ids))
    texts: list[str] = []
    failed: list[str] = []
    for i in range(0, len(ids), CHUNK):
        res, bad = netsrc.bisect_fetch(ids[i : i + CHUNK], getentry)
        texts += [t for t in res if "LOCUS" in t]
        failed += bad
    return texts, failed


def biosample_runs(biosample: str) -> list[str]:
    """Run accessions the DDBJ Search API links to a BioSample (empty list: none known). Raises on failure."""
    data = json.loads(netsrc.request("ddbj", BIOSAMPLE.format(id=urllib.parse.quote(biosample)), timeout=60))
    return [x["identifier"] for x in data.get("dbXrefs") or [] if _RUN.match(str(x.get("identifier", "")))]
