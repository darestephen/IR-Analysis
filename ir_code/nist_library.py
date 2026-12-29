"""
Download IR spectra from the NIST Chemistry WebBook.

For each compound this takes one gas spectrum and up to two liquid,
solution or solid ones, so that samples in any form can be matched.
NIST asks for five seconds between requests; this file keeps to that.
"""

import re
import threading
import time
from urllib.parse import parse_qs, urlparse

from bs4 import BeautifulSoup

import Get_jdx
from spectrum_reader import _phase

SECONDS_BETWEEN_REQUESTS = 5.0
ADDRESS = "https://webbook.nist.gov/cgi/cbook.cgi"

_gate = threading.Lock()
_last_request = 0.0


def _get(url):

    global _last_request

    with _gate:
        wait = _last_request + SECONDS_BETWEEN_REQUESTS - time.monotonic()

        if wait > 0:
            time.sleep(wait)

        try:
            return Get_jdx.get_page(url, retries=2)
        finally:
            _last_request = time.monotonic()


def nist_id(cas):

    return "C" + cas.replace("-", "")


def find_id(name):
    """Turn a compound name or CAS number into a NIST number."""

    if re.fullmatch(r"\d{2,7}-\d\d-\d", name.strip()):
        return nist_id(name.strip())

    with _gate:
        return Get_jdx.find_nist_id(name)


def parse_list(html):
    """Return [(index, description)] from a compound's IR page."""

    found = {}

    for link in BeautifulSoup(html, "html.parser").find_all("a", href=True):
        query = parse_qs(urlparse(link["href"]).query)

        if query.get("Type", [""])[0].upper() != "IR-SPEC":
            continue

        index = query.get("Index", ["0"])[0]

        if index.isdigit():
            found.setdefault(int(index), link.get_text(" ", strip=True))

    return sorted(found.items())


def choose(entries):
    """Pick one gas spectrum and up to two of other sample types."""

    chosen = []
    kinds = set()

    for index, description in entries:
        phase = _phase(description)

        if phase == "unknown":
            continue

        kind = (
            "solution" if "solution" in description.lower() else phase
        )
        others = len(kinds - {"gas"})

        if kind in kinds or (kind != "gas" and others >= 2):
            continue

        kinds.add(kind)
        chosen.append((index, phase))

    if not chosen and entries:
        chosen.append((entries[0][0], "unknown"))

    return chosen


def fetch_spectra(identifier):
    """Yield (phase, JCAMP text) for the chosen spectra of a compound."""

    page = _get(f"{ADDRESS}?ID={identifier}&Mask=80")

    if page is None:
        raise ConnectionError(
            "NIST could not be reached. Check your internet connection."
        )

    # A compound with a single spectrum may show it without a list.
    entries = parse_list(page.text)

    if not entries and "IR Spectrum" not in page.text:
        return

    for index, phase in choose(entries) or [(0, "unknown")]:
        answer = _get(f"{ADDRESS}?JCAMP={identifier}&Index={index}&Type=IR")

        if (
            answer is not None
            and "##XYDATA" in answer.text.upper().replace(" ", "")
        ):
            yield phase, answer.text
