"""
Everything the browser app can do.

Reading files:        spectrum_reader.py
Matching:             matcher.py
Functional groups:    functional_groups.py
NIST downloads:       nist_library.py
"""

import base64
import contextlib
import io
import json
import re
import sqlite3
import tempfile
import threading
import uuid
from collections import OrderedDict
from pathlib import Path

import matplotlib

# The app draws its own charts, so no plot windows may open.
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import databasis
import Fourier
import functional_groups
import ir_storage
import ir_tools
import matcher
import Multiple_Compounds as engine
import nist_library
import spectrum_reader

# matplotlib is not thread safe and the older code prints its progress, so
# only one job may save or draw at a time.
_lock = threading.RLock()

# Recent identifications, needed to add PubChem details afterwards.
_recent = OrderedDict()

PHASES = ("gas", "liquid", "solid", "unknown")

STARTER = json.loads(
    (Path(__file__).parent / "starter_library.json").read_text("utf-8")
)

FOLDERS = OrderedDict([
    ("csv", ir_storage.CSV_FOLDER),
    ("FFT", ir_storage.FFT_FOLDER),
    ("jdx", ir_storage.JDX_FOLDER),
    ("IR_image", ir_storage.IR_IMAGE_FOLDER),
    ("FFT_image", ir_storage.FFT_IMAGE_FOLDER),
    ("Results", ir_storage.RESULTS_FOLDER),
])


def _plain(name):
    return re.sub(r"[\W_]+", "", str(name).lower())


_CAS_BY_NAME = {_plain(item["name"]): item["cas"] for item in STARTER}


@contextlib.contextmanager
def _quiet():
    """Run one job at a time and keep its printing out of the terminal."""

    with _lock:
        log = io.StringIO()

        with contextlib.redirect_stdout(log):
            yield log


def _rounded(values, digits=6):
    return np.round(np.asarray(values, dtype=float), digits).tolist()


def _connect():
    return contextlib.closing(sqlite3.connect(str(databasis.DB_PATH)))


def prepare():

    ir_storage.create_output_folders()
    databasis.create_database()

    with _lock, _connect() as conn:
        # Kept apart from compound_spectra so the menu program still works.
        conn.execute(
            "CREATE TABLE IF NOT EXISTS spectrum_details ("
            "record_id INTEGER PRIMARY KEY, phase TEXT, cas TEXT, "
            "formula TEXT, source TEXT)"
        )
        conn.execute(
            "CREATE TABLE IF NOT EXISTS nist_done (cas TEXT PRIMARY KEY)"
        )
        conn.commit()

    _describe_older_records()


def _describe_older_records():
    """Find the sample type of spectra saved before the app stored it."""

    with _connect() as conn:
        missing = conn.execute(
            "SELECT s.id, s.compound_name, s.ir_data FROM compound_spectra s "
            "LEFT JOIN spectrum_details d ON d.record_id = s.id "
            "WHERE d.record_id IS NULL"
        ).fetchall()

    for record_id, name, data in missing:
        details = ("unknown", "", "", "")
        points = data.count("\n") - 1
        safe = Fourier.create_safe_filename(name)

        for path in sorted(ir_storage.JDX_FOLDER.glob("*.jdx")):
            if not re.fullmatch(re.escape(safe) + r"(_\d+)?", path.stem,
                                re.I):
                continue

            try:
                spectrum = spectrum_reader.read_spectrum(path)
            except spectrum_reader.UnreadableSpectrum:
                continue

            if abs(len(spectrum.x) - points) <= 2:
                details = (spectrum.phase, spectrum.cas, spectrum.formula,
                           "JCAMP-DX")
                break

        _save_details(record_id, *details)


def _save_details(record_id, phase, cas="", formula="", source=""):

    with _lock, _connect() as conn:
        conn.execute(
            "INSERT OR REPLACE INTO spectrum_details VALUES (?, ?, ?, ?, ?)",
            (record_id, phase if phase in PHASES else "unknown", cas,
             formula, source)
        )
        conn.commit()


# ============================================================
# LIBRARY
# ============================================================

def status():

    with _connect() as conn:
        spectra = conn.execute(
            "SELECT COUNT(*) FROM compound_spectra"
        ).fetchone()[0]

    return {
        "spectra": spectra,
        "folder": str(ir_storage.OUTPUT_FOLDER),
        "database": str(databasis.DB_PATH),
        "bands": [
            {"high": high, "low": low, "name": name.replace("C#N", "C≡N")}
            for high, low, _, name in engine.DIAGNOSTIC_REGIONS
        ],
        "types": sorted(spectrum_reader.SUPPORTED),
    }


def _rows():

    with _connect() as conn:
        return conn.execute(
            "SELECT s.id, s.compound_name, s.created_at, "
            "COALESCE(d.phase, 'unknown'), COALESCE(d.cas, '') "
            "FROM compound_spectra s "
            "LEFT JOIN spectrum_details d ON d.record_id = s.id "
            "ORDER BY s.compound_name COLLATE NOCASE, s.id"
        ).fetchall()


def list_compounds():

    return [
        {"id": row[0], "name": row[1], "added": row[2], "phase": row[3]}
        for row in _rows()
    ]


def _load_ir(text):

    x, y, kind = engine.load_database_data(text, "IR")

    return x, engine.convert_to_absorbance(y, kind)


def get_compound(record_id):

    with _connect() as conn:
        row = conn.execute(
            "SELECT s.id, s.compound_name, s.ir_data, s.fft_data, "
            "COALESCE(d.phase, 'unknown'), COALESCE(d.cas, ''), "
            "COALESCE(d.formula, ''), COALESCE(d.source, '') "
            "FROM compound_spectra s "
            "LEFT JOIN spectrum_details d ON d.record_id = s.id "
            "WHERE s.id = ?",
            (record_id,)
        ).fetchone()

    if row is None:
        raise LookupError("That spectrum is no longer in the library.")

    x, absorbance = _load_ir(row[2])
    fft_x, fft_y, _ = engine.load_database_data(row[3], "FFT")

    return {
        "id": row[0],
        "name": row[1],
        "phase": row[4],
        "cas": row[5],
        "formula": row[6],
        "source": row[7],
        "ir": _drawable(x, absorbance),
        "fft": {"x": _rounded(fft_x), "y": _rounded(fft_y, 8)},
    }


def _drawable(x, absorbance, most=6000):
    """Transmittance for the chart, thinned when there are many points."""

    y = np.clip(engine.absorbance_to_transmittance(absorbance), 0.0, 1.2)
    step = int(np.ceil(len(x) / most))

    if step > 1:
        use = len(x) // step * step
        x = x[:use].reshape(-1, step).mean(axis=1)
        y = y[:use].reshape(-1, step).mean(axis=1)

    return {"x": _rounded(x, 3), "y": _rounded(y, 5)}


def set_phase(record_id, phase):

    if phase not in PHASES:
        raise ValueError("Choose gas, liquid, solid or unknown.")

    with _lock, _connect() as conn:
        changed = conn.execute(
            "UPDATE spectrum_details SET phase = ? WHERE record_id = ?",
            (phase, record_id)
        ).rowcount
        conn.commit()

    if not changed:
        raise LookupError("That spectrum is no longer in the library.")


def delete_compound(record_id):

    with _lock, _connect() as conn:
        removed = conn.execute(
            "DELETE FROM compound_spectra WHERE id = ?", (record_id,)
        ).rowcount
        conn.execute(
            "DELETE FROM spectrum_details WHERE record_id = ?", (record_id,)
        )
        conn.commit()

    if not removed:
        raise LookupError("That spectrum is no longer in the library.")


# ============================================================
# ADDING SPECTRA
# ============================================================

def add_spectrum(path, name="", phase="", signal=None, source=""):
    """Add a spectrum file of any supported type to the library."""

    path = Path(path)
    spectrum = spectrum_reader.read_spectrum(path, signal)

    # Refuse spectra that could never be matched.
    matcher.prepare(spectrum.x, spectrum.absorbance)

    name = (name or spectrum.title or path.stem).strip()[:120]
    phase = phase if phase in PHASES[:3] else spectrum.phase
    ir_df = pd.DataFrame({
        ir_storage.IR_X: spectrum.x,
        ir_storage.IR_Y: np.clip(10.0 ** -spectrum.absorbance, 1e-6, 1.0),
    })

    with _quiet() as log:
        fft_df = ir_tools.fft_from_spectrum(ir_df)
        record_id = databasis.save_spectra_to_db(
            databasis.DB_PATH, name, ir_df, fft_df
        )

        if record_id is None:
            raise RuntimeError(
                "The spectrum could not be saved. "
                + log.getvalue().strip()[-200:]
            )

        _save_details(record_id, phase, spectrum.cas, spectrum.formula,
                      source or spectrum.file_type)

        # Another measurement of the same compound gets its own files.
        base = Fourier.create_safe_filename(name)
        safe = base
        number = 2
        table = ir_df.to_csv(index=False)

        while True:
            target = ir_storage.CSV_FOLDER / f"{safe}_ir.csv"

            if not target.exists() or target.read_text("utf-8") == table:
                break

            safe = f"{base}_{number}"
            number += 1

        target.write_text(table, "utf-8")
        fft_df.to_csv(
            ir_storage.FFT_FOLDER / f"{safe}_fft.csv", index=False
        )
        ir_storage.save_ir_image(name, safe, ir_df)
        ir_storage.save_fft_image(name, safe, fft_df)

        if path.suffix.lower() in spectrum_reader.JCAMP_SUFFIXES:
            (ir_storage.JDX_FOLDER / f"{safe}.jdx").write_bytes(
                path.read_bytes()
            )

    return {
        "name": name,
        "id": record_id,
        "points": len(spectrum.x),
        "phase": phase,
        "notes": spectrum.notes,
    }


def _add_from_nist(identifier, name):

    added = []

    for phase, text in nist_library.fetch_spectra(identifier):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "nist.jdx"
            path.write_text(text, "utf-8")

            try:
                added.append(add_spectrum(path, name, phase, source="NIST"))
            except spectrum_reader.UnreadableSpectrum:
                continue

    return added


def download(name):
    """Download the gas, liquid and solid spectra NIST has for a compound."""

    cas = _CAS_BY_NAME.get(_plain(name))
    identifier = (
        nist_library.nist_id(cas) if cas else nist_library.find_id(name)
    )

    if not identifier:
        raise ValueError(
            "NIST has no compound with that name. Check the spelling or "
            "use its CAS number."
        )

    added = _add_from_nist(identifier, name)

    if not added:
        raise ValueError("NIST has no IR spectrum for this compound.")

    return {
        "name": name,
        "id": added[0]["id"],
        "phases": [item["phase"] for item in added],
        "points": added[0]["points"],
        "notes": [],
    }


# ============================================================
# STARTER LIBRARY
# ============================================================

class _Starter:
    """Downloads the common compounds in the background."""

    def __init__(self):
        self.thread = None
        self.stop = threading.Event()
        self.current = ""
        self.message = ""
        self.added = 0

    def _done(self):
        with _connect() as conn:
            return {r[0] for r in conn.execute("SELECT cas FROM nist_done")}

    def state(self):

        done = self._done()
        total = len(STARTER)
        finished = sum(item["cas"] in done for item in STARTER)
        running = bool(self.thread and self.thread.is_alive())

        return {
            "running": running,
            "stopping": running and self.stop.is_set(),
            "finished": finished,
            "total": total,
            "added": self.added,
            "current": self.current if running else "",
            "message": self.message,
        }

    def begin(self):

        if self.thread and self.thread.is_alive():
            self.stop.clear()
            return

        self.stop.clear()
        self.message = ""
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()

    def _run(self):

        done = self._done()
        problems = 0

        for item in STARTER:
            if self.stop.is_set():
                break
            if item["cas"] in done:
                continue

            self.current = item["name"]

            try:
                self.added += len(_add_from_nist(
                    nist_library.nist_id(item["cas"]), item["name"]
                ))
                problems = 0
            except Exception as error:
                problems += 1

                # Leave it for the next time, and give up if NIST is down.
                if problems >= 3:
                    self.message = f"Stopped: {error}"
                    break
                continue

            with _lock, _connect() as conn:
                conn.execute(
                    "INSERT OR IGNORE INTO nist_done VALUES (?)",
                    (item["cas"],)
                )
                conn.commit()


starter = _Starter()


# ============================================================
# IDENTIFICATION
# ============================================================

_prepared = {}
_library = {"rows": None, "library": None, "info": None}


def _get_library():
    """The prepared library, rebuilt only when something has changed."""

    with _lock:
        rows = _rows()

        if rows == _library["rows"]:
            return _library["library"], _library["info"]

        wanted = {row[0] for row in rows}
        new = [i for i in wanted if i not in _prepared]

        with _connect() as conn:
            for record_id in new:
                text = conn.execute(
                    "SELECT ir_data FROM compound_spectra WHERE id = ?",
                    (record_id,)
                ).fetchone()[0]

                try:
                    _prepared[record_id] = matcher.prepare(*_load_ir(text))
                except ValueError:
                    _prepared[record_id] = None

        items = []
        info = {}

        for record_id, name, _, phase, cas in rows:
            prepared = _prepared[record_id]

            if prepared is None:
                continue

            prepared.phase = phase
            plain = _plain(name)
            compound = cas or _CAS_BY_NAME.get(plain) or plain
            items.append((record_id, compound, prepared))
            info[record_id] = {"name": name, "phase": phase}

        library = matcher.Library(items)
        _library.update(rows=rows, library=library, info=info)

        return library, info


def _subset(library, ids):

    if not ids:
        return library

    keep = [i for i, key in enumerate(library.keys) if key in ids]

    return matcher.Library([
        (
            library.keys[i], library.compounds[i],
            matcher.Prepared(library.signals[i], library.masks[i],
                             library.phases[i])
        )
        for i in keep
    ])


_EXPLAIN = {
    "strong": "The spectrum fits this compound closely and is clearly ahead "
              "of the rest. A closely related compound that is not in your "
              "library could look the same.",
    "likely": "The spectrum fits this compound well. Compare the peaks, "
              "since a related compound that is not in your library could "
              "also fit.",
    "group": "These compounds are too much alike to tell apart from this "
             "spectrum.",
    "weak": "Some of the spectrum fits, but not enough to be sure. Treat "
            "this as a hint.",
    "none": "Nothing in your library fits this spectrum. The compound is "
            "probably not in it. The functional groups below can still "
            "help.",
}


def identify(path, filename, ids=None, maximum=5, phase="", signal=None,
             atr=False):

    if not 1 <= maximum <= 10:
        raise ValueError("Choose between 1 and 10 compounds.")

    spectrum = spectrum_reader.read_spectrum(path, signal)
    known_phase = phase if phase in PHASES[:3] else spectrum.phase
    absorbance = spectrum.absorbance

    if atr:
        # ATR reaches deeper into the sample at low wavenumbers.
        absorbance = absorbance * spectrum.x / 1000.0

    unknown = matcher.prepare(spectrum.x, absorbance, known_phase)
    whole, info = _get_library()
    library = _subset(whole, ids)

    if not len(library):
        raise ValueError(
            "Your library is empty. Add some spectra to compare with first."
        )

    scores = library.scores(unknown)
    cleaned, air = matcher.remove_air(unknown, library, scores)

    if air:
        scores = library.scores(cleaned)

    ranked = matcher.best_per_compound(library, scores)
    verdict, close = matcher.judge(library, scores)
    mixture, mixture_score = (
        matcher.find_mixture(cleaned, library, scores, maximum)
        if maximum > 1 else ([], 0.0)
    )

    trace = ""

    if len(mixture) > 1:
        minor = [
            info[library.keys[index]]["name"]
            for index, share in mixture if index != ranked[0]
        ]
        main_share = dict(mixture).get(ranked[0], 0.0)

        # One clear compound with a little of something else.
        if verdict == "strong" and main_share >= 0.8:
            trace = (
                f" A small part of the signal looks like "
                f"{' and '.join(minor)}, which may be a trace in the sample "
                "or the instrument."
            )
        else:
            verdict = "mixture"

    def entry(index):
        key = library.keys[index]
        return {
            "id": key,
            "name": info[key]["name"],
            "phase": info[key]["phase"],
            "similarity": round(float(scores[index]) * 100, 1),
            "exact": bool(scores[index] > 0.9997),
        }

    if verdict == "mixture":
        found = [
            {**entry(index), "share": round(share * 100)}
            for index, share in mixture
        ]
        explanation = (
            "Together these explain the spectrum clearly better than any "
            "single compound. The share is of the signal, not of the amount."
        )
        similarity = round(mixture_score * 100, 1)
    else:
        found = [entry(index) for index in close]
        explanation = _EXPLAIN[verdict] + trace
        similarity = found[0]["similarity"]

    sample = Fourier.create_safe_filename(Path(filename).stem)
    result = {
        "sample": sample,
        "verdict": verdict,
        "explanation": explanation,
        "similarity": similarity,
        "found": found,
        "air": air,
        "groups": functional_groups.find_groups(
            cleaned, "water vapour" in air
        ),
        "notes": spectrum.notes,
        "file_type": spectrum.file_type,
        "signal": spectrum_reader.SIGNALS[spectrum.signal],
        "phase": known_phase,
        "spectrum": _drawable(spectrum.x, spectrum.absorbance),
        "ranking": [entry(index) for index in ranked[:50]],
        "compared": len(ranked),
    }
    result["files"] = _save_result(result, spectrum)
    result["key"] = uuid.uuid4().hex
    _recent[result["key"]] = result

    while len(_recent) > 20:
        _recent.popitem(last=False)

    return result


def _save_result(result, spectrum):
    """Save the ranking, the summary and a comparison image."""

    folder = ir_storage.RESULTS_FOLDER
    folder.mkdir(parents=True, exist_ok=True)
    sample = result["sample"]
    best = result["found"][0]
    reference = get_compound(best["id"])["ir"]

    pd.DataFrame([
        {
            "Rank": rank, "Compound": item["name"],
            "Library sample": item["phase"],
            "Similarity (%)": item["similarity"],
        }
        for rank, item in enumerate(result["ranking"], start=1)
    ]).to_csv(folder / f"{sample}_ranking.csv", index=False)

    _save_summary(result)

    with _lock:
        figure, axis = plt.subplots(figsize=(12, 6))
        own = result["spectrum"]
        axis.plot(own["x"], own["y"], linewidth=1.8,
                  label=f"Your file: {sample}")
        axis.plot(reference["x"], reference["y"], linewidth=1.1,
                  linestyle="--", label=f"Library: {best['name']}")
        axis.invert_xaxis()
        axis.set_xlabel(ir_storage.IR_X)
        axis.set_ylabel(ir_storage.IR_Y)
        axis.legend()
        axis.grid(True, alpha=0.3)
        figure.tight_layout()
        figure.savefig(folder / f"{sample}_best_match.png", dpi=200)
        plt.close(figure)

    return [
        f"{sample}_best_match.png", f"{sample}_ranking.csv",
        f"{sample}_result.csv",
    ]


def _save_summary(result):

    details = result.get("details") or [None] * len(result["found"])
    groups = "; ".join(
        f"{g['name']} ({g['certainty']})" for g in result["groups"]
    )

    pd.DataFrame([
        {
            "Result": result["verdict"],
            "Compound": item["name"],
            "Similarity (%)": item["similarity"],
            "Share of signal (%)": item.get("share", ""),
            "Formula": (info or {}).get("formula", ""),
            "PubChem CID": (info or {}).get("cid", ""),
            "SMILES": (info or {}).get("smiles", ""),
            "Functional groups seen": groups,
        }
        for item, info in zip(result["found"], details)
    ]).to_csv(
        ir_storage.RESULTS_FOLDER / f"{result['sample']}_result.csv",
        index=False
    )


def add_details(key):
    """Look up the identified compounds on PubChem."""

    result = _recent.get(key)

    if result is None:
        raise LookupError("Run the identification again to see details.")

    if "details" not in result:
        details = []

        for item in result["found"]:
            info = engine.get_pubchem_information(item["name"])
            details.append(None if not info else {
                "cid": info["cid"],
                "title": info["title"],
                "formula": info["formula"],
                "smiles": info["smiles"],
                "image": (
                    "data:image/png;base64,"
                    + base64.b64encode(info["image_data"]).decode()
                    if info.get("image_data") else None
                ),
            })

        result["details"] = details
        _save_summary(result)

    return result["details"]


# ============================================================
# ACCURACY CHECK
# ============================================================

def check_accuracy():
    """
    Hide each spectrum and see whether the app still names the compound
    from its other measurements. Only compounds with two or more different
    spectra can be tested.
    """

    library, info = _get_library()
    counts = {}

    for compound in library.compounds:
        counts[compound] = counts.get(compound, 0) + 1

    tests = {"same": [0, 0], "different": [0, 0]}
    top_three = 0
    mistakes = []

    for index, compound in enumerate(library.compounds):
        if counts[compound] < 2:
            continue

        unknown = matcher.Prepared(
            library.signals[index], library.masks[index],
            library.phases[index]
        )
        scores = library.scores(unknown)
        own = np.array([c == compound for c in library.compounds])

        # The same spectrum saved twice would be too easy.
        scores[own & (scores > 0.9997)] = -1.0
        scores[index] = -1.0

        if scores[own].max() < 0:
            continue

        ranked = matcher.best_per_compound(library, scores)
        names = [library.compounds[i] for i in ranked[:3]]
        kind = "same" if any(
            own & (scores >= 0) & (library.phases == library.phases[index])
        ) else "different"
        tests[kind][1] += 1
        tests[kind][0] += names[0] == compound
        top_three += compound in names

        if names[0] != compound:
            mistakes.append({
                "name": info[library.keys[index]]["name"],
                "phase": info[library.keys[index]]["phase"],
                "answer": info[library.keys[ranked[0]]]["name"],
            })

    total = tests["same"][1] + tests["different"][1]

    return {
        "tested": total,
        "right": tests["same"][0] + tests["different"][0],
        "top_three": top_three,
        "same": tests["same"],
        "different": tests["different"],
        "compounds": len(counts),
        "mistakes": mistakes[:30],
    }


# ============================================================
# FILES
# ============================================================

def list_files():

    listing = []

    for name, folder in FOLDERS.items():
        files = []

        if folder.is_dir():
            for path in folder.iterdir():
                if path.is_file() and not path.name.startswith("."):
                    info = path.stat()
                    files.append({
                        "name": path.name,
                        "size": info.st_size,
                        "modified": info.st_mtime,
                    })

        files.sort(key=lambda item: item["modified"], reverse=True)
        listing.append({"folder": name, "files": files})

    return listing
