"""
Everything the browser app can do, built on the same functions as the
menu program (main.py). No scoring or decoding is redefined here.
"""

import base64
import contextlib
import io
import sqlite3
import threading
import uuid
from collections import OrderedDict
from pathlib import Path

import matplotlib

# The app draws its own charts, so no plot windows may open.
matplotlib.use("Agg")

import numpy as np
import pandas as pd

import databasis
import Fourier
import Get_jdx
import ir_storage
import ir_tools
import Multiple_Compounds as engine

# The program prints its progress and matplotlib is not thread safe,
# so only one job runs at a time.
_lock = threading.RLock()

# Recent identifications, needed to add PubChem details afterwards.
_recent = OrderedDict()

FOLDERS = OrderedDict([
    ("csv", ir_storage.CSV_FOLDER),
    ("FFT", ir_storage.FFT_FOLDER),
    ("jdx", ir_storage.JDX_FOLDER),
    ("IR_image", ir_storage.IR_IMAGE_FOLDER),
    ("FFT_image", ir_storage.FFT_IMAGE_FOLDER),
    ("Results", ir_storage.RESULTS_FOLDER),
])


@contextlib.contextmanager
def _job():
    """Run one job at a time and collect what the program prints."""

    with _lock:
        log = io.StringIO()

        with contextlib.redirect_stdout(log):
            yield log


def _rounded(values, digits=6):
    return [
        round(float(v), digits)
        for v in np.asarray(values, dtype=float)
    ]


def prepare():

    ir_storage.create_output_folders()
    databasis.create_database()


# ============================================================
# LIBRARY
# ============================================================

def _connect():
    return contextlib.closing(sqlite3.connect(str(databasis.DB_PATH)))


def status():

    with _connect() as conn:
        count = conn.execute(
            "SELECT COUNT(*) FROM compound_spectra"
        ).fetchone()[0]

    return {
        "compounds": count,
        "folder": str(ir_storage.OUTPUT_FOLDER),
        "database": str(databasis.DB_PATH),
        "bands": [
            {"high": high, "low": low, "name": name.replace("C#N", "C≡N")}
            for high, low, _, name in engine.DIAGNOSTIC_REGIONS
        ],
        "defaults": {
            "maximum": engine.DEFAULT_MAX_COMPOUNDS,
            "minimum": engine.DEFAULT_MINIMUM_SIMILARITY,
        },
    }


def list_compounds():

    with _connect() as conn:
        rows = conn.execute(
            "SELECT id, compound_name, created_at "
            "FROM compound_spectra "
            "ORDER BY compound_name COLLATE NOCASE, id"
        ).fetchall()

    return [
        {"id": row[0], "name": row[1], "added": row[2]}
        for row in rows
    ]


def get_compound(record_id):

    with _connect() as conn:
        row = conn.execute(
            "SELECT id, compound_name, ir_data, fft_data, created_at "
            "FROM compound_spectra WHERE id = ?",
            (record_id,)
        ).fetchone()

    if row is None:
        raise LookupError("That compound is no longer in the library.")

    x, y, kind = engine.load_database_data(row[2], "IR")
    absorbance = engine.convert_to_absorbance(y, kind)
    fft_x, fft_y, _ = engine.load_database_data(row[3], "FFT")

    return {
        "id": row[0],
        "name": row[1],
        "added": row[4],
        "ir": {
            "x": _rounded(x, 3),
            "y": _rounded(engine.absorbance_to_transmittance(absorbance)),
        },
        "fft": {"x": _rounded(fft_x), "y": _rounded(fft_y, 8)},
    }


def delete_compound(record_id):

    with _lock, _connect() as conn:
        removed = conn.execute(
            "DELETE FROM compound_spectra WHERE id = ?",
            (record_id,)
        ).rowcount
        conn.commit()

    if not removed:
        raise LookupError("That compound is no longer in the library.")


# ============================================================
# ADDING SPECTRA
# ============================================================

def download(name):
    """Download one spectrum from NIST. Same as menu option 1."""

    with _job() as log:
        result = Get_jdx.process_compound(name)

    if result is None:
        reasons = [
            line.replace("❌", "").strip()
            for line in log.getvalue().splitlines()
            if "❌" in line
        ]
        raise ValueError(
            reasons[-1] if reasons
            else "No IR spectrum could be downloaded."
        )

    with _connect() as conn:
        row = conn.execute(
            "SELECT MAX(id) FROM compound_spectra "
            "WHERE LOWER(compound_name) = LOWER(?)",
            (name,)
        ).fetchone()

    return {
        "name": name,
        "id": row[0] if result["database_saved"] else None,
        "points": len(result["dataframe"]),
        "saved": result["database_saved"],
    }


def import_file(path, name=None):
    """Convert one .jdx file. Same as menu options 2 and 5."""

    with _job():
        return ir_tools.import_jdx_file(path, name)


# ============================================================
# IDENTIFICATION
# ============================================================

def _read_unknown(path):

    if path.suffix.lower() in ir_tools.JCAMP_SUFFIXES:
        spectrum = ir_tools.read_jcamp(path)
        x, y = engine.clean_numeric_arrays(
            spectrum[ir_storage.IR_X],
            spectrum[ir_storage.IR_Y]
        )
        return x, y, "transmittance"

    return engine.load_csv_file(path, "IR")


def _find_components(
    x, absorbance, fft_x, fft_y, records, maximum, minimum
):
    """The round-by-round mixture search from Multiple_Compounds.py."""

    low = max(float(np.min(x)), engine.DEFAULT_MIN_WAVENUMBER)
    high = min(float(np.max(x)), engine.DEFAULT_MAX_WAVENUMBER)

    if high <= low:
        low, high = float(np.min(x)), float(np.max(x))

    axis = np.linspace(low, high, engine.COMPARISON_LENGTH)
    residual = np.maximum(
        engine.resample_spectrum(x, absorbance, axis), 0.0
    )

    found = []
    used = set()

    for number in range(min(maximum, len(records))):

        if number:
            fft_x, fft_y = engine.calculate_fft(axis, residual)

        candidates = engine.compare_database(
            axis, residual, fft_x, fft_y,
            [r for r in records if r["name"] not in used]
        )

        if not candidates or candidates[0]["similarity"] < minimum:
            break

        best = candidates[0]
        coefficient, remaining, reduction = engine.fit_candidate(
            residual, best, axis
        )

        if coefficient <= engine.EPSILON or reduction <= 0.0001:
            break

        found.append({
            **best,
            "coefficient": coefficient,
            "residual_reduction": reduction,
        })
        used.add(best["name"])
        residual = np.maximum(remaining, 0.0)

        if np.mean((residual - np.mean(residual)) ** 2) < 0.0001:
            break

    return found


def _save_components(result):
    """Write the same results CSV as the menu program."""

    rows = []

    for rank, item in enumerate(result["components"], start=1):
        pubchem = item.get("pubchem") or {}
        rows.append({
            "Rank": rank,
            "Compound": item["name"],
            "Combined Similarity (%)": round(item["similarity"], 2),
            "IR Score (%)": round(item["ir_score"], 2),
            "FFT Score (%)": round(item["fft_score"], 2),
            "Diagnostic Score (%)": round(item["diagnostic"] * 100, 2),
            "Nitrile Score (%)": round(item["nitrile"] * 100, 2),
            "Correlation (%)": round(item["correlation"] * 100, 2),
            "Cosine Similarity (%)": round(item["cosine"] * 100, 2),
            "Derivative Similarity (%)": round(item["derivative"] * 100, 2),
            "MSE": item["distance"],
            "RMSE": item["rmse"],
            "Spectral Coefficient": item["coefficient"],
            "Residual Reduction (%)": round(
                item["residual_reduction"] * 100, 2
            ),
            "PubChem CID": pubchem.get("cid", "N/A"),
            "Molecular Formula": pubchem.get("formula", "N/A"),
            "SMILES": pubchem.get("smiles", "N/A"),
        })

    if rows:
        pd.DataFrame(rows).to_csv(
            ir_storage.RESULTS_FOLDER
            / f"{result['sample']}_mixture_results.csv",
            index=False
        )


def _scores(item):

    return {
        "name": item["name"],
        "similarity": round(item["similarity"], 2),
        "ir": round(item["ir_score"], 2),
        "fft": round(item["fft_score"], 2),
        "diagnostic": round(item["diagnostic"] * 100, 2),
        "nitrile": round(item["nitrile"] * 100, 2),
        "correlation": round(item["correlation"] * 100, 2),
        "cosine": round(item["cosine"] * 100, 2),
        "exact": bool(item["rmse"] < 1e-6),
    }


def identify(
    path, filename, fft_path=None, ids=None, maximum=None, minimum=None
):
    """Compare one spectrum with the library. Same as menu option 4."""

    maximum = engine.DEFAULT_MAX_COMPOUNDS if maximum is None else maximum
    minimum = (
        engine.DEFAULT_MINIMUM_SIMILARITY if minimum is None else minimum
    )

    if not 1 <= maximum <= 10:
        raise ValueError("Choose between 1 and 10 compounds.")

    if not 0 <= minimum <= 100:
        raise ValueError("Minimum similarity must be from 0 to 100.")

    sample = Fourier.create_safe_filename(
        Path(filename).stem.replace("_IR", "").replace("_ir", "")
    )

    with _job():

        x, y, kind = _read_unknown(Path(path))
        absorbance = engine.convert_to_absorbance(y, kind)
        transmittance = engine.absorbance_to_transmittance(absorbance)

        if fft_path is not None:
            fft_x, fft_y, _ = engine.load_csv_file(fft_path, "FFT")
        else:
            fft_df = ir_tools.fft_from_spectrum(pd.DataFrame({
                ir_storage.IR_X: x,
                ir_storage.IR_Y: transmittance,
            }))
            fft_x = fft_df["Frequency Index"].to_numpy(dtype=float)
            fft_y = fft_df["FFT Magnitude"].to_numpy(dtype=float)

        records = engine.load_database_records(Path(databasis.DB_PATH))

        with _connect() as conn:
            row_ids = [
                row[0] for row in conn.execute(
                    "SELECT id FROM compound_spectra ORDER BY id"
                )
            ]

        for record in records:
            record["id"] = row_ids[record["database_row"]]

        if ids:
            records = [r for r in records if r["id"] in ids]

        if not records:
            raise ValueError(
                "The library is empty. Download or import some spectra "
                "first."
            )

        ranking = engine.compare_database(
            x, absorbance, fft_x, fft_y, records
        )

        if not ranking:
            raise ValueError(
                "This spectrum could not be compared with the library. "
                "Check that its wavenumbers are in cm⁻¹."
            )

        verdict, explanation = ir_tools.judge_match(ranking)
        ir_tools.report_best_match(sample, x, absorbance, ranking)

        components = _find_components(
            x, absorbance, fft_x, fft_y, records, maximum, minimum
        )

        result = {"sample": sample, "components": components}
        _save_components(result)

    key = uuid.uuid4().hex
    _recent[key] = result

    while len(_recent) > 20:
        _recent.popitem(last=False)

    return {
        "key": key,
        "sample": sample,
        "verdict": verdict,
        "explanation": explanation,
        "minimum": minimum,
        "spectrum": {
            "x": _rounded(x, 3),
            "y": _rounded(transmittance),
        },
        "ranking": [
            {**_scores(item), "id": item["record"]["id"]}
            for item in ranking
        ],
        "components": [
            {
                **_scores(item),
                "id": item["record"]["id"],
                "coefficient": round(item["coefficient"], 4),
                "explained": round(item["residual_reduction"] * 100, 2),
            }
            for item in components
        ],
        "files": [
            f"{sample}_{ending}" for ending in (
                "best_match.png",
                "database_ranking.csv",
                *(["mixture_results.csv"] if components else []),
            )
        ],
    }


def add_details(key):
    """Look up the identified compounds on PubChem."""

    result = _recent.get(key)

    if result is None:
        raise LookupError("Run the identification again to see details.")

    details = []

    with _job():
        for item in result["components"]:
            if "pubchem" not in item:
                item["pubchem"] = engine.get_pubchem_information(
                    item["name"]
                )

        _save_components(result)

    for item in result["components"]:
        info = item["pubchem"]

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

    return details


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
