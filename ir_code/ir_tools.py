"""
Helpers for the main menu: read a spectrum from a CSV or JCAMP file,
import many .jdx files at once, and compare a spectrum with the database.
"""

import contextlib
import io
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import Fourier
import ir_storage
from databasis import DB_PATH, save_spectra_to_db

JCAMP_SUFFIXES = {".jdx", ".dx", ".jcamp"}

# Scores for deciding how much to trust the best match. In tests with the
# project's own spectra, wrong compounds scored as high as 83.
STRONG_MATCH = 90.0
POSSIBLE_MATCH = 60.0
CLEAR_LEAD = 5.0


# ============================================================
# READING SPECTRA
# ============================================================

def read_jcamp(path):
    """Return a cleaned transmittance DataFrame from a JCAMP file."""

    lines = Path(path).read_text(
        encoding="utf-8",
        errors="replace"
    ).splitlines()

    units = Fourier.determine_y_units(lines)

    # The decoder prints a long report that is not useful here.
    with contextlib.redirect_stdout(io.StringIO()):
        x, y = Fourier.decode_xydata(lines)
        y = Fourier.convert_to_transmittance(y, units)

    return Fourier.clean_spectrum(x, y)


def fft_from_spectrum(ir_df):
    """Calculate the FFT exactly as it is calculated for the database."""

    _, uniform_y = Fourier.resample_uniform_grid(ir_df)

    return Fourier.create_fft(uniform_y)


# ============================================================
# IMPORT A FOLDER OF JCAMP FILES
# ============================================================

def choose_folder():

    from tkinter import Tk, filedialog

    root = Tk()
    root.withdraw()

    try:
        root.attributes("-topmost", True)
    except Exception:
        pass

    folder = filedialog.askdirectory(
        parent=root,
        title="Select a folder that contains .jdx files",
        initialdir=str(ir_storage.JDX_FOLDER),
    )

    root.destroy()

    return Path(folder) if folder else None


def import_jdx_file(path, name=None):
    """
    Save one .jdx file to the database and to the output folders.

    Returns the compound name, database ID and number of points.
    Raises an exception when the file cannot be used.
    """

    path = Path(path)
    name = (name or path.stem).strip()
    safe_name = Fourier.create_safe_filename(name)

    ir_storage.create_output_folders()

    ir_df = read_jcamp(path)

    if len(ir_df) < 10:
        raise ValueError("fewer than 10 usable points")

    if np.ptp(ir_df[ir_storage.IR_Y].to_numpy(dtype=float)) < 1e-6:
        raise ValueError("the spectrum is a flat line")

    fft_df = fft_from_spectrum(ir_df)

    with contextlib.redirect_stdout(io.StringIO()) as report:
        record_id = save_spectra_to_db(DB_PATH, name, ir_df, fft_df)

    if record_id is None:
        raise RuntimeError(report.getvalue().strip())

    # A different spectrum with the same name gets its own files
    # (Ethanol, Ethanol_2, ...) instead of overwriting the first.
    content = path.read_bytes()
    base_name = safe_name
    copy_number = 2
    target = ir_storage.JDX_FOLDER / f"{safe_name}.jdx"

    while target.exists() and target.read_bytes() != content:
        safe_name = f"{base_name}_{copy_number}"
        target = ir_storage.JDX_FOLDER / f"{safe_name}.jdx"
        copy_number += 1

    if not target.exists():
        target.write_bytes(content)

    ir_df.to_csv(
        ir_storage.CSV_FOLDER / f"{safe_name}_ir.csv",
        index=False
    )
    fft_df.to_csv(
        ir_storage.FFT_FOLDER / f"{safe_name}_fft.csv",
        index=False
    )
    ir_storage.save_ir_image(name, safe_name, ir_df)
    ir_storage.save_fft_image(name, safe_name, fft_df)

    return {"name": name, "id": record_id, "points": len(ir_df)}


def import_jdx_folder(folder=None):
    """Save every .jdx file in a folder to the database and to Downloads."""

    folder = Path(folder) if folder else choose_folder()

    if folder is None:
        print("⚠️ No folder selected.")
        return []

    files = sorted(
        path for path in folder.iterdir()
        if path.is_file() and path.suffix.lower() in JCAMP_SUFFIXES
    )

    if not files:
        print(f"❌ No .jdx files found in {folder}")
        return []

    ir_storage.create_output_folders()

    imported = []
    failed = []

    print()
    print(f"Importing {len(files)} file(s) from {folder}")

    for number, path in enumerate(files, start=1):

        name = path.stem

        try:
            import_jdx_file(path)

            imported.append(name)
            print(f"  ✅ {number}/{len(files)} {name}")

        except Exception as error:
            failed.append(name)
            print(f"  ❌ {number}/{len(files)} {name}: {error}")

    print()
    print(f"Imported: {len(imported)}   Skipped: {len(failed)}")
    print(f"Files:    {ir_storage.OUTPUT_FOLDER}")
    print(f"Database: {DB_PATH}")

    return imported


# ============================================================
# BEST MATCH REPORT
# ============================================================

def judge_match(candidates):
    """
    Return (verdict, explanation) for candidates sorted best first.
    """

    best = candidates[0]
    score = best["similarity"]

    runner_up = next(
        (
            item for item in candidates[1:]
            if item["name"].lower() != best["name"].lower()
        ),
        None
    )

    if score < POSSIBLE_MATCH:
        return (
            "NO CONFIDENT MATCH",
            "The closest compound is not similar enough. The real "
            "compound is probably not in the database."
        )

    close = (
        runner_up is not None
        and score - runner_up["similarity"] < CLEAR_LEAD
    )

    if score >= STRONG_MATCH and not close:
        return (
            "STRONG MATCH",
            "The spectrum is very similar and clearly ahead of the rest."
        )

    if close:
        return (
            "POSSIBLE MATCH",
            f"{runner_up['name']} scored almost the same, so the two "
            "cannot be told apart reliably."
        )

    return (
        "POSSIBLE MATCH",
        "Similar compounds can score this high. Check the comparison "
        "image before trusting it."
    )


def report_best_match(sample_name, unknown_x, unknown_abs, candidates):
    """Print, save and plot the comparison with every database spectrum."""

    best = candidates[0]
    verdict, explanation = judge_match(candidates)

    print()
    print("=" * 90)
    print("MOST SIMILAR COMPOUND IN THE DATABASE")
    print("=" * 90)
    print(f"Compared with: {len(candidates)} database spectra")
    print(f"Best match:    {best['name']}")
    print(f"Similarity:    {best['similarity']:.2f}%")
    print(f"Result:        {verdict}")
    print(f"               {explanation}")

    if best["rmse"] < 1e-6:
        print()
        print("ℹ️ This exact spectrum is already in the database, so it is")
        print("   matching itself. That does not test the identification.")

        other = next(
            (item for item in candidates if item["rmse"] >= 1e-6),
            None
        )

        if other is not None:
            print(
                f"   Closest other spectrum: {other['name']} "
                f"({other['similarity']:.2f}%)"
            )

    ir_storage.RESULTS_FOLDER.mkdir(parents=True, exist_ok=True)

    ranking_path = (
        ir_storage.RESULTS_FOLDER / f"{sample_name}_database_ranking.csv"
    )

    pd.DataFrame([
        {
            "Rank": rank,
            "Compound": item["name"],
            "Combined Similarity (%)": round(item["similarity"], 2),
            "IR Score (%)": round(item["ir_score"], 2),
            "FFT Score (%)": round(item["fft_score"], 2),
            "Correlation (%)": round(item["correlation"] * 100, 2),
        }
        for rank, item in enumerate(candidates, start=1)
    ]).to_csv(ranking_path, index=False)

    image_path = (
        ir_storage.RESULTS_FOLDER / f"{sample_name}_best_match.png"
    )

    record = best["record"]

    figure, axis = plt.subplots(figsize=(12, 6))
    axis.plot(
        unknown_x,
        10.0 ** -np.asarray(unknown_abs),
        linewidth=1.8,
        label=f"Your file: {sample_name}"
    )
    axis.plot(
        record["ir_x"],
        10.0 ** -np.asarray(record["ir_abs"]),
        linewidth=1.1,
        linestyle="--",
        label=f"Database: {best['name']}"
    )
    axis.invert_xaxis()
    axis.set_xlabel(ir_storage.IR_X)
    axis.set_ylabel(ir_storage.IR_Y)
    axis.set_title(
        f"{sample_name} compared with {best['name']} "
        f"({best['similarity']:.1f}%) - {verdict.lower()}"
    )
    axis.legend()
    axis.grid(True, alpha=0.3)
    figure.tight_layout()
    figure.savefig(image_path, dpi=200)
    plt.close(figure)

    print()
    print(f"✅ Full ranking saved:     {ranking_path}")
    print(f"✅ Comparison image saved: {image_path}")

    return verdict
