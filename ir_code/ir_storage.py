"""
Where the program saves its files.

    Downloads/IR_Analysis/
        csv/          IR data        (Compound_ir.csv)
        FFT/          FFT data       (Compound_fft.csv)
        jdx/          NIST spectra   (Compound.jdx)
        IR_image/     IR plots       (Compound_ir.png)
        FFT_image/    FFT plots      (Compound_fft.png)

To save somewhere else, set the IR_ANALYSIS_FOLDER environment variable.
"""

import os
from pathlib import Path

import matplotlib.pyplot as plt

# On a Chromebook this is the normal Downloads folder. Linux programs can
# only see it after it has been shared with Linux in the Files app.
CHROMEBOOK_DOWNLOADS = Path("/mnt/chromeos/MyFiles/Downloads")

IR_X = "Wavenumber (cm⁻¹)"
IR_Y = "Transmittance"


def find_output_folder():
    """Return the folder that holds the csv, FFT, jdx and image folders."""

    custom = os.environ.get("IR_ANALYSIS_FOLDER", "").strip()

    if custom:
        return Path(custom).expanduser()

    if (
        CHROMEBOOK_DOWNLOADS.is_dir()
        and os.access(CHROMEBOOK_DOWNLOADS, os.W_OK)
    ):
        return CHROMEBOOK_DOWNLOADS / "IR_Analysis"

    return Path.home() / "Downloads" / "IR_Analysis"


OUTPUT_FOLDER = find_output_folder()

CSV_FOLDER = OUTPUT_FOLDER / "csv"
FFT_FOLDER = OUTPUT_FOLDER / "FFT"
JDX_FOLDER = OUTPUT_FOLDER / "jdx"
IR_IMAGE_FOLDER = OUTPUT_FOLDER / "IR_image"
FFT_IMAGE_FOLDER = OUTPUT_FOLDER / "FFT_image"

# Created only when an identification is run.
RESULTS_FOLDER = OUTPUT_FOLDER / "Results"


def create_output_folders():

    for folder in (
        CSV_FOLDER,
        FFT_FOLDER,
        JDX_FOLDER,
        IR_IMAGE_FOLDER,
        FFT_IMAGE_FOLDER,
    ):
        folder.mkdir(parents=True, exist_ok=True)


def show_output_folders():

    print()
    print("=" * 75)
    print("YOUR FILES")
    print("=" * 75)
    print(f"Main folder: {OUTPUT_FOLDER}")
    print()

    for folder in (
        CSV_FOLDER,
        FFT_FOLDER,
        JDX_FOLDER,
        IR_IMAGE_FOLDER,
        FFT_IMAGE_FOLDER,
        RESULTS_FOLDER,
    ):
        if folder.is_dir():
            count = sum(1 for item in folder.iterdir() if item.is_file())
            print(f"  {folder.name:<12} {count} file(s)")

    if str(OUTPUT_FOLDER).startswith(str(Path.home())) and Path(
        "/mnt/chromeos"
    ).exists():
        print()
        print("On this Chromebook, open the Files app and look under")
        print("Linux files > Downloads > IR_Analysis.")

    print("=" * 75)


def save_ir_image(compound_name, safe_name, ir_df):
    """Save the IR plot on its own and return its path."""

    path = IR_IMAGE_FOLDER / f"{safe_name}_ir.png"

    figure, axis = plt.subplots(figsize=(12, 6))

    try:
        axis.plot(ir_df[IR_X], ir_df[IR_Y], linewidth=1)
        axis.invert_xaxis()
        axis.set_xlabel(IR_X)
        axis.set_ylabel(IR_Y)
        axis.set_title(f"IR Spectrum - {compound_name}")
        axis.grid(True, alpha=0.3)
        figure.tight_layout()
        figure.savefig(path, dpi=300)
    finally:
        plt.close(figure)

    return path


def save_fft_image(compound_name, safe_name, fft_df):
    """Save the FFT plot on its own and return its path."""

    path = FFT_IMAGE_FOLDER / f"{safe_name}_fft.png"

    # Index 0 is the removed zero-frequency point.
    index = fft_df["Frequency Index"].to_numpy(dtype=float)[1:]
    magnitude = fft_df["FFT Magnitude"].to_numpy(dtype=float)[1:]

    figure, axis = plt.subplots(figsize=(12, 6))

    try:
        axis.vlines(index, 0, magnitude, linewidth=0.8)
        axis.scatter(index, magnitude, s=10)
        axis.set_xlim(0, min(150, max(1, len(index))))
        axis.set_xlabel("Frequency Index")
        axis.set_ylabel("FFT Magnitude")
        axis.set_title(f"FFT - {compound_name}")
        axis.grid(True, alpha=0.3)
        figure.tight_layout()
        figure.savefig(path, dpi=300)
    finally:
        plt.close(figure)

    return path
