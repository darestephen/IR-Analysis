"""
Work out which functional groups a spectrum shows.

This does not need a library, so it also helps with compounds that the
library does not contain. The wavenumbers are the usual textbook ranges,
widened to cover gases as well as liquids and solids.
"""

import numpy as np
from scipy.signal import find_peaks

from matcher import GRID


def _peaks(signal, mask):
    """Peak positions, heights and prominences on a 0 to 1 scale."""

    found, details = find_peaks(signal, prominence=0.01)
    keep = mask[found]

    return (
        GRID[found][keep],
        signal[found][keep],
        details["prominences"][keep],
    )


def find_groups(prepared, water_removed=False):
    """
    Return a list of groups with name, certainty ("likely" or "possible"),
    the bands that were seen, and a short reason. After water vapour has
    been subtracted, a weak free O-H band cannot be trusted.
    """

    signal, mask = prepared.signal, prepared.mask
    position, height, prominence = _peaks(signal, mask)

    def covered(low, high):
        region = (GRID >= low) & (GRID <= high)
        return mask[region].mean() > 0.8

    def band(low, high, smallest):
        """The strongest clear peak in a range, or None."""

        if not covered(low, high):
            return None

        inside = (
            (position >= low) & (position <= high) & (prominence >= smallest)
        )

        if not inside.any():
            return None

        best = np.flatnonzero(inside)[np.argmax(height[inside])]
        return float(position[best]), float(height[best])

    def level(low, high):
        region = (GRID >= low) & (GRID <= high) & mask
        return float(signal[region].mean()) if region.any() else 0.0

    groups = []

    def add(name, certainty, reason, *bands):
        groups.append({
            "name": name,
            "certainty": certainty,
            "reason": reason,
            "bands": [round(b[0]) for b in bands if b],
        })

    carbonyl = band(1665, 1805, 0.25)
    free_oh = None if water_removed else band(3570, 3700, 0.06)
    bonded_oh = band(3200, 3500, 0.06)
    single_co = band(1000, 1300, 0.2)

    # Broad absorption from 2500 to 3300 marks a hydrogen-bonded acid O-H.
    acid_broad = level(2500, 2750) > 0.12 and level(3000, 3300) > 0.12
    acid_gas = (
        free_oh and free_oh[0] < 3600 and carbonyl and carbonyl[0] > 1735
    )

    # ---- C=O
    if carbonyl:
        aldehyde = band(2690, 2760, 0.02) and band(2780, 2860, 0.02)

        if acid_broad or acid_gas:
            add("Carboxylic acid", "likely", "C=O together with an acid O-H",
                carbonyl, free_oh)
        elif aldehyde and carbonyl[1] > 0.4:
            add("Aldehyde", "possible",
                "C=O with a pair of C-H bands near 2720 and 2820",
                carbonyl, aldehyde)
        else:
            add("C=O, as in a ketone, ester or amide",
                "likely" if carbonyl[0] >= 1690 and carbonyl[1] > 0.4
                else "possible", "a strong C=O band", carbonyl)

    # ---- O-H
    if not (carbonyl and (acid_broad or acid_gas)) and single_co:
        if free_oh and band(2840, 3120, 0.05):
            add("Alcohol or phenol (O-H)", "likely", "O-H with C-O",
                free_oh, single_co)
        elif bonded_oh and level(3250, 3450) > 0.2:
            add("O-H or N-H", "likely", "a broad band near 3300",
                bonded_oh)

    # ---- triple bond
    nitrile = band(2215, 2270, 0.03)

    if nitrile and not band(2300, 2380, 0.03):
        add("Nitrile (C≡N)", "likely" if nitrile[1] > 0.08 else "possible",
            "a sharp band near 2250", nitrile)

    # ---- C-H and rings
    alkyl = band(2840, 2998, 0.03)
    unsaturated = band(3005, 3120, 0.03)
    ring = band(1470, 1525, 0.1)
    ring_second = band(1570, 1625, 0.05)

    if ring and ring_second:
        add("Aromatic ring", "likely" if unsaturated else "possible",
            "ring C=C bands" + (" with =C-H" if unsaturated else ""),
            unsaturated, ring_second, ring)

    if alkyl:
        add("Alkyl C-H (CH₃, CH₂)", "likely" if alkyl[1] > 0.08
            else "possible", "C-H stretch below 3000", alkyl)

    return sorted(groups, key=lambda g: g["certainty"] != "likely")
