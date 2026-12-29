"""
Compare an IR spectrum with a library of reference spectra.

The comparison is made on the shape of the spectrum, so it copes with
different instruments, resolutions, sample thickness and baselines, and with
a gas being compared with a liquid or a solid:

  1. Every spectrum is put on the same 4 cm-1 grid at the same resolution.
  2. The baseline is removed.
  3. Strong bands are compressed, so that a thick sample matches a thin one.
  4. The shape (at two resolutions) and the slope are compared.
  5. O-H and N-H bands count less between a gas and a liquid or solid,
     because hydrogen bonding moves them. Carbon dioxide from the air
     counts less too.
"""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import solveh_banded
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls

STEP = 4.0
GRID = np.arange(452.0, 3952.0, STEP)
FINE, BROAD = 8.0, 20.0

HYDROGEN_BONDED = (GRID > 3050) & (GRID < 3750)
CARBON_DIOXIDE = (GRID > 2280) & (GRID < 2390)

# Fewer shared wavenumbers than this cannot be compared fairly.
MINIMUM_OVERLAP = 0.45

STRONG_SCORE = 0.88
LIKELY_SCORE = 0.78
WEAK_SCORE = 0.70
CLEAR_LEAD = 0.05
STRONG_LEAD = 0.10

# A combination has to reach this before it is called a mixture.
MIXTURE_SCORE = 0.80

# CAS numbers and names both work.
AIR = {
    "7732-18-5": "water vapour", "water": "water vapour",
    "124-38-9": "carbon dioxide", "carbon dioxide": "carbon dioxide",
    "carbondioxide": "carbon dioxide",
}


@dataclass
class Prepared:
    signal: np.ndarray
    mask: np.ndarray
    phase: str = "unknown"


# ============================================================
# PREPARING A SPECTRUM
# ============================================================

def _baseline(y, stiffness=2e5, lower=0.01, rounds=10):
    """Asymmetric least squares: a smooth curve under the peaks."""

    n = len(y)
    bands = np.zeros((3, n))
    bands[2] = 6.0
    bands[2, [0, -1]] = 1.0
    bands[2, [1, -2]] = 5.0
    bands[1, 1:] = -4.0
    bands[1, [1, -1]] = -2.0
    bands[0, 2:] = 1.0
    bands *= stiffness
    weights = np.ones(n)
    curve = y

    for _ in range(rounds):
        matrix = bands.copy()
        matrix[2] += weights
        curve = solveh_banded(matrix, weights * y, check_finite=False)
        weights = np.where(y > curve, lower, 1 - lower)

    return curve


def prepare(x, absorbance, phase="unknown"):

    x = np.asarray(x, dtype=float)
    y = np.asarray(absorbance, dtype=float)
    fine = np.arange(400.0, 4004.0)

    if np.median(np.diff(x)) < 1.0:
        # Average high-resolution data instead of picking single points.
        area = np.concatenate(
            [[0.0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(x))]
        )
        edges = np.append(fine - 0.5, fine[-1] + 0.5)
        values = np.diff(np.interp(edges, x, area))
        inside = (fine - 0.5 >= x[0]) & (fine + 0.5 <= x[-1])
    else:
        values = np.interp(fine, x, y)
        inside = (fine >= x[0]) & (fine <= x[-1])

    mask = np.interp(GRID, fine, inside.astype(float)) > 0.99

    if mask.sum() < 40:
        raise ValueError(
            "This spectrum has too little between 450 and 3950 cm⁻¹ to "
            "compare."
        )

    values = np.interp(fine, fine[inside], values[inside])
    values = np.interp(GRID, fine, gaussian_filter1d(values, 5.0))
    signal = np.zeros_like(values)
    part = values[mask]
    signal[mask] = np.maximum(part - _baseline(part), 0.0)
    top = signal.max()

    if top <= 0:
        raise ValueError("This spectrum has no peaks to compare.")

    return Prepared(signal / top, mask, phase)


def _features(signal):

    root = np.sqrt(signal)
    fine = gaussian_filter1d(root, FINE / STEP, axis=-1)
    broad = gaussian_filter1d(root, BROAD / STEP, axis=-1)

    return fine, broad, np.gradient(fine, axis=-1)


# ============================================================
# LIBRARY
# ============================================================

class Library:
    """Prepared reference spectra, ready for fast comparison."""

    def __init__(self, items):
        """
        items: list of (key, compound, Prepared).

        Spectra with the same compound are different measurements of it.
        """

        self.keys = [item[0] for item in items]
        self.compounds = [str(item[1]).strip().lower() for item in items]
        prepared = [item[2] for item in items]
        self.signals = np.array(
            [p.signal for p in prepared]
        ).reshape(len(items), len(GRID))
        self.masks = np.array(
            [p.mask for p in prepared]
        ).reshape(len(items), len(GRID))
        self.phases = np.array([p.phase for p in prepared], dtype=object)
        self.features = _features(self.signals) if items else None

    def __len__(self):
        return len(self.keys)

    def _weights(self, unknown):

        weights = (self.masks & unknown.mask).astype(float)
        weights[:, CARBON_DIOXIDE] *= 0.2
        mixed = (self.phases != unknown.phase) | (unknown.phase == "unknown")
        weights[np.ix_(mixed, HYDROGEN_BONDED)] *= 0.2

        return weights

    def scores(self, unknown):
        """Similarity from 0 to 1 with every library spectrum."""

        weights = self._weights(unknown)
        total = np.zeros(len(self))

        for library, own, share in zip(
            self.features, _features(unknown.signal), (0.25, 0.25, 0.5)
        ):
            top = (weights * library * own).sum(axis=1)
            bottom = np.sqrt(
                (weights * library ** 2).sum(axis=1)
                * (weights * own ** 2).sum(axis=1)
            )
            total += share * np.divide(
                top, bottom, out=np.zeros_like(top), where=bottom > 1e-12
            )

        overlap = (self.masks & unknown.mask).sum(axis=1) / len(GRID)
        total[overlap < MINIMUM_OVERLAP] = 0.0

        return np.clip(total, 0.0, 1.0)


# ============================================================
# VERDICT
# ============================================================

def best_per_compound(library, scores):
    """Best spectrum of each compound, best first."""

    best = {}

    for index in np.argsort(-scores):
        best.setdefault(library.compounds[index], int(index))

    return list(best.values())


def judge(library, scores):
    """Return (verdict, indexes of compounds that cannot be told apart)."""

    ranked = best_per_compound(library, scores)
    top = scores[ranked[0]]
    close = [i for i in ranked if top - scores[i] < CLEAR_LEAD]

    if top < WEAK_SCORE:
        return "none", ranked[:1]
    if len(close) > 1:
        return ("group" if top >= LIKELY_SCORE else "weak"), close[:6]

    lead = top - scores[ranked[1]] if len(ranked) > 1 else 1.0

    if top >= STRONG_SCORE and lead >= STRONG_LEAD:
        return "strong", close
    if top >= LIKELY_SCORE:
        return "likely", close

    return "weak", close


# ============================================================
# AIR
# ============================================================

def remove_air(unknown, library, scores):
    """
    Subtract water vapour and carbon dioxide that came from the air.

    Returns the cleaned spectrum and the names of what was removed. Nothing
    is removed when the sample itself is water or carbon dioxide.
    """

    air = [
        i for i, compound in enumerate(library.compounds)
        if compound in AIR and library.phases[i] == "gas"
        and (library.masks[i] & unknown.mask).mean() >= MINIMUM_OVERLAP
    ]
    others = [
        i for i in np.argsort(-scores)[:len(air) + 5]
        if library.compounds[i] not in AIR
    ]

    if not air or not others:
        return unknown, []

    target = unknown.signal * unknown.mask
    removed = []

    for index in air:
        name = AIR[library.compounds[index]]
        best = None

        if name in removed:
            continue

        for other in others[:5]:
            pair = library.signals[[other, index]] * unknown.mask
            amounts, _ = nnls(pair.T, target)
            before = _similarity(target, pair[0], unknown.mask)
            after = _similarity(target, amounts @ pair, unknown.mask)

            if amounts.min() > 0 and (best is None or after > best[0]):
                best = (after, before, amounts[1] * pair[1])

        if best and best[0] >= 0.75 and best[0] - best[1] >= 0.02:
            target = np.maximum(target - best[2], 0.0)
            removed.append(name)

    if not removed or target.max() <= 0:
        return unknown, []

    return (
        Prepared(target / target.max(), unknown.mask, unknown.phase),
        removed
    )


# ============================================================
# MIXTURES
# ============================================================

def _similarity(first, second, mask):

    weights = mask * np.where(CARBON_DIOXIDE, 0.2, 1.0)
    total = 0.0

    for a, b, share in zip(
        _features(first), _features(second), (0.25, 0.25, 0.5)
    ):
        bottom = np.sqrt(
            (weights * a * a).sum() * (weights * b * b).sum()
        )
        total += share * (weights * a * b).sum() / max(bottom, 1e-12)

    return float(total)


def find_mixture(unknown, library, scores, maximum=5, gain=0.035,
                 smallest=0.08):
    """
    Look for a combination of compounds that explains the spectrum clearly
    better than the best single compound.

    Returns (list of (index, share of the signal), similarity). The list has
    one entry when the spectrum looks like a single compound.
    """

    ranked = best_per_compound(library, scores)
    usable = [
        i for i in ranked
        if (library.masks[i] & unknown.mask).sum()
        >= MINIMUM_OVERLAP * len(GRID)
    ]

    if not usable:
        return [], 0.0

    target = unknown.signal * unknown.mask
    smooth = gaussian_filter1d(target, FINE / STEP)
    table = gaussian_filter1d(
        library.signals[usable] * unknown.mask, FINE / STEP, axis=1
    )

    # Candidates: the best single matches and what a fit of the whole
    # library picks out.
    share, _ = nnls(table.T, smooth, maxiter=50 * len(usable))
    share = share * table.sum(axis=1)
    candidates = set(range(min(15, len(usable))))
    candidates |= {int(i) for i in np.argsort(-share)[:25] if share[i] > 0}

    def fit(chosen):
        amounts, _ = nnls(table[chosen].T, smooth)
        model = amounts @ (library.signals[usable][chosen] * unknown.mask)
        areas = amounts * table[chosen].sum(axis=1)

        if model.max() <= 0:
            return 0.0, areas

        return (
            _similarity(target, model, unknown.mask),
            areas / max(areas.sum(), 1e-12)
        )

    chosen = []
    best = 0.0
    areas = np.array([])

    while len(chosen) < maximum:
        options = []

        for candidate in candidates - set(chosen):
            similarity, parts = fit(chosen + [candidate])

            if len(parts) and parts.min() >= (smallest if chosen else 0):
                options.append((similarity, candidate, parts))

        if not options:
            break

        similarity, candidate, parts = max(options, key=lambda o: o[0])

        if chosen and similarity - best < gain:
            break

        chosen.append(candidate)
        best, areas = similarity, parts

    if len(chosen) > 1 and best < MIXTURE_SCORE:
        chosen, areas = chosen[:1], np.array([1.0])
        best = fit(chosen)[0]

    order = np.argsort(-areas)

    return [(usable[chosen[i]], float(areas[i])) for i in order], best
