"""
Adiabatic gas calculations, with the same equations as Chem_Cal.py.

    T V^(γ-1) = constant      P V^γ = constant      T^γ P^(1-γ) = constant
"""

import math

# Each option: the values it needs, and the equation.
EQUATIONS = {
    "final_temperature": [
        (("initial_temperature", "initial_volume", "final_volume"),
         lambda g, ti, vi, vf: ti * (vi / vf) ** (g - 1)),
        (("initial_temperature", "initial_pressure", "final_pressure"),
         lambda g, ti, pi, pf: ti * (pf / pi) ** ((g - 1) / g)),
    ],
    "initial_temperature": [
        (("final_temperature", "initial_volume", "final_volume"),
         lambda g, tf, vi, vf: tf / (vi / vf) ** (g - 1)),
        (("final_temperature", "initial_pressure", "final_pressure"),
         lambda g, tf, pi, pf: tf * (pi / pf) ** ((g - 1) / g)),
    ],
    "final_volume": [
        (("initial_volume", "initial_temperature", "final_temperature"),
         lambda g, vi, ti, tf: vi * (ti / tf) ** (1 / (g - 1))),
        (("initial_volume", "initial_pressure", "final_pressure"),
         lambda g, vi, pi, pf: vi * (pi / pf) ** (1 / g)),
    ],
    "initial_volume": [
        (("final_volume", "initial_temperature", "final_temperature"),
         lambda g, vf, ti, tf: vf * (tf / ti) ** (1 / (g - 1))),
        (("final_volume", "initial_pressure", "final_pressure"),
         lambda g, vf, pi, pf: vf * (pf / pi) ** (1 / g)),
    ],
    "final_pressure": [
        (("initial_pressure", "initial_temperature", "final_temperature"),
         lambda g, pi, ti, tf: pi * (tf / ti) ** (g / (g - 1))),
    ],
}


def calculate(target, gamma, values):

    if target not in EQUATIONS:
        raise ValueError("Choose what you want to calculate.")

    def number(value, label):
        try:
            result = float(value)
        except (TypeError, ValueError):
            raise ValueError(f"Enter a number for {label}.") from None

        if not math.isfinite(result) or result <= 0:
            raise ValueError(f"{label.capitalize()} must be above zero.")

        return result

    gamma = number(gamma, "γ")

    if gamma <= 1:
        raise ValueError("γ must be greater than 1.")

    for needed, equation in EQUATIONS[target]:
        if set(needed) == set(values):
            numbers = [
                number(values[key], key.replace("_", " "))
                for key in needed
            ]

            try:
                result = equation(gamma, *numbers)
            except OverflowError:
                result = math.inf

            if not math.isfinite(result) or result == 0:
                raise ValueError(
                    "These values give a result too large or too small "
                    "to show. Check the numbers."
                )

            return result

    raise ValueError("Those values cannot be used for this calculation.")
