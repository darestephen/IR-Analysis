"""
Read an IR spectrum from almost any instrument.

read_spectrum(path) returns a Spectrum with wavenumbers in cm-1 (low to
high) and absorbance, whatever the file used. Supported files:

    JCAMP-DX              .jdx .dx .jcm .jcamp (plain and compressed)
    Thermo / Nicolet      .spa
    Bruker OPUS           .0 .1 .0000 ...
    PerkinElmer           .sp .asp
    GRAMS / Galactic      .spc
    Text and Excel        .csv .txt .tsv .dat .dpt .asc .prn .xy .xlsx
"""

import csv
import io
import re
import struct
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

MINIMUM_POINTS = 30

JCAMP_SUFFIXES = {".jdx", ".dx", ".jcm", ".jcamp"}
TEXT_SUFFIXES = {
    ".csv", ".txt", ".tsv", ".dat", ".dpt", ".asc", ".prn", ".xy", ".asp"
}
SUPPORTED = (
    JCAMP_SUFFIXES | TEXT_SUFFIXES
    | {".spa", ".sp", ".spc", ".xlsx"}
)

SIGNALS = {
    "absorbance": "absorbance",
    "transmittance": "transmittance (0 to 1)",
    "percent": "transmittance (%)",
}


class UnreadableSpectrum(ValueError):
    """The file cannot be used; the message says why."""


@dataclass
class Spectrum:
    x: np.ndarray
    absorbance: np.ndarray
    title: str = ""
    file_type: str = ""
    signal: str = "absorbance"
    phase: str = "unknown"
    cas: str = ""
    formula: str = ""
    notes: list = field(default_factory=list)


@dataclass
class _Raw:
    x: np.ndarray
    y: np.ndarray
    x_unit: str = ""
    y_unit: str = ""
    file_type: str = ""
    title: str = ""
    state: str = ""
    cas: str = ""
    formula: str = ""
    notes: list = field(default_factory=list)


def is_supported(filename):

    suffix = Path(str(filename)).suffix.lower()

    return suffix in SUPPORTED or bool(re.fullmatch(r"\.\d{1,4}", suffix))


# ============================================================
# JCAMP-DX
# ============================================================

_SQZ = {c: str(i) for i, c in enumerate("@ABCDEFGHI")}
_SQZ.update({c: f"-{i}" for i, c in enumerate("abcdefghi", 1)})
_DIF = {c: str(i) for i, c in enumerate("%JKLMNOPQR")}
_DIF.update({c: f"-{i}" for i, c in enumerate("jklmnopqr", 1)})
_DUP = {c: str(i) for i, c in enumerate("STUVWXYZs", 1)}

_TOKEN = re.compile(
    r"(?P<dup>[S-Zs]\d*)"
    r"|(?P<dif>[%J-Rj-r]\d*)"
    r"|(?P<sqz>[@A-Ia-i]\d*)"
    r"|(?P<num>[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)"
    r"|(?P<unknown>\?)"
)


def _jcamp_tokens(line):

    # In plain files an E is an exponent, in packed files it is a digit.
    for match in _TOKEN.finditer(line):
        kind = match.lastgroup
        text = match.group()

        if kind == "num":
            yield "value", float(text)
        elif kind == "sqz":
            yield "value", float(_SQZ[text[0]] + text[1:])
        elif kind == "dif":
            yield "dif", float(_DIF[text[0]] + text[1:])
        elif kind == "dup":
            yield "dup", int(_DUP[text[0]] + text[1:])
        else:
            yield "value", np.nan


def _jcamp_xydata(lines):
    """Decode (X++(Y..Y)). Returns the first X of each line and all Y."""

    starts = []
    values = []
    ended_in_dif = False

    for line in lines:
        tokens = list(_jcamp_tokens(line))

        if len(tokens) < 2 or tokens[0][0] != "value":
            continue

        first_x = tokens[0][1]
        row = []
        last = None
        in_dif = False

        for kind, number in tokens[1:]:
            if kind == "value":
                row.append(number)
                last = ("value", number)
                in_dif = False
            elif kind == "dif":
                base = row[-1] if row else (values[-1] if values else 0.0)
                row.append(base + number)
                last = ("dif", number)
                in_dif = True
            elif last is not None:
                for _ in range(number - 1):
                    row.append(
                        row[-1] + last[1] if last[0] == "dif" else last[1]
                    )

        # After a difference-coded line, the next line repeats its last Y.
        if ended_in_dif and row and values:
            row = row[1:]
            index = len(values) - 1
        else:
            index = len(values)

        starts.append((index, first_x))
        values.extend(row)
        ended_in_dif = in_dif

    return starts, np.asarray(values, dtype=float)


def _to_float(text, default=None):

    match = re.search(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", text or "")

    return float(match.group()) if match else default


def _read_jcamp(path):

    text = path.read_text(encoding="utf-8", errors="replace")
    blocks = []
    header = {}
    data = None
    key = None

    for line in text.splitlines():
        line = line.split("$$")[0].rstrip()
        match = re.match(r"\s*##(.*?)=(.*)", line)

        if match:
            key = re.sub(r"[\s_\-/]", "", match.group(1)).upper()
            value = match.group(2).strip()
            data = None

            if key == "TITLE":
                header = {}

            if key in ("XYDATA", "XYPOINTS", "PEAKTABLE"):
                data = []
                blocks.append((dict(header), key, value, data))
            else:
                header.setdefault(key, value)
        elif data is not None and line.strip():
            data.append(line)

    # Prefer the block that says it is an infrared spectrum.
    blocks = [b for b in blocks if b[1] != "PEAKTABLE" and b[3]]

    if not blocks:
        raise UnreadableSpectrum(
            "This JCAMP file has no spectrum in it that can be read."
        )

    infrared = [
        b for b in blocks if "INFRARED" in b[0].get("DATATYPE", "").upper()
    ]
    kinds = {b[0].get("DATATYPE", "").upper() for b in blocks}

    if not infrared and any(
        word in kind for kind in kinds
        for word in ("NMR", "MASS", "RAMAN", "UV")
    ):
        raise UnreadableSpectrum(
            f"This is not an infrared spectrum. The file says "
            f"\"{sorted(kinds)[0].title()}\"."
        )

    header, key, form, lines = (infrared or blocks)[0]
    x_factor = _to_float(header.get("XFACTOR"), 1.0) or 1.0
    y_factor = _to_float(header.get("YFACTOR"), 1.0) or 1.0

    if "XY..XY" in form.replace(" ", "").upper() or key == "XYPOINTS":
        numbers = np.array([
            float(n) for line in lines for n in re.findall(
                r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", line
            )
        ])
        numbers = numbers[:len(numbers) // 2 * 2]
        x, y = numbers[::2] * x_factor, numbers[1::2] * y_factor
    else:
        starts, y = _jcamp_xydata(lines)
        points = _to_float(header.get("NPOINTS"))

        if points and len(y) > points:
            y = y[:int(points)]

        first = _to_float(header.get("FIRSTX"))
        last = _to_float(header.get("LASTX"))

        if (
            first is not None and last is not None and first != last
            and points and abs(len(y) - points) <= 1
        ):
            x = np.linspace(first, last, len(y))
        elif len(starts) > 1:
            # Work out X from the value printed at the start of each line.
            index, value = np.array(starts).T
            slope, offset = np.polyfit(index, value * x_factor, 1)
            x = offset + slope * np.arange(len(y))
        else:
            raise UnreadableSpectrum(
                "This JCAMP file does not say which wavenumbers it covers."
            )

        y = y * y_factor

    return _Raw(
        x, y,
        header.get("XUNITS", ""),
        header.get("YUNITS", ""),
        "JCAMP-DX",
        header.get("TITLE", ""),
        " ".join(
            header.get(k, "") for k in
            ("STATE", "SAMPLINGPROCEDURE", "SAMPLEDESCRIPTION")
        ),
        header.get("CASREGISTRYNO", ""),
        header.get("MOLFORM", ""),
    )


# ============================================================
# THERMO / NICOLET OMNIC
# ============================================================

def _read_spa(path):

    data = path.read_bytes()

    if not data.startswith(b"Spectral Data File"):
        raise UnreadableSpectrum("This is not a Thermo .spa spectrum.")

    entries = {}

    for position in range(304, min(len(data) - 16, 304 + 16 * 60), 16):
        key = data[position]

        if key in (0, 1) and position > 304 and not any(
            data[position:position + 16]
        ):
            break

        offset, size = struct.unpack_from("<ii", data, position + 2)

        if 0 < offset < len(data):
            entries.setdefault(key, (offset, size))

    if 2 not in entries or 3 not in entries:
        raise UnreadableSpectrum(
            "This .spa file holds no processed spectrum."
        )

    head = entries[2][0]
    points, x_code, y_code = struct.unpack_from("<iii", data, head + 4)
    x_code, y_code = data[head + 8], data[head + 12]
    first, last = struct.unpack_from("<ff", data, head + 16)
    offset, size = entries[3]
    y = np.frombuffer(data, "<f4", min(points, size // 4), offset)

    x_units = {1: "cm-1", 2: "", 3: "nm", 4: "um", 32: "raman"}
    y_units = {
        11: "reflectance %", 12: "log(1/r)", 13: "", 15: "single beam",
        16: "transmittance %", 17: "absorbance", 20: "kubelka-munk",
        21: "reflectance", 22: "interferogram", 26: "photoacoustic",
        31: "raman",
    }

    if x_code == 32 or y_code == 31:
        raise UnreadableSpectrum(
            "This is a Raman spectrum. The app needs an infrared one."
        )

    return _Raw(
        np.linspace(first, last, len(y)), y.astype(float),
        x_units.get(x_code, ""), y_units.get(y_code, ""),
        "Thermo SPA",
        data[30:285].split(b"\0")[0].decode("latin-1").strip(),
    )


# ============================================================
# BRUKER OPUS
# ============================================================

def _read_opus(path):

    try:
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from brukeropus import read_opus
            opus = read_opus(str(path))
    except ImportError:
        raise UnreadableSpectrum(
            "Reading Bruker files needs one more package. Run: "
            "pip install brukeropus"
        ) from None
    except Exception as error:
        raise UnreadableSpectrum(
            f"This Bruker file could not be read ({error})."
        ) from None

    if not getattr(opus, "is_opus", False):
        raise UnreadableSpectrum("This is not a Bruker OPUS file.")

    for key, unit in (
        ("a", "absorbance"), ("t", "transmittance"), ("atr", "absorbance"),
        ("logr", "log(1/r)"), ("km", "kubelka-munk"), ("r", "reflectance"),
    ):
        block = getattr(opus, key, None)

        if block is not None and hasattr(block, "y"):
            title = str(getattr(opus.params, "snm", "") or "")
            state = str(getattr(opus.params, "sfm", "") or "")
            accessory = str(getattr(opus.params, "acc", "") or "")
            return _Raw(
                np.asarray(block.x, float),
                np.asarray(block.y, float).reshape(-1)[:len(block.x)],
                "cm-1", unit, "Bruker OPUS", title, f"{state} {accessory}",
            )

    raise UnreadableSpectrum(
        "This Bruker file has only a raw scan, not a finished spectrum. In "
        "OPUS, save the absorbance or transmittance spectrum."
    )


# ============================================================
# PERKINELMER
# ============================================================

def _read_sp(path):

    data = path.read_bytes()

    if not data.startswith(b"PEPE"):
        if data.startswith(b"PE"):
            raise UnreadableSpectrum(
                "This is an old PerkinElmer format. Export the spectrum as "
                "CSV or JCAMP-DX and use that file."
            )
        raise UnreadableSpectrum("This is not a PerkinElmer .sp file.")

    found = {}

    def walk(start, end):

        while start + 6 <= end:
            block, size = struct.unpack_from("<Hi", data, start)
            start += 6

            if size < 0 or start + size > end:
                return

            if block == 35698:
                found["x"] = struct.unpack_from("<dd", data, start + 2)
            elif block == 35701:
                found["n"] = struct.unpack_from("<I", data, start + 2)[0]
            elif block == 35708:
                length = struct.unpack_from("<I", data, start + 2)[0]
                found["y"] = np.frombuffer(
                    data, "<f8", length // 8, start + 6
                )
            elif block in (35697, 35703):
                size_of = struct.unpack_from("<H", data, start + 2)[0]
                text = data[start + 4:start + 4 + size_of]
                found.setdefault(
                    "labels", []
                ).append(text.decode("latin-1", "ignore"))
            elif block == 120:
                walk(start, start + size)

            start += size

    walk(44, len(data))

    if "x" not in found or "y" not in found:
        raise UnreadableSpectrum(
            "No spectrum was found in this PerkinElmer file. Export it as "
            "CSV and use that file."
        )

    labels = " ".join(found.get("labels", []))
    unit = (
        "transmittance %" if "%T" in labels
        else "absorbance" if re.search(r"\bA\b", labels) else ""
    )

    return _Raw(
        np.linspace(*found["x"], len(found["y"])),
        found["y"].astype(float), "cm-1", unit, "PerkinElmer SP",
        data[4:44].decode("latin-1", "ignore").strip("\0 "),
    )


# ============================================================
# GRAMS / GALACTIC SPC
# ============================================================

_SPC_X = {1: "cm-1", 2: "um", 3: "nm", 13: "raman"}
_SPC_Y = {
    1: "interferogram", 2: "absorbance", 3: "kubelka-munk",
    11: "transmittance %", 12: "log(1/r)", 128: "transmittance",
    129: "reflectance", 131: "single beam",
}


def _read_spc(path):

    data = path.read_bytes()

    if len(data) < 256:
        raise UnreadableSpectrum("This .spc file is too short.")

    flags, version = data[0], data[1]
    notes = []

    if version in (0x4B, 0x4C):
        order = "<" if version == 0x4B else ">"
        exponent = struct.unpack_from("b", data, 3)[0]
        points = struct.unpack_from(order + "I", data, 4)[0]
        first, last = struct.unpack_from(order + "dd", data, 8)
        count = struct.unpack_from(order + "I", data, 24)[0]
        x_code, y_code = data[28], data[29]
        title = data[88:218]
        position = 512

        if flags & 0x80 and not flags & 0x40:
            x = np.frombuffer(data, order + "f4", points, position)
            position += 4 * points
        else:
            x = None
    elif version == 0x4D:
        order = "<"
        exponent = struct.unpack_from("<h", data, 2)[0]
        points, first, last = struct.unpack_from("<fff", data, 4)
        points = int(points)
        x_code, y_code = data[16], data[17]
        title = data[64:194]
        count = 1
        x = None
        position = 224
    else:
        raise UnreadableSpectrum("This .spc file is not a GRAMS spectrum.")

    if count > 1:
        notes.append(
            f"The file holds {count} spectra. The first one was used."
        )

    sub_flags, sub_exponent = struct.unpack_from("bb", data, position)
    sub_points = struct.unpack_from(order + "I", data, position + 16)[0]
    position += 32

    if flags & 0x40:
        points = sub_points or points
        x = np.frombuffer(data, order + "f4", points, position)
        position += 4 * points

    if version != 0x4D and (flags & 0x04 or count > 1):
        exponent = sub_exponent

    if exponent == -128:
        y = np.frombuffer(data, order + "f4", points, position).astype(float)
    elif flags & 0x01:
        y = np.frombuffer(data, order + "i2", points, position)
        y = y * 2.0 ** (exponent - 16)
    elif version == 0x4D:
        words = np.frombuffer(data, "<u2", points * 2, position)
        y = (
            words[::2].astype(np.uint32) << 16 | words[1::2]
        ).astype(np.int32) * 2.0 ** (exponent - 32)
    else:
        y = np.frombuffer(data, order + "i4", points, position)
        y = y * 2.0 ** (exponent - 32)

    if x is None:
        x = np.linspace(first, last, points)

    if x_code == 13:
        raise UnreadableSpectrum(
            "This is a Raman spectrum. The app needs an infrared one."
        )

    return _Raw(
        x.astype(float), y, _SPC_X.get(x_code, ""), _SPC_Y.get(y_code, ""),
        "GRAMS SPC", title.split(b"\0")[0].decode("latin-1").strip(),
        notes=notes,
    )


# ============================================================
# TEXT AND EXCEL
# ============================================================

def _number(cell, decimal_comma=False):

    cell = str(cell).strip().strip('"').strip()

    if decimal_comma:
        cell = cell.replace(".", "").replace(",", ".")

    try:
        return float(cell)
    except ValueError:
        return None


def _table(rows, decimal_comma=False):
    """Find the longest run of numeric rows and the words above it."""

    best = (0, 0, 0)
    start = None
    width = 0
    parsed = [
        [_number(cell, decimal_comma) for cell in row if str(cell).strip()]
        for row in rows
    ]

    for index, row in enumerate([*parsed, []]):
        good = len(row) >= 2 and all(v is not None for v in row[:2])

        if good and start is None:
            start = index
        elif not good and start is not None:
            if index - start > best[1] - best[0]:
                best = (start, index, 0)
            start = None

    first, last, _ = best

    if last - first < MINIMUM_POINTS:
        return None

    width = min(len(r) for r in parsed[first:last])
    numbers = np.array([
        [np.nan if v is None else v for v in row[:max(2, width)]]
        for row in parsed[first:last]
    ], dtype=float)
    above = [
        [str(c).strip().strip('"') for c in row] for row in rows[:first]
    ]

    return numbers, above


def _from_table(table, file_type, title=""):

    numbers, above = table
    heading = above[-1] if above and len(above[-1]) >= 2 else ["", ""]
    words = " ".join(" ".join(row) for row in above[-40:])
    x_unit, y_unit = heading[0], heading[1]

    # Take units from the lines above when the columns are not named.
    if not _y_kind(y_unit):
        for pattern, unit in (
            (r"%\s*T\b|percent.{0,3}trans|trans\w*\s*[\[(]?%", "%T"),
            (r"transmit|transmission", "transmittance"),
            (r"absorb|\bA\.?U\b", "absorbance"),
        ):
            if re.search(pattern, words, re.I):
                y_unit = unit
                break

    if not _x_kind(x_unit):
        match = re.search(
            r"cm\s*\^?-?1|1/cm|wave\s*number|micromet|microns?|µm|nanomet",
            words, re.I
        )
        x_unit = match.group() if match else ""

    notes = []

    if numbers.shape[1] > 2:
        notes.append(
            f"The file has {numbers.shape[1]} columns. The first two were "
            "used."
        )

    return _Raw(
        numbers[:, 0], numbers[:, 1], x_unit, y_unit, file_type, title,
        words, notes=notes
    )


def _read_text(path):

    raw = path.read_bytes()

    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        text = raw.decode("utf-16", errors="replace")
    else:
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = raw.decode("latin-1")

    if text.lstrip().startswith("##") and "##TITLE" in text[:2000].upper():
        return _read_jcamp(path)

    lines = [line for line in text.splitlines() if line.strip()]

    if path.suffix.lower() == ".asp":
        values = [_number(line) for line in lines]

        if len(values) > 40 and None not in values[:3]:
            points, first, last = int(values[0]), values[1], values[2]
            y = np.array([v for v in values[-points:] if v is not None])
            return _Raw(
                np.linspace(first, last, len(y)), y, "cm-1", "",
                "PerkinElmer ASP"
            )

    tables = []

    for delimiter, comma in (
        ("\t", False), (";", False), (",", False), (None, False),
        ("\t", True), (";", True), (None, True),
    ):
        # "4000,5;0,98" - commas are decimals when they are not separators.
        if comma and not re.search(r"\d,\d", text):
            continue

        if delimiter is None:
            rows = [line.split() for line in lines]
        else:
            rows = list(csv.reader(io.StringIO("\n".join(lines)),
                                   delimiter=delimiter))

        table = _table(rows, comma)

        if table is not None:
            tables.append(table)

    if not tables:
        raise UnreadableSpectrum(
            "No spectrum was found in this file. It needs a column of "
            "wavenumbers and a column of absorbance or transmittance."
        )

    # The right separator gives the most rows, and X values in order.
    def quality(table):
        x = table[0][:, 0]
        steps = np.diff(x)
        ordered = max(np.mean(steps > 0), np.mean(steps < 0))
        return round(ordered, 2), len(x)

    return _from_table(max(tables, key=quality), "Text file")


def _read_excel(path):

    import pandas as pd

    try:
        sheets = pd.read_excel(path, header=None, sheet_name=None)
    except ImportError:
        raise UnreadableSpectrum(
            "Reading Excel files needs one more package. Run: "
            "pip install openpyxl"
        ) from None
    except Exception:
        raise UnreadableSpectrum("This Excel file could not be opened.") \
            from None

    for sheet in sheets.values():
        table = _table(sheet.fillna("").astype(str).values.tolist())

        if table is not None:
            return _from_table(table, "Excel file")

    raise UnreadableSpectrum(
        "No sheet has a column of wavenumbers next to a column of "
        "absorbance or transmittance."
    )


# ============================================================
# UNITS
# ============================================================

def _x_kind(unit):

    unit = str(unit).lower().replace(" ", "")

    if "raman" in unit:
        return "raman"
    if re.search(r"cm\^?-?1|1/cm|cm⁻|cm\^-\^1|wavenumber|kayser", unit):
        return "cm-1"
    if re.search(r"micro|µm|μm|\bum\b|micron", unit):
        return "um"
    if re.search(r"nanomet|\bnm\b|\(nm\)", unit):
        return "nm"

    return ""


def _y_kind(unit):

    text = str(unit).strip().lower()

    if not text:
        return ""
    if re.search(r"interferogram|single.?beam|volts", text):
        return "raw"
    if re.search(r"absorb|^a$|^abs|a\.u|^au$|log\(1/|kubelka|micromol|epsilon"
                 r"|photoacoustic|extinction", text):
        return "absorbance"
    if re.search(r"%|percent", text):
        return "percent"
    if re.search(r"trans|^t$|reflect", text):
        return "transmittance"

    return ""


def _guess_signal(y):
    """Peaks point down in transmittance and up in absorbance."""

    low, middle, high = np.nanpercentile(y, [1, 50, 99])
    points_down = high - middle < middle - low

    if not points_down:
        return "absorbance"

    return "percent" if high > 2 else "transmittance"


def _phase(state):

    text = str(state).lower()

    if re.search(r"\b(gas|vapou?r)\b", text):
        return "gas"
    if re.search(r"\b(liquid|neat|solution|film|melt|soln)\b", text):
        return "liquid"
    if re.search(r"\b(solid|kbr|mull|nujol|pellet|crystal|powder|disc|disk)\b",
                 text):
        return "solid"

    return "unknown"


# ============================================================
# PUBLIC FUNCTION
# ============================================================

def _load(path):

    suffix = path.suffix.lower()
    start = path.read_bytes()[:64]

    # What is inside the file matters more than its name.
    if start.startswith(b"Spectral Data File"):
        return _read_spa(path)
    if start.startswith((b"\n\n\xfe\xfe", b"\x0a\x0a\xfe\xfe")):
        return _read_opus(path)
    if start.startswith(b"PEPE"):
        return _read_sp(path)
    if suffix in JCAMP_SUFFIXES:
        return _read_jcamp(path)
    if suffix == ".spc":
        return _read_spc(path)
    if suffix == ".spa":
        return _read_spa(path)
    if suffix == ".sp":
        return _read_sp(path)
    if suffix == ".xlsx":
        return _read_excel(path)
    if suffix == ".xls":
        raise UnreadableSpectrum("Save this Excel file as .xlsx first.")
    if suffix in (".spg", ".srs"):
        raise UnreadableSpectrum(
            "This file holds a series of spectra. Export the one you need "
            "as .spa or .csv."
        )
    if re.fullmatch(r"\.\d{1,4}", suffix):
        return _read_opus(path)
    if b"\0" in start and not start.startswith((b"\xff\xfe", b"\xfe\xff")):
        raise UnreadableSpectrum(
            "This file type is not supported. Export the spectrum as CSV "
            "or JCAMP-DX from the instrument software."
        )

    return _read_text(path)


def read_spectrum(path, signal=None):
    """
    Read a spectrum file.

    signal can be "absorbance", "transmittance" or "percent" to overrule
    what the file says or what was worked out from its shape.
    """

    path = Path(path)

    try:
        raw = _load(path)
    except UnreadableSpectrum:
        raise
    except (struct.error, ValueError, IndexError, KeyError) as error:
        raise UnreadableSpectrum(
            "This file is damaged or in a layout the app does not know. "
            "Export the spectrum as CSV or JCAMP-DX and try again."
        ) from error

    notes = list(raw.notes)
    x = np.asarray(raw.x, dtype=float)
    y = np.asarray(raw.y, dtype=float)
    good = np.isfinite(x) & np.isfinite(y)
    x, y = x[good], y[good]

    if len(x) < MINIMUM_POINTS:
        raise UnreadableSpectrum(
            f"The file has only {len(x)} usable points."
        )

    # ---- wavenumbers
    unit = _x_kind(raw.x_unit)

    if unit == "raman":
        raise UnreadableSpectrum(
            "This is a Raman spectrum. The app needs an infrared one."
        )

    if not unit:
        if x.max() <= 60 and x.min() > 0:
            unit = "um"
            notes.append("The X values were read as micrometres.")
        else:
            unit = "cm-1"

    if unit in ("um", "nm"):
        if (x <= 0).any():
            keep = x > 0
            x, y = x[keep], y[keep]
        x = (1e4 if unit == "um" else 1e7) / x

    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    x, first = np.unique(x, return_index=True)
    y = y[first]

    inside = (x >= 200) & (x <= 6000)

    if inside.sum() < MINIMUM_POINTS or np.ptp(x[inside]) < 300:
        raise UnreadableSpectrum(
            f"This file covers {x.min():.0f} to {x.max():.0f} cm⁻¹. The app "
            "needs a mid-infrared spectrum, roughly 400 to 4000 cm⁻¹."
        )

    x, y = x[inside], y[inside]

    # ---- signal
    labelled = _y_kind(raw.y_unit)

    if labelled == "raw" and signal is None:
        raise UnreadableSpectrum(
            "This is a raw scan or background, not a finished spectrum. "
            "Save the absorbance or transmittance spectrum instead."
        )

    kind = signal or labelled

    if kind not in SIGNALS:
        kind = _guess_signal(y)
        notes.append(
            f"The file does not name its signal. It looks like "
            f"{SIGNALS[kind]}."
        )
    elif signal is None and kind != "absorbance":
        # "Transmittance" is used for both 0-1 and 0-100 scales.
        kind = "percent" if np.percentile(y, 99) > 2 else "transmittance"

    if np.ptp(y) < 1e-12:
        raise UnreadableSpectrum("The spectrum is a flat line.")

    if kind == "absorbance":
        absorbance = y
    else:
        fraction = y / (100.0 if kind == "percent" else 1.0)
        absorbance = -np.log10(np.clip(fraction, 1e-4, None))

    if re.search("micromol|epsilon", str(raw.y_unit), re.I):
        absorbance = absorbance / max(absorbance.max(), 1e-12)

    return Spectrum(
        x=x,
        absorbance=absorbance,
        title=raw.title.strip(),
        file_type=raw.file_type,
        signal=kind,
        phase=_phase(raw.state),
        cas=raw.cas.strip(),
        formula=raw.formula.replace(" ", ""),
        notes=notes,
    )
