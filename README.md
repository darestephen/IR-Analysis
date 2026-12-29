# IR Analysis

Identify compounds from their infrared spectra by comparing them with a library
of reference spectra.

## Start the app

```bash
cd ir_code
./start_app.sh
```

The first start installs the packages it needs. The app then opens in your
browser and only accepts connections from your own computer. Press Ctrl + C in
the terminal to stop it.

The original menu program still works: `python main.py`.

## What it does

| Page | Purpose |
|---|---|
| Identify | Name the compound, or the compounds in a mixture, and list functional groups |
| Add spectra | Download common compounds from NIST or add your own files |
| Library | View, compare and remove reference spectra, and check accuracy |
| Calculator | Adiabatic gas calculations |
| Files | Open and download everything the app has saved |

## Files it can read

Thermo/Nicolet `.spa`, Bruker OPUS (`.0`, `.1`, ...), PerkinElmer `.sp` and
`.asp`, GRAMS `.spc`, JCAMP-DX (plain and compressed), `.csv`, `.txt`, `.dpt`
and other text files, and `.xlsx`. For anything else, export CSV or JCAMP-DX
from the instrument software. Raw scans, Raman and NMR files are refused.

## What to expect

The app can only name compounds that are in its library. Start with **Add
spectra > Common compounds from NIST**, and add known compounds run on your own
instrument.

In development, 58 independent measurements of 17 compounds (28 from NIST and
GRAMS files, 30 from a Bruker Tensor 27) were compared with a library of 221
compounds, never with themselves. All 58 were ranked first; the older scoring
managed 52. When the compound was left out of the library, a wrong compound was
reported as a strong match in 6 of 236 cases, each time a close relative. Most
of these tests were gases, so check liquids and solids on your own samples:
**Library > Check accuracy** repeats the test with your library.

Similarity is a score, not a probability. Confirm important results with a
reference sample or another method such as NMR or GC-MS.

Files are saved in `Downloads/IR_Analysis`. Spectra are stored in
`~/IR_Spectra/compound_spectra.db`.

## Code

- `ir_code/spectrum_reader.py` – reads instrument files
- `ir_code/matcher.py` – matching, air removal and mixtures
- `ir_code/functional_groups.py` – functional groups
- `ir_code/nist_library.py` – NIST downloads
- `ir_code/webapp/` – browser app: `server.py`, `service.py`, `static/`
- `ir_code/main.py` – the original menu program, with its original scoring in
  `Multiple_Compounds.py`
