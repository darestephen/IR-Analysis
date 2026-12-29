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
| Identify | Compare a `.csv` or `.jdx` spectrum with the whole library and look for mixtures |
| Add spectra | Download spectra from NIST or import `.jdx` files |
| Library | View, compare and remove stored spectra and their Fourier transforms |
| Calculator | Adiabatic gas calculations |
| Files | Open and download everything the app has saved |

Files are saved in `Downloads/IR_Analysis`. Spectra are stored in
`~/IR_Spectra/compound_spectra.db`.

## Reading the results

Similarity is a score, not a probability. Similar compounds, such as butanol
and pentane, can score above 80%, and a compound that is not in the library
cannot be identified.

## Code

- `ir_code/webapp/` – browser app: `server.py` (web server), `service.py`
  (calls the analysis code), `static/` (interface)
- `ir_code/Multiple_Compounds.py` – scoring and mixture search
- `ir_code/Fourier.py`, `ir_code/Get_jdx.py` – decoding, FFT and NIST downloads
- `ir_code/databasis.py` – database
