#!/usr/bin/env bash
# Start the IR Analysis app. The first run installs what it needs.
set -e
cd "$(dirname "${BASH_SOURCE[0]}")"

if [ ! -x venv/bin/python ]; then
    echo "Setting up for the first time..."
    python3 -m venv venv
fi

if ! venv/bin/python -c "import flask, bs4, brukeropus, jcamp, matplotlib, numpy, openpyxl, pandas, PIL.ImageTk, requests, scipy" 2>/dev/null; then
    echo "Installing packages..."
    venv/bin/python -m pip install -q -r requirements.txt
fi

if ! venv/bin/python -c "import tkinter" 2>/dev/null; then
    echo "Tkinter is missing. Install it, then try again:"
    echo "    sudo apt install python3-tk"
    exit 1
fi

exec venv/bin/python app.py "$@"
