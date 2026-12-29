"""
Start the browser app:

    python app.py

The menu program still works as before: python main.py
"""

import argparse

try:
    from webapp.server import run
except ModuleNotFoundError as error:
    raise SystemExit(
        f"\nA package is missing: {error.name}\n"
        "Install the packages with:\n\n"
        "    pip install -r requirements.txt\n"
    )

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="IR Analysis app")
    parser.add_argument("--port", type=int)
    parser.add_argument("--no-browser", action="store_true")
    options = parser.parse_args()

    run(open_browser=not options.no_browser, port=options.port)
