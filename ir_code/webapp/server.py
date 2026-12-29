"""Web server for the browser app. It only accepts this computer."""

import logging
import socket
import tempfile
import threading
import webbrowser
from pathlib import Path

from flask import Flask, abort, jsonify, request, send_from_directory
from werkzeug.exceptions import HTTPException

from . import calculator, service

STATIC = Path(__file__).resolve().parent / "static"

# penguin.linux.test is how a Chromebook can address its Linux container.
ALLOWED_HOSTS = {"localhost", "127.0.0.1", "penguin.linux.test"}

SPECTRUM_TYPES = {".csv", ".jdx", ".dx", ".jcamp"}
JCAMP_TYPES = SPECTRUM_TYPES - {".csv"}

app = Flask(__name__, static_folder=str(STATIC), static_url_path="/static")
app.config["MAX_CONTENT_LENGTH"] = 32 * 1024 * 1024
app.json.sort_keys = False


# ============================================================
# SAFETY AND ERRORS
# ============================================================

@app.before_request
def only_this_app():
    """Stop other websites from using the app through the browser."""

    if request.host.rsplit(":", 1)[0] not in ALLOWED_HOSTS:
        abort(403)

    if (
        request.method not in ("GET", "HEAD")
        and request.headers.get("X-IR-App") != "1"
    ):
        abort(403)


@app.after_request
def headers(response):

    response.headers["X-Content-Type-Options"] = "nosniff"
    response.headers["Cache-Control"] = "no-cache"
    response.headers["Content-Security-Policy"] = (
        "default-src 'self'; img-src 'self' data:; "
        "style-src 'self' 'unsafe-inline'; frame-ancestors 'none'"
    )
    return response


@app.errorhandler(Exception)
def show_error(error):

    if isinstance(error, HTTPException):
        message = (
            "That file is larger than 32 MB."
            if error.code == 413 else error.description
        )
        return jsonify(error=message), error.code

    if isinstance(error, LookupError) and not isinstance(
        error, (KeyError, IndexError)
    ):
        return jsonify(error=str(error)), 404

    if isinstance(error, (ValueError, RuntimeError)):
        return jsonify(error=str(error)), 400

    app.logger.exception("Unexpected error")
    return jsonify(
        error=f"Something went wrong: {type(error).__name__}: {error}"
    ), 500


def save_upload(upload, folder, allowed, label):

    # Browsers may send a path; only its last part matters.
    name = Path((upload.filename or "").replace("\\", "/")).name
    suffix = Path(name).suffix.lower()

    if suffix not in allowed:
        raise ValueError(
            f"{name or 'That file'} is not a supported type. "
            f"Use {label}."
        )

    path = Path(folder) / f"upload{len(list(Path(folder).iterdir()))}{suffix}"
    upload.save(path)

    return path, name


# ============================================================
# PAGES
# ============================================================

@app.get("/")
def index():
    return send_from_directory(STATIC, "index.html")


@app.get("/api/status")
def get_status():
    return jsonify(service.status())


@app.get("/api/compounds")
def get_compounds():
    return jsonify(service.list_compounds())


@app.get("/api/compounds/<int:record_id>")
def get_compound(record_id):
    return jsonify(service.get_compound(record_id))


@app.delete("/api/compounds/<int:record_id>")
def remove_compound(record_id):
    service.delete_compound(record_id)
    return jsonify(ok=True)


@app.post("/api/download")
def post_download():

    name = str((request.get_json() or {}).get("name", "")).strip()

    if not name:
        raise ValueError("Enter a compound name.")

    return jsonify(service.download(name))


@app.post("/api/import")
def post_import():

    upload = request.files.get("file")

    if upload is None:
        raise ValueError("Choose a .jdx file.")

    with tempfile.TemporaryDirectory() as folder:
        path, filename = save_upload(
            upload, folder, JCAMP_TYPES, "a .jdx or .dx file"
        )
        name = request.form.get("name", "").strip() or Path(filename).stem

        return jsonify(service.import_file(path, name))


@app.post("/api/identify")
def post_identify():

    upload = request.files.get("file")

    if upload is None:
        raise ValueError("Choose a .csv or .jdx file.")

    with tempfile.TemporaryDirectory() as folder:
        path, filename = save_upload(
            upload, folder, SPECTRUM_TYPES, "a .csv or .jdx file"
        )

        fft_upload = request.files.get("fft")
        fft_path = None

        if fft_upload is not None and fft_upload.filename:
            fft_path, _ = save_upload(
                fft_upload, folder, {".csv"}, "an FFT .csv file"
            )

        ids = {
            int(value) for value in request.form.get("ids", "").split(",")
            if value.strip()
        }

        return jsonify(service.identify(
            path,
            filename,
            fft_path=fft_path,
            ids=ids,
            maximum=int(request.form["maximum"])
            if request.form.get("maximum") else None,
            minimum=float(request.form["minimum"])
            if request.form.get("minimum") else None,
        ))


@app.post("/api/details/<key>")
def post_details(key):
    return jsonify(service.add_details(key))


@app.post("/api/calculate")
def post_calculate():

    data = request.get_json() or {}

    return jsonify(result=calculator.calculate(
        data.get("target"),
        data.get("gamma"),
        data.get("values") or {},
    ))


@app.get("/api/files")
def get_files():
    return jsonify(service.list_files())


@app.get("/files/<folder>/<path:name>")
def get_file(folder, name):

    if folder not in service.FOLDERS:
        abort(404)

    # send_from_directory refuses paths outside the folder.
    return send_from_directory(
        service.FOLDERS[folder],
        name,
        as_attachment="download" in request.args
    )


# ============================================================
# START
# ============================================================

def free_port(first=8765):

    for port in range(first, first + 20):
        with socket.socket() as test:
            if test.connect_ex(("127.0.0.1", port)) != 0:
                return port

    raise RuntimeError("No free port was found for the app.")


def run(open_browser=True, port=None):

    service.prepare()

    port = port or free_port()
    address = f"http://localhost:{port}"

    logging.getLogger("werkzeug").setLevel(logging.ERROR)

    print()
    print("=" * 60)
    print("IR ANALYSIS APP IS RUNNING")
    print("=" * 60)
    print(f"Open this in Chrome: {address}")
    print("Keep this window open. Press Ctrl + C to stop the app.")
    print("=" * 60)

    if open_browser:
        threading.Timer(1.0, webbrowser.open, [address]).start()

    app.run(host="127.0.0.1", port=port, threaded=True)
