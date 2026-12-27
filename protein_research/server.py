"""Build 6 (second half): a small HTTP JSON API server.

This serves the API functions from api.py over HTTP, using only
Python's standard library (http.server) - no extra packages.

Start it with the command-line program:

    python -m protein_research serve            (port 8000)
    python -m protein_research serve --port 8123

(or directly: python -m protein_research.server [--port N])

Endpoints (JSON in, JSON out):

    GET  /health     -> {"status": "ok"}
    POST /translate  {"dna": "ATGTTT..."}        -> {"protein": "MF..."}
                     {"dna": "...", "to_stop": true} also works
    POST /weight     {"sequence": "ACDE..."}      -> {"molecular_weight": ...}
    POST /report     {"sequence": "ACDE..."}      -> the report dictionary
                                                      from api.report

If the input is wrong (bad JSON, a missing field, or a sequence
the library rejects), the answer is HTTP 400 with a JSON body
like {"error": "..."} carrying the clear message. An unknown
path gets HTTP 404, also as JSON.
"""

import argparse
import json
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from . import api
from .composition import molecular_weight


class ApiHandler(BaseHTTPRequestHandler):
    """Answers the HTTP requests described at the top of this file."""

    # -- small helpers -------------------------------------------------

    def _send_json(self, status_code, data):
        """Send a JSON answer with the given HTTP status code."""
        body = json.dumps(data).encode("utf-8")
        self.send_response(status_code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _read_json_body(self):
        """Read the request body and return it as a dictionary.

        Raises ValueError with a clear message if the body is not
        a JSON object.
        """
        length = int(self.headers.get("Content-Length") or 0)
        raw = self.rfile.read(length) if length > 0 else b""
        try:
            data = json.loads(raw.decode("utf-8"))
        except (ValueError, UnicodeDecodeError):
            raise ValueError("The request body is not valid JSON.")
        if not isinstance(data, dict):
            raise ValueError("The request body must be a JSON object, "
                             "for example {\"dna\": \"ATGTTT\"}.")
        return data

    def _field(self, data, name):
        """Return one required string field from the request body."""
        value = data.get(name)
        if not isinstance(value, str):
            raise ValueError(
                "The request body needs a string field called %r." % name
            )
        return value

    # -- the endpoints ---------------------------------------------------

    def do_GET(self):
        if self.path == "/health":
            self._send_json(200, {"status": "ok"})
        else:
            self._send_json(404, {"error": "Unknown path: %s" % self.path})

    def do_POST(self):
        try:
            data = self._read_json_body()
            if self.path == "/translate":
                dna = self._field(data, "dna")
                result = api.translate_dna(dna, to_stop=bool(data.get("to_stop", False)))
            elif self.path == "/weight":
                sequence = self._field(data, "sequence")
                result = {"molecular_weight": molecular_weight(sequence)}
            elif self.path == "/report":
                sequence = self._field(data, "sequence")
                result = api.report(sequence)
            else:
                self._send_json(404, {"error": "Unknown path: %s" % self.path})
                return
        except ValueError as error:
            # Bad JSON, a missing field, or a sequence the library
            # rejected: answer 400 with the clear message.
            self._send_json(400, {"error": str(error)})
            return
        self._send_json(200, result)

    # Keep the server quiet: do not print one log line per request.
    def log_message(self, format, *args):
        pass


def make_server(port=8000, host="127.0.0.1"):
    """Create (but do not start) the HTTP server.

    Split out from run() so the tests can start a server on a
    free port, use it, and shut it down again.
    """
    return ThreadingHTTPServer((host, port), ApiHandler)


def run(port=8000):
    """Start the server and keep it running until Ctrl+C."""
    server = make_server(port)
    print("protein_research API listening on http://127.0.0.1:%d" % port)
    print("Endpoints: GET /health, POST /translate, POST /weight, POST /report")
    print("Press Ctrl+C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        server.server_close()


def main(argv=None):
    """Command-line entry for: python -m protein_research.server"""
    parser = argparse.ArgumentParser(
        prog="protein_research.server",
        description="Serve the protein_research API over HTTP (JSON).",
    )
    parser.add_argument("--port", type=int, default=8000,
                        help="port to listen on (default: 8000)")
    args = parser.parse_args(argv)
    run(args.port)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
