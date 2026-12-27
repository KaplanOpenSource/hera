"""A tiny local Ollama stand-in: answers /api/tags and streams /api/pull lines."""
import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


class FakeOllama:
    """Serves on a free port. Set models, pull_lines and hold before the call."""

    def __init__(self) -> None:
        self.models: list[str] = []
        self.pull_lines: list[dict] = []
        # While set and not released, the pull stays open after its lines.
        self.hold = threading.Event()
        self.release = threading.Event()
        self.pulled: list[dict] = []
        self._server = ThreadingHTTPServer(("127.0.0.1", 0), _handler_for(self))
        self._thread = threading.Thread(target=self._server.serve_forever, daemon=True)
        self._thread.start()

    @property
    def url(self) -> str:
        return f"http://127.0.0.1:{self._server.server_address[1]}"

    def stop(self) -> None:
        self.release.set()
        self._server.shutdown()
        self._server.server_close()


def _handler_for(fake: FakeOllama):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            body = json.dumps({"models": [{"name": n} for n in fake.models]}).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            length = int(self.headers["Content-Length"])
            fake.pulled.append(json.loads(self.rfile.read(length)))
            self.send_response(200)
            self.send_header("Content-Type", "application/x-ndjson")
            self.end_headers()
            for line in fake.pull_lines:
                self.wfile.write((json.dumps(line) + "\n").encode())
                self.wfile.flush()
            if fake.hold.is_set():
                fake.release.wait(10)

    return Handler
