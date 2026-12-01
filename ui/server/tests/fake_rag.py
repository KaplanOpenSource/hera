"""A tiny local RAG stand-in: answers /health and POST /search like hera/utils/rag/serve.py."""
import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


class FakeRag:
    """Serves on a free port. Set model and chunks before the call; searches keeps each /search body."""

    def __init__(self) -> None:
        self.model = "llama3"
        self.chunks: list[dict] = []
        self.searches: list[dict] = []
        self._server = ThreadingHTTPServer(("127.0.0.1", 0), _handler_for(self))
        self._thread = threading.Thread(target=self._server.serve_forever, daemon=True)
        self._thread.start()

    @property
    def url(self) -> str:
        return f"http://127.0.0.1:{self._server.server_address[1]}"

    def stop(self) -> None:
        self._server.shutdown()
        self._server.server_close()


def _handler_for(fake: FakeRag):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            if self.path != "/health":
                self.send_error(404)
                return
            self._answer({"status": "ok", "model": fake.model})

        def do_POST(self):
            if self.path != "/search":
                self.send_error(404)
                return
            asked = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            fake.searches.append(asked)
            self._answer({"query": asked["query"], "answer": None, "chunks": fake.chunks})

        def _answer(self, answer: dict):
            body = json.dumps(answer).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    return Handler
