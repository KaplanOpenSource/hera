"""A tiny local RAG stand-in: answers /health, POST /search and GET /stream like hera/utils/rag/serve.py."""
import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlsplit


class FakeRag:
    """Serves on a free port. Set model, chunks, tokens and stream_end first; searches and streams keep what was asked."""

    def __init__(self) -> None:
        self.model = "llama3"
        self.chunks: list[dict] = []
        self.tokens: list[str] = []
        self.searches: list[dict] = []
        self.streams: list[dict] = []
        # The last /stream value, like the real one; None ends the stream without it.
        self.stream_end: str | None = "[DONE]"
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
            url = urlsplit(self.path)
            if url.path == "/stream":
                self._stream({name: values[0] for name, values in parse_qs(url.query).items()})
                return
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

        def _stream(self, asked: dict):
            """The SSE text the real GET /stream sends, written a few bytes at a time."""
            fake.streams.append(asked)
            values = list(fake.tokens)
            if fake.stream_end is not None:
                values.append(fake.stream_end)
            body = "".join(f"data: {value}\n\n" for value in values).encode()
            self.send_response(200)
            self.send_header("Content-Type", "text/event-stream")
            self.end_headers()
            for start in range(0, len(body), 5):
                self.wfile.write(body[start:start + 5])
                self.wfile.flush()
            self.close_connection = True

        def _answer(self, answer: dict):
            body = json.dumps(answer).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    return Handler
