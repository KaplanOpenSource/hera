"""A tiny local RAG stand-in: answers /health and POST /chat like hera/utils/rag/serve.py."""
import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

TOO_BIG_ERROR = "The prompt is too big for this model."


class FakeRag:
    """Serves on a free port. Set model, chunks, tokens, estimate, usage, too_big and chat_end first; chats keeps what was asked."""

    def __init__(self) -> None:
        self.model = "llama3"
        self.chunks: list[dict] = []
        self.tokens: list[str] = []
        self.chats: list[dict] = []
        # Sent before the tokens, like the real prompt_estimate line; None sends none.
        self.estimate: dict | None = None
        # Sent after the tokens, like the real usage line; None sends none.
        self.usage: dict | None = None
        # True sends the too-big error instead of the tokens, like the real size check.
        self.too_big = False
        # The last /chat message, like the real one; None ends the stream without it.
        self.chat_end: dict | None = {"kind": "done"}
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
            if self.path != "/chat":
                self.send_error(404)
                return
            asked = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            fake.chats.append(asked)
            self._chat(asked)

        def _chat(self, asked: dict):
            """The JSON lines the real POST /chat sends, written a few bytes at a time."""
            messages = [{"kind": "pieces", "chunks": fake.chunks}]
            if asked["llm"] and fake.chunks:
                if fake.estimate is not None:
                    messages.append(fake.estimate)
                if fake.too_big:
                    # Like the real RAG: the error instead of the answer, and nothing after it.
                    messages.append({"kind": "error", "error": TOO_BIG_ERROR})
                    self._send(messages)
                    return
                messages += [{"kind": "token", "text": token} for token in fake.tokens]
                if fake.usage is not None:
                    messages.append(fake.usage)
            if fake.chat_end is not None:
                messages.append(fake.chat_end)
            self._send(messages)

        def _send(self, messages: list[dict]):
            body = "".join(json.dumps(message) + "\n" for message in messages).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/x-ndjson")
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
