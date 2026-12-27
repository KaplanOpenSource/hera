from __future__ import annotations

import json
import os
from contextlib import closing
from enum import Enum
from typing import Iterator

import httpx

# Fail fast when the RAG is not up, but no read limit, since the LLM on CPU may take minutes.
RAG_CHAT_TIMEOUT = httpx.Timeout(None, connect=0.1)

# Tokens the RAG keeps free for the answer; the prompt may use the rest of the model's limit.
ANSWER_ROOM_TOKENS = 1000

NO_RAG_ERROR = "No RAG is set up (RAG_API_URL is empty)."
RAG_DOWN_ERROR = "The RAG is not running yet. It may still be building its index."
RAG_CUT_ERROR = "The RAG stopped before the end of the answer."

# Each message is one JSON object on its own line.
NDJSON = "application/x-ndjson"


class RagMessageKind(str, Enum):
    """The kind of one message on the chat stream."""
    PIECES = "pieces"
    PROMPT_ESTIMATE = "prompt_estimate"
    TOKEN = "token"
    USAGE = "usage"
    DONE = "done"
    ERROR = "error"


def chat_line(kind: RagMessageKind, **fields) -> bytes:
    """One message of the chat stream: a JSON object on its own line."""
    return (json.dumps({"kind": kind.value, **fields}) + "\n").encode()


def error_line(error: str) -> bytes:
    """One error message of the chat stream."""
    return chat_line(RagMessageKind.ERROR, error=error)


class RagChat:
    """Passes on the RAG's POST /chat stream: the found pieces, then the LLM words and token counts (#543)."""

    def __init__(self, url: str | None = None) -> None:
        url = url or os.environ.get("RAG_API_URL") or ""
        self._url = url.rstrip("/")

    def stream(self, question: str, llm: bool, project: str | None = None,
               history: list[dict] | None = None) -> Iterator[bytes]:
        """JSON lines: pieces, prompt estimate, words and usage (when llm and pieces were found), done; or one clear error."""
        if not self._url:
            yield error_line(NO_RAG_ERROR)
            return
        with httpx.Client(timeout=RAG_CHAT_TIMEOUT) as client:
            body: dict = {"query": question, "llm": llm, "answer_room_tokens": ANSWER_ROOM_TOKENS}
            if project is not None:
                body["project"] = project
            if history:
                body["history"] = history
            request = client.build_request("POST", f"{self._url}/chat", json=body)
            try:
                response = client.send(request, stream=True)
            except (httpx.ConnectError, httpx.ConnectTimeout):
                # Not up yet is a normal case, so the client shows it as a message.
                yield error_line(RAG_DOWN_ERROR)
                return
            with closing(response):
                if response.is_error:
                    yield error_line(f"The RAG answered {response.status_code}.")
                    return
                for line in response.iter_lines():
                    if not line:
                        continue
                    yield (line + "\n").encode()
                    if json.loads(line)["kind"] in (RagMessageKind.DONE, RagMessageKind.ERROR):
                        return
        yield error_line(RAG_CUT_ERROR)
