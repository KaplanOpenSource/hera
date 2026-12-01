from __future__ import annotations

import json
import os
from contextlib import closing
from enum import Enum
from typing import Iterator

import httpx

from sse_data_splitter import SseDataSplitter

# Fail fast when the RAG is not up; the search itself may take a while.
RAG_SEARCH_TIMEOUT = httpx.Timeout(60, connect=0.1)
# No read limit on the answer, since the LLM on CPU may take minutes.
RAG_STREAM_TIMEOUT = httpx.Timeout(None, connect=0.1)

NO_RAG_ERROR = "No RAG is set up (RAG_API_URL is empty)."
RAG_DOWN_ERROR = "The RAG is not running yet. It may still be building its index."
RAG_CUT_ERROR = "The RAG stopped before the end of the answer."

# Each message is one JSON object on its own line.
NDJSON = "application/x-ndjson"

# What the RAG's GET /stream sends at the end, or in front of an error.
RAG_DONE = "[DONE]"
RAG_ERROR_START = "[ERROR: "


class RagMessageKind(str, Enum):
    """The kind of one message on the chat stream."""
    PIECES = "pieces"
    TOKEN = "token"
    DONE = "done"
    ERROR = "error"


def chat_line(kind: RagMessageKind, **fields) -> bytes:
    """One message of the chat stream: a JSON object on its own line."""
    return (json.dumps({"kind": kind.value, **fields}) + "\n").encode()


def error_line(error: str) -> bytes:
    """One error message of the chat stream."""
    return chat_line(RagMessageKind.ERROR, error=error)


class RagChat:
    """The found pieces from the RAG's POST /search, then the LLM words from its GET /stream (#543)."""

    def __init__(self, url: str | None = None) -> None:
        url = url or os.environ.get("RAG_API_URL") or ""
        self._url = url.rstrip("/")

    def stream(self, question: str, llm: bool) -> Iterator[bytes]:
        """JSON lines: pieces, words (when llm and pieces were found), done; or one clear error."""
        if not self._url:
            yield error_line(NO_RAG_ERROR)
            return
        try:
            response = httpx.post(
                f"{self._url}/search",
                json={"query": question, "no_llm": True},
                timeout=RAG_SEARCH_TIMEOUT,
            )
        except (httpx.ConnectError, httpx.ConnectTimeout):
            # Not up yet is a normal case, so the client shows it as a message.
            yield error_line(RAG_DOWN_ERROR)
            return
        if response.is_error:
            yield error_line(f"The RAG answered {response.status_code}.")
            return
        chunks = response.json().get("chunks", [])
        yield chat_line(RagMessageKind.PIECES, chunks=chunks)
        if not llm or not chunks:
            yield chat_line(RagMessageKind.DONE)
            return
        yield from self._words(question)

    def _words(self, question: str) -> Iterator[bytes]:
        """The RAG's GET /stream (it searches again), as word messages, then done or an error."""
        with httpx.Client(timeout=RAG_STREAM_TIMEOUT) as client:
            request = client.build_request("GET", f"{self._url}/stream", params={"q": question})
            try:
                response = client.send(request, stream=True)
            except (httpx.ConnectError, httpx.ConnectTimeout):
                # The RAG went away after the search; tell the client in words.
                yield error_line(RAG_DOWN_ERROR)
                return
            with closing(response):
                if response.is_error:
                    yield error_line(f"The RAG answered {response.status_code}.")
                    return
                splitter = SseDataSplitter()
                for text in response.iter_text():
                    for value in splitter.push(text):
                        yield self._message(value)
                        if self._is_last(value):
                            return
                for value in splitter.end():
                    yield self._message(value)
                    if self._is_last(value):
                        return
        yield error_line(RAG_CUT_ERROR)

    def _is_last(self, value: str) -> bool:
        return value == RAG_DONE or value.startswith(RAG_ERROR_START)

    def _message(self, value: str) -> bytes:
        """One value of the RAG's GET /stream, as a chat message."""
        if value == RAG_DONE:
            return chat_line(RagMessageKind.DONE)
        if value.startswith(RAG_ERROR_START):
            return error_line(value.removeprefix(RAG_ERROR_START).removesuffix("]"))
        return chat_line(RagMessageKind.TOKEN, text=value)
