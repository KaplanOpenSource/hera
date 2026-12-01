from __future__ import annotations

import os

import httpx

# Fail fast when the RAG is not up; the search itself may take a while.
RAG_SEARCH_TIMEOUT = httpx.Timeout(60, connect=0.1)

NO_RAG_ERROR = "No RAG is set up (RAG_API_URL is empty)."
RAG_DOWN_ERROR = "The RAG is not running yet. It may still be building its index."


class RagSearch:
    """Asks the RAG's /search for the doc pieces that match a question, with no LLM (#543)."""

    def __init__(self, url: str | None = None) -> None:
        url = url or os.environ.get("RAG_API_URL") or ""
        self._url = url.rstrip("/")

    def search(self, question: str) -> dict:
        """The found pieces; on no RAG or a RAG that is down, no pieces and a clear error."""
        if not self._url:
            return {"query": question, "chunks": [], "error": NO_RAG_ERROR}
        try:
            response = httpx.post(
                f"{self._url}/search",
                json={"query": question, "no_llm": True},
                timeout=RAG_SEARCH_TIMEOUT,
            )
        except (httpx.ConnectError, httpx.ConnectTimeout):
            # Not up yet is a normal case, so the client shows it as a message.
            return {"query": question, "chunks": [], "error": RAG_DOWN_ERROR}
        response.raise_for_status()
        return {"query": question, "chunks": response.json().get("chunks", []), "error": None}
