from __future__ import annotations

import os

import httpx

# Fail fast when the RAG is not up; /health itself answers at once.
RAG_TIMEOUT = httpx.Timeout(5, connect=0.1)


class RagHealth:
    """Asks the RAG's /health whether it is up and which model it uses (#543)."""

    def __init__(self, url: str | None = None) -> None:
        url = url or os.environ.get("RAG_API_URL") or ""
        self._url = url.rstrip("/")

    def status(self) -> dict | None:
        """None without a RAG URL; else whether the RAG answers, and its model."""
        if not self._url:
            return None
        try:
            response = httpx.get(f"{self._url}/health", timeout=RAG_TIMEOUT)
        except (httpx.ConnectError, httpx.ConnectTimeout):
            # Not up yet is a normal case: on first start it builds its index first.
            return {"up": False, "model": None}
        response.raise_for_status()
        return {"up": True, "model": response.json().get("model")}
