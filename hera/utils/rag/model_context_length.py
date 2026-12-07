"""
hera/utils/rag/model_context_length.py

The LLM's token limit, from Ollama's POST /api/show.
"""
from __future__ import annotations
import threading

import httpx

from .config import settings

# Used when Ollama's /api/show gives no context length for the model.
DEFAULT_CONTEXT_LENGTH = 2048


class ModelContextLength:
    """The model's token limit, asked on first use and kept per model (#543)."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._limits: dict[str, int] = {}

    def get(self) -> int:
        """The limit; an Ollama error propagates and nothing is kept, so the next call asks again."""
        model = settings.ollama_model
        with self._lock:
            if model not in self._limits:
                self._limits[model] = self._ask(model)
            return self._limits[model]

    def _ask(self, model: str) -> int:
        with httpx.Client(timeout=settings.ollama_timeout) as client:
            resp = client.post(f"{settings.ollama_base_url}/api/show", json={"model": model})
            resp.raise_for_status()
        info = resp.json().get("model_info") or {}
        for key, value in info.items():
            if key.endswith(".context_length"):
                return value
        return DEFAULT_CONTEXT_LENGTH
