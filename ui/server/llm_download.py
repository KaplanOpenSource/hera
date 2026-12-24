from __future__ import annotations

import json
import logging
import os
import threading

import httpx

# Reuse uvicorn's logger so these lines match the rest of the server output.
logger = logging.getLogger("uvicorn.error")

DEFAULT_OLLAMA_HOST = "http://localhost:11434"
DEFAULT_MODEL = "llama3"

# Fail fast when Ollama is not there; leave reads open, a pull streams for minutes.
FAST_CONNECT = httpx.Timeout(None, connect=0.1)


class LlmDownload:
    """Checks Ollama for the LLM and downloads it when it is missing (#543)."""

    def __init__(self, host: str | None = None, model: str | None = None) -> None:
        host = host or os.environ.get("OLLAMA_HOST") or DEFAULT_OLLAMA_HOST
        # Ollama also accepts a bare host:port here.
        if "://" not in host:
            host = "http://" + host
        self._host = host.rstrip("/")
        self._model = model or os.environ.get("RAG_OLLAMA_MODEL") or DEFAULT_MODEL
        self._lock = threading.Lock()
        self._refresh_lock = threading.Lock()
        self._thread: threading.Thread | None = None
        self._ollama = False
        self._ready = False
        self._total = 0
        self._completed = 0
        self._error: str | None = None

    def start(self) -> None:
        threading.Thread(target=self.refresh, name="llm-check", daemon=True).start()

    def refresh(self) -> None:
        """Checks Ollama again, and starts the download if the model is missing."""
        with self._refresh_lock:
            # After a failed download, keep the error on show; a server restart tries again.
            if self._ready or self.downloading or self._error is not None:
                return
            names = self._model_names()
            with self._lock:
                self._ollama = names is not None
                self._ready = names is not None and self._wanted_name() in names
                if not self._ollama or self._ready:
                    return
                self._total = 0
                self._completed = 0
                self._error = None
                self._thread = threading.Thread(target=self._pull, name="llm-pull", daemon=True)
                self._thread.start()

    @property
    def downloading(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def status(self) -> dict:
        # A list of models, so more can be shown later; today it holds the one model we track.
        with self._lock:
            return {
                "ollama": self._ollama,
                "models": [{
                    "name": self._model,
                    "ready": self._ready,
                    "downloading": self.downloading,
                    "total": self._total,
                    "completed": self._completed,
                    "error": self._error,
                }],
            }

    def _wanted_name(self) -> str:
        # Ollama lists "llama3" as "llama3:latest".
        if ":" in self._model:
            return self._model
        return self._model + ":latest"

    def _model_names(self) -> list[str] | None:
        """The models Ollama has, or None when Ollama does not answer."""
        try:
            response = httpx.get(f"{self._host}/api/tags", timeout=FAST_CONNECT)
        except (httpx.ConnectError, httpx.ConnectTimeout):
            # No Ollama is a normal case: the UI then shows nothing.
            return None
        response.raise_for_status()
        return [m["name"] for m in response.json().get("models", [])]

    def _pull(self) -> None:
        logger.info("LLM download starting: %s", self._model)
        error = "the download stopped before it finished"
        try:
            with httpx.stream("POST", f"{self._host}/api/pull", json={"model": self._model},
                              timeout=FAST_CONNECT) as response:
                for line in response.iter_lines():
                    if not line:
                        continue
                    message = json.loads(line)
                    if "error" in message:
                        error = message["error"]
                        break
                    if message.get("status") == "success":
                        error = None
                        break
                    if message.get("total"):
                        with self._lock:
                            self._total = message["total"]
                            self._completed = message.get("completed", 0)
        except httpx.HTTPError as exc:
            # The UI shows this message, so keep it instead of losing it with the thread.
            error = f"{type(exc).__name__}: {exc}"
        with self._lock:
            self._error = error
            self._ready = error is None
        if error is None:
            logger.info("LLM download complete: %s", self._model)
        else:
            logger.warning("LLM download failed: %s", error)
