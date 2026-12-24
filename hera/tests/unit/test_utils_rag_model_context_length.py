"""The RAG's model token limit from Ollama's /api/show, against a fake Ollama (#543)."""
import json

import httpx
import pytest

from hera.tests.unit import _rag_stubs

_rag_stubs.install()

from hera.utils.rag import model_context_length as module  # noqa: E402
from hera.utils.rag.model_context_length import DEFAULT_CONTEXT_LENGTH, ModelContextLength  # noqa: E402


class FakeOllama:
    """Answers /api/show with show (None gives 404) and keeps what was asked."""

    def __init__(self):
        self.show = {}
        self.shown = []

    def handle(self, request):
        assert request.url.path == "/api/show"
        self.shown.append(json.loads(request.content))
        if self.show is None:
            return httpx.Response(404, json={"error": "model not found"})
        return httpx.Response(200, json=self.show)


@pytest.fixture
def ollama(monkeypatch):
    fake = FakeOllama()
    transport = httpx.MockTransport(fake.handle)
    real_client = httpx.Client
    monkeypatch.setattr(module.httpx, "Client", lambda **kw: real_client(transport=transport, **kw))
    monkeypatch.setattr(module.settings, "ollama_model", "llama3")
    return fake


def test_the_limit_is_the_context_length_key(ollama):
    ollama.show = {"model_info": {"general.architecture": "llama", "llama.context_length": 8192}}

    assert ModelContextLength().get() == 8192
    assert ollama.shown == [{"model": "llama3"}]


def test_a_missing_key_gives_2048(ollama):
    ollama.show = {"model_info": {"general.architecture": "llama"}}

    assert ModelContextLength().get() == DEFAULT_CONTEXT_LENGTH == 2048


def test_no_model_info_gives_2048(ollama):
    assert ModelContextLength().get() == 2048


def test_the_limit_is_asked_only_once(ollama):
    ollama.show = {"model_info": {"llama.context_length": 8192}}
    limit = ModelContextLength()

    limit.get()
    limit.get()

    assert len(ollama.shown) == 1


def test_the_limit_is_kept_per_model(ollama, monkeypatch):
    ollama.show = {"model_info": {"llama.context_length": 8192}}
    limit = ModelContextLength()
    limit.get()

    monkeypatch.setattr(module.settings, "ollama_model", "llama3.1:8b")
    ollama.show = {"model_info": {"llama.context_length": 131072}}

    assert limit.get() == 131072
    assert ollama.shown == [{"model": "llama3"}, {"model": "llama3.1:8b"}]


def test_an_ollama_error_propagates_and_the_next_call_asks_again(ollama):
    ollama.show = None
    limit = ModelContextLength()

    with pytest.raises(httpx.HTTPStatusError):
        limit.get()

    ollama.show = {"model_info": {"llama.context_length": 8192}}

    assert limit.get() == 8192
    assert len(ollama.shown) == 2
