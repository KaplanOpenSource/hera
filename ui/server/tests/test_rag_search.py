"""POST /llm/search, against a fake RAG /search (#543)."""
import socket

import pytest
from fastapi.testclient import TestClient

from args_settings import parse_args_settings
from rag_search import NO_RAG_ERROR, RAG_DOWN_ERROR, RagSearch
from routers import llm
from server import create_app
from fake_rag import FakeRag

CHUNK = {
    "source": "docs/toolkits/risk.md",
    "section": "Agents",
    "chunk_type": "doc",
    "metadata": {},
    "score": 0.81,
    "excerpt": "An agent is ...",
}


@pytest.fixture
def rag():
    fake = FakeRag()
    yield fake
    fake.stop()


def _closed_port_url():
    sock = socket.socket()
    sock.bind(("127.0.0.1", 0))
    port = sock.getsockname()[1]
    sock.close()
    return f"http://127.0.0.1:{port}"


def test_no_url_answers_a_clear_error(monkeypatch):
    monkeypatch.delenv("RAG_API_URL", raising=False)

    assert RagSearch().search("q") == {"query": "q", "chunks": [], "error": NO_RAG_ERROR}


def test_rag_down_answers_a_clear_error():
    answer = RagSearch(url=_closed_port_url()).search("q")

    assert answer == {"query": "q", "chunks": [], "error": RAG_DOWN_ERROR}


def test_asks_without_the_llm_and_answers_the_pieces(rag):
    rag.chunks = [CHUNK]

    answer = RagSearch(url=rag.url + "/").search("what is an agent?")

    assert rag.searches == [{"query": "what is an agent?", "no_llm": True}]
    assert answer == {"query": "what is an agent?", "chunks": [CHUNK], "error": None}


def test_env_sets_the_url(monkeypatch, rag):
    monkeypatch.setenv("RAG_API_URL", rag.url)

    assert RagSearch().search("q")["error"] is None
    assert len(rag.searches) == 1


def test_route_answers_the_pieces(monkeypatch, rag):
    rag.chunks = [CHUNK]
    monkeypatch.setattr(llm, "rag_search", RagSearch(url=rag.url))
    client = TestClient(create_app(parse_args_settings([])))

    answer = client.post("/llm/search", json={"question": "agents"}).json()

    assert answer == {"query": "agents", "chunks": [CHUNK], "error": None}


def test_route_answers_the_error_without_a_rag(monkeypatch):
    monkeypatch.delenv("RAG_API_URL", raising=False)
    monkeypatch.setattr(llm, "rag_search", RagSearch(url=""))
    client = TestClient(create_app(parse_args_settings([])))

    answer = client.post("/llm/search", json={"question": "agents"}).json()

    assert answer["error"] == NO_RAG_ERROR
    assert answer["chunks"] == []
