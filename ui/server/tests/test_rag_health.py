"""The RAG status in /llm/status, against a fake RAG /health (#543)."""
import socket

import pytest
from fastapi.testclient import TestClient

import dependencies
from args_settings import parse_args_settings
from llm_download import LlmDownload
from rag_health import RagHealth
from routers import llm
from server import create_app
from fake_ollama import FakeOllama
from fake_rag import FakeRag


@pytest.fixture
def rag():
    fake = FakeRag()
    yield fake
    fake.stop()


@pytest.fixture
def ollama():
    fake = FakeOllama()
    yield fake
    fake.stop()


def _closed_port_url():
    sock = socket.socket()
    sock.bind(("127.0.0.1", 0))
    port = sock.getsockname()[1]
    sock.close()
    return f"http://127.0.0.1:{port}"


def test_no_url_means_no_rag(monkeypatch):
    monkeypatch.delenv("RAG_API_URL", raising=False)

    assert RagHealth().status() is None


def test_empty_url_means_no_rag(monkeypatch):
    monkeypatch.setenv("RAG_API_URL", "")

    assert RagHealth().status() is None


def test_no_answer_is_not_up():
    assert RagHealth(url=_closed_port_url()).status() == {"up": False, "model": None}


def test_up_answers_its_model(rag):
    rag.model = "phi3"

    assert RagHealth(url=rag.url + "/").status() == {"up": True, "model": "phi3"}


def test_env_sets_the_url(monkeypatch, rag):
    monkeypatch.setenv("RAG_API_URL", rag.url)

    assert RagHealth().status() == {"up": True, "model": "llama3"}


def test_route_answers_the_rag_part(monkeypatch, ollama, rag):
    ollama.models = ["llama3:latest"]
    download = LlmDownload(host=ollama.url, model="llama3")
    health = RagHealth(url=rag.url)
    monkeypatch.setattr(llm, "llm_download", download)
    monkeypatch.setattr(llm, "rag_health", health)
    monkeypatch.setattr(dependencies, "llm_download", download)
    monkeypatch.setattr(dependencies, "rag_health", health)
    client = TestClient(create_app(parse_args_settings([])))

    answer = client.get("/llm/status").json()

    assert answer["ollama"] is True
    assert answer["models"][0]["ready"] is True
    assert answer["rag"] == {"up": True, "model": "llama3"}


def test_route_answers_null_without_a_rag(monkeypatch):
    download = LlmDownload(host=_closed_port_url(), model="llama3")
    health = RagHealth(url="")
    monkeypatch.delenv("RAG_API_URL", raising=False)
    monkeypatch.setattr(llm, "llm_download", download)
    monkeypatch.setattr(llm, "rag_health", health)
    client = TestClient(create_app(parse_args_settings([])))

    assert client.get("/llm/status").json()["rag"] is None
