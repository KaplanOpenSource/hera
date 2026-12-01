"""The LLM status and download, against a fake Ollama (#543)."""
import socket
import time

import pytest
from fastapi.testclient import TestClient

import dependencies
from args_settings import parse_args_settings
from llm_download import LlmDownload
from routers import llm
from server import create_app
from fake_ollama import FakeOllama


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


def _model(download):
    return download.status()["models"][0]


def _wait_until(check):
    deadline = time.time() + 5
    while not check():
        assert time.time() < deadline, "timed out"
        time.sleep(0.02)


def test_no_ollama_answers_nothing_to_show():
    download = LlmDownload(host=_closed_port_url(), model="llama3")

    download.refresh()

    assert download.status() == {
        "ollama": False,
        "models": [{
            "name": "llama3", "ready": False, "downloading": False,
            "total": 0, "completed": 0, "error": None,
        }],
    }


def test_model_there_is_ready_without_a_pull(ollama):
    ollama.models = ["llama3:latest"]
    download = LlmDownload(host=ollama.url, model="llama3")

    download.refresh()

    model = _model(download)
    assert download.status()["ollama"] and model["ready"] and not model["downloading"]
    assert ollama.pulled == []


def test_a_tagged_model_must_match_its_tag(ollama):
    ollama.models = ["llama3:latest"]
    ollama.pull_lines = [{"status": "success"}]
    download = LlmDownload(host=ollama.url, model="llama3:70b")

    download.refresh()

    _wait_until(lambda: _model(download)["ready"])
    assert ollama.pulled == [{"model": "llama3:70b"}]


def test_missing_model_downloads_and_shows_progress(ollama):
    ollama.pull_lines = [
        {"status": "pulling manifest"},
        {"status": "pulling abc", "digest": "abc", "total": 1000, "completed": 250},
    ]
    ollama.hold.set()
    download = LlmDownload(host=ollama.url, model="llama3")

    download.refresh()
    _wait_until(lambda: _model(download)["completed"] == 250)

    model = _model(download)
    assert download.status()["ollama"] and model["downloading"] and not model["ready"]
    assert model["total"] == 1000
    assert ollama.pulled == [{"model": "llama3"}]


def test_only_one_download_at_a_time(ollama):
    ollama.hold.set()
    download = LlmDownload(host=ollama.url, model="llama3")

    download.refresh()
    _wait_until(lambda: len(ollama.pulled) == 1)
    download.refresh()

    assert len(ollama.pulled) == 1


def test_finished_download_is_ready(ollama):
    ollama.pull_lines = [{"status": "pulling abc", "total": 10, "completed": 10}, {"status": "success"}]
    download = LlmDownload(host=ollama.url, model="llama3")

    download.refresh()
    _wait_until(lambda: not download.downloading)

    model = _model(download)
    assert model["ready"] and model["error"] is None


def test_pull_error_is_kept_and_not_retried(ollama):
    ollama.pull_lines = [{"error": "pull model manifest: file does not exist"}]
    download = LlmDownload(host=ollama.url, model="nosuchmodel")

    download.refresh()
    _wait_until(lambda: not download.downloading)
    download.refresh()

    model = _model(download)
    assert model["error"] == "pull model manifest: file does not exist"
    assert not model["ready"] and not model["downloading"]
    assert len(ollama.pulled) == 1


def test_pull_that_stops_early_is_an_error(ollama):
    ollama.pull_lines = [{"status": "pulling abc", "total": 10, "completed": 3}]
    download = LlmDownload(host=ollama.url, model="llama3")

    download.refresh()
    _wait_until(lambda: not download.downloading)

    assert _model(download)["error"] == "the download stopped before it finished"


def test_host_without_scheme_is_accepted(ollama):
    ollama.models = ["llama3:latest"]
    download = LlmDownload(host=ollama.url.removeprefix("http://"), model="llama3")

    download.refresh()

    assert _model(download)["ready"]


def test_env_sets_host_and_model(monkeypatch, ollama):
    monkeypatch.setenv("OLLAMA_HOST", ollama.url)
    monkeypatch.setenv("RAG_OLLAMA_MODEL", "mistral")
    ollama.models = ["mistral:latest"]
    download = LlmDownload()

    download.refresh()

    assert _model(download)["name"] == "mistral"
    assert _model(download)["ready"]


def test_route_answers_the_status(monkeypatch, ollama):
    ollama.models = ["llama3:latest"]
    download = LlmDownload(host=ollama.url, model="llama3")
    monkeypatch.setattr(llm, "llm_download", download)
    monkeypatch.setattr(dependencies, "llm_download", download)
    client = TestClient(create_app(parse_args_settings([])))

    answer = client.get("/llm/status").json()

    assert answer["ollama"] is True
    assert answer["models"] == [{
        "name": "llama3", "ready": True, "downloading": False, "total": 0, "completed": 0, "error": None,
    }]
