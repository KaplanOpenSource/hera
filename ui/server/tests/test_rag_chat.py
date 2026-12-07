"""POST /llm/chat, against a fake RAG POST /chat (#543)."""
import json
import socket

import pytest
from fastapi.testclient import TestClient

from args_settings import parse_args_settings
from rag_chat import ANSWER_ROOM_TOKENS, NO_RAG_ERROR, RAG_CUT_ERROR, RAG_DOWN_ERROR, RagChat
from routers import llm
from server import create_app
from fake_rag import TOO_BIG_ERROR, FakeRag

CHUNK = {
    "source": "docs/toolkits/risk.md",
    "section": "Agents",
    "chunk_type": "doc",
    "metadata": {},
    "score": 0.81,
    "excerpt": "An agent is ...",
}

PIECES = {"kind": "pieces", "chunks": [CHUNK]}
DONE = {"kind": "done"}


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


def _messages(lines) -> list[dict]:
    """The stream's bytes, split back into its JSON messages."""
    text = b"".join(lines).decode()
    return [json.loads(line) for line in text.splitlines() if line]


def test_no_url_streams_a_clear_error(monkeypatch):
    monkeypatch.delenv("RAG_API_URL", raising=False)

    assert _messages(RagChat().stream("q", True)) == [{"kind": "error", "error": NO_RAG_ERROR}]


def test_rag_down_streams_a_clear_error():
    messages = _messages(RagChat(url=_closed_port_url()).stream("q", True))

    assert messages == [{"kind": "error", "error": RAG_DOWN_ERROR}]


def test_rag_error_status_streams_an_error(rag):
    messages = _messages(RagChat(url=rag.url + "/missing").stream("q", True))

    assert messages == [{"kind": "error", "error": "The RAG answered 404."}]


def test_sends_the_pieces_then_the_words_then_done(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["An ", "agent\nis", " a\n\ngas."]

    messages = _messages(RagChat(url=rag.url + "/").stream("what is an agent?", True))

    assert rag.chats == [{"query": "what is an agent?", "llm": True, "answer_room_tokens": ANSWER_ROOM_TOKENS}]
    assert messages == [
        PIECES,
        {"kind": "token", "text": "An "},
        {"kind": "token", "text": "agent\nis"},
        {"kind": "token", "text": " a\n\ngas."},
        DONE,
    ]


def test_the_usage_line_is_passed_on(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["Hi"]
    rag.usage = {"kind": "usage", "prompt_tokens": 120, "answer_tokens": 1}

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [PIECES, {"kind": "token", "text": "Hi"}, rag.usage, DONE]


def test_the_prompt_estimate_line_is_passed_on_before_the_words(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["Hi"]
    rag.estimate = {"kind": "prompt_estimate", "prompt_tokens": 130}
    rag.usage = {"kind": "usage", "prompt_tokens": 120, "answer_tokens": 1}

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [PIECES, rag.estimate, {"kind": "token", "text": "Hi"}, rag.usage, DONE]


def test_a_missing_prompt_count_passes_on_as_null(rag):
    rag.chunks = [CHUNK]
    rag.usage = {"kind": "usage", "prompt_tokens": None, "answer_tokens": 0}

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [PIECES, rag.usage, DONE]


def test_a_done_word_from_the_llm_is_only_text(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["[DONE]", "data: x\n\n", "[ERROR: no]"]

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [
        PIECES,
        {"kind": "token", "text": "[DONE]"},
        {"kind": "token", "text": "data: x\n\n"},
        {"kind": "token", "text": "[ERROR: no]"},
        DONE,
    ]


def test_without_the_llm_sends_only_the_pieces(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["unused"]

    assert _messages(RagChat(url=rag.url).stream("q", False)) == [PIECES, DONE]
    assert rag.chats == [{"query": "q", "llm": False, "answer_room_tokens": ANSWER_ROOM_TOKENS}]


def test_no_pieces_found_sends_no_words(rag):
    rag.tokens = ["unused"]

    assert _messages(RagChat(url=rag.url).stream("q", True)) == [{"kind": "pieces", "chunks": []}, DONE]


def test_the_rag_error_is_passed_on(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["An "]
    rag.chat_end = {"kind": "error", "error": "Ollama timed out"}

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [PIECES, {"kind": "token", "text": "An "}, {"kind": "error", "error": "Ollama timed out"}]


def test_a_cut_stream_ends_with_an_error(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["An "]
    rag.chat_end = None

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [PIECES, {"kind": "token", "text": "An "}, {"kind": "error", "error": RAG_CUT_ERROR}]


def test_env_sets_the_url(monkeypatch, rag):
    monkeypatch.setenv("RAG_API_URL", rag.url)

    assert _messages(RagChat().stream("q", True))[-1] == DONE
    assert len(rag.chats) == 1


def test_the_room_for_the_answer_is_sent(rag):
    rag.chunks = [CHUNK]

    _messages(RagChat(url=rag.url).stream("q", True))

    assert rag.chats[0]["answer_room_tokens"] == ANSWER_ROOM_TOKENS == 1000
    assert "num_ctx" not in rag.chats[0] and "max_prompt_tokens" not in rag.chats[0]


def test_the_too_big_error_is_passed_on(rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["unused"]
    rag.estimate = {"kind": "prompt_estimate", "prompt_tokens": 7193, "project_tokens": 5000}
    rag.too_big = True

    messages = _messages(RagChat(url=rag.url).stream("q", True))

    assert messages == [PIECES, rag.estimate, {"kind": "error", "error": TOO_BIG_ERROR}]


def test_route_streams_the_pieces_and_words(monkeypatch, rag):
    rag.chunks = [CHUNK]
    rag.tokens = ["Hi"]
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    client = TestClient(create_app(parse_args_settings([])))

    response = client.post("/llm/chat", json={"question": "agents", "llm": True})

    assert response.headers["content-type"].startswith("application/x-ndjson")
    assert _messages([response.content]) == [PIECES, {"kind": "token", "text": "Hi"}, DONE]


def test_route_sends_the_room_for_the_answer(monkeypatch, rag):
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    client = TestClient(create_app(parse_args_settings([])))

    client.post("/llm/chat", json={"question": "agents", "llm": True})

    assert rag.chats == [{"query": "agents", "llm": True, "answer_room_tokens": 1000}]


def test_route_streams_the_error_without_a_rag(monkeypatch):
    monkeypatch.delenv("RAG_API_URL", raising=False)
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=""))
    client = TestClient(create_app(parse_args_settings([])))

    response = client.post("/llm/chat", json={"question": "agents", "llm": True})

    assert _messages([response.content]) == [{"kind": "error", "error": NO_RAG_ERROR}]


def test_route_needs_the_llm_flag():
    client = TestClient(create_app(parse_args_settings([])))

    assert client.post("/llm/chat", json={"question": "agents"}).status_code == 422


HISTORY = [{"question": "what is an agent?", "answer": "A gas."}]


def test_the_earlier_pairs_are_passed_to_the_rag(rag):
    b"".join(RagChat(url=rag.url).stream("and after that?", True, None, HISTORY))

    assert rag.chats == [{"query": "and after that?", "llm": True, "answer_room_tokens": ANSWER_ROOM_TOKENS,
                          "history": HISTORY}]


def test_route_passes_the_earlier_pairs_on(monkeypatch, rag):
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    client = TestClient(create_app(parse_args_settings([])))

    client.post("/llm/chat", json={"question": "and after that?", "llm": True, "history": HISTORY})

    assert rag.chats[0]["history"] == HISTORY


def test_route_with_no_earlier_pairs_sends_none(monkeypatch, rag):
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    client = TestClient(create_app(parse_args_settings([])))

    client.post("/llm/chat", json={"question": "q", "llm": True, "history": []})

    assert "history" not in rag.chats[0]


def test_route_refuses_a_bad_pair():
    client = TestClient(create_app(parse_args_settings([])))

    response = client.post("/llm/chat", json={"question": "q", "llm": True, "history": [{"question": "q"}]})

    assert response.status_code == 422
