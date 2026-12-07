"""The RAG's POST /chat: one search, then JSON lines (#543). No Qdrant, Cassandra or Ollama needed."""
import importlib.util
import json
import math
import sys
from unittest.mock import MagicMock

import pytest
from fastapi.testclient import TestClient

# The rag stores and the embed model are not needed here, so stub them when missing.
_RAG_STORES = {
    "sentence_transformers": (),
    "qdrant_client": ("models",),
    "cassandra": ("cluster", "policies"),
}
for _package, _parts in _RAG_STORES.items():
    if _package not in sys.modules and importlib.util.find_spec(_package) is None:
        for _name in (_package, *(f"{_package}.{part}" for part in _parts)):
            sys.modules[_name] = MagicMock()

from hera.utils.rag import serve  # noqa: E402

CHUNK = {
    "text": "An agent is " + "x" * 400,
    "source": "docs/toolkits/risk.md",
    "section": "Agents",
    "chunk_type": "markdown",
    "metadata": {},
    "score": 0.81,
}
PIECE = {k: v for k, v in CHUNK.items() if k != "text"} | {"excerpt": CHUNK["text"][:300]}
DONE = {"kind": "done"}
USAGE = {"kind": "usage", "prompt_tokens": 120, "answer_tokens": 3}


class FakeSearch:
    """Stands in for retrieve and _ollama_stream_with_usage, and keeps what they were asked."""

    def __init__(self, chunks, tokens=(), fail_after=None, usage=USAGE):
        self.chunks = chunks
        self.tokens = tokens
        self.fail_after = fail_after
        self.usage = usage
        self.searches = []
        self.prompts = []

    def retrieve(self, query, top_k=None, chunk_type=None):
        self.searches.append((query, top_k, chunk_type))
        return self.chunks

    def generate(self, prompt):
        self.prompts.append(prompt)
        for i, token in enumerate(self.tokens):
            if i == self.fail_after:
                raise RuntimeError("Ollama timed out")
            yield {"kind": "token", "text": token}
        yield self.usage


@pytest.fixture(autouse=True)
def _block_network():
    """Lets TestClient's event loop make its local socket pair; search and LLM are faked, so no network."""


@pytest.fixture
def chat(monkeypatch):
    """Posts to /chat with the given fake search, and answers the JSON messages."""
    def _chat(fake, **body):
        monkeypatch.setattr(serve, "retrieve", fake.retrieve)
        monkeypatch.setattr(serve, "_ollama_stream_with_usage", fake.generate)
        response = TestClient(serve.app).post("/chat", json={"query": "what is an agent?", **body})
        assert response.headers["content-type"].startswith("application/x-ndjson")
        return [json.loads(line) for line in response.text.splitlines()]
    return _chat


def test_sends_the_pieces_then_the_tokens_then_the_usage_then_done(chat):
    fake = FakeSearch([CHUNK], tokens=["An ", "[DONE]", "a\ngas."])

    messages = chat(fake, llm=True)

    assert messages == [
        {"kind": "pieces", "chunks": [PIECE]},
        {"kind": "prompt_estimate", "prompt_tokens": math.ceil(len(fake.prompts[0]) / 4)},
        {"kind": "token", "text": "An "},
        {"kind": "token", "text": "[DONE]"},
        {"kind": "token", "text": "a\ngas."},
        USAGE,
        DONE,
    ]
    assert len(fake.searches) == 1
    assert "An agent is" in fake.prompts[0]


def test_without_the_llm_sends_only_the_pieces(chat):
    fake = FakeSearch([CHUNK], tokens=["unused"])

    assert chat(fake, llm=False) == [{"kind": "pieces", "chunks": [PIECE]}, DONE]
    assert fake.prompts == []


def test_a_missing_prompt_count_is_sent_as_null(chat):
    fake = FakeSearch([CHUNK], tokens=["Hi"], usage={"kind": "usage", "prompt_tokens": None, "answer_tokens": 1})

    messages = chat(fake, llm=True)

    assert messages[-2:] == [{"kind": "usage", "prompt_tokens": None, "answer_tokens": 1}, DONE]


def test_the_prompt_estimate_is_the_prompt_length_over_4_rounded_up(chat, monkeypatch):
    monkeypatch.setattr(serve, "_build_prompt", lambda query, chunks: "x" * 9)
    fake = FakeSearch([CHUNK], tokens=["Hi"])

    messages = chat(fake, llm=True)

    assert messages[1] == {"kind": "prompt_estimate", "prompt_tokens": 3}


def test_no_pieces_found_sends_no_tokens(chat):
    fake = FakeSearch([], tokens=["unused"])

    assert chat(fake, llm=True) == [{"kind": "pieces", "chunks": []}, DONE]
    assert fake.prompts == []


def test_passes_top_k_and_chunk_type_to_the_search(chat):
    fake = FakeSearch([])

    chat(fake, llm=True, top_k=3, chunk_type="markdown")

    assert fake.searches == [("what is an agent?", 3, "markdown")]


def test_an_llm_failure_ends_with_an_error(chat):
    fake = FakeSearch([CHUNK], tokens=["An ", "agent"], fail_after=1)

    messages = chat(fake, llm=True)

    assert messages == [
        {"kind": "pieces", "chunks": [PIECE]},
        {"kind": "prompt_estimate", "prompt_tokens": math.ceil(len(fake.prompts[0]) / 4)},
        {"kind": "token", "text": "An "},
        {"kind": "error", "error": "Ollama timed out"},
    ]


def test_a_search_failure_is_an_error_message(chat, monkeypatch):
    fake = FakeSearch([])
    monkeypatch.setattr(fake, "retrieve", MagicMock(side_effect=RuntimeError("Qdrant is down")))

    assert chat(fake, llm=True) == [{"kind": "error", "error": "Qdrant is down"}]


def test_needs_the_llm_flag():
    assert TestClient(serve.app).post("/chat", json={"query": "q"}).status_code == 422


def _ollama_lines(monkeypatch, lines):
    """Makes the search's httpx client answer these Ollama stream lines."""
    import httpx
    from hera.utils.rag import search
    body = "".join(json.dumps(line) + "\n" for line in lines)
    transport = httpx.MockTransport(lambda request: httpx.Response(200, text=body))
    real_client = httpx.Client
    monkeypatch.setattr(search.httpx, "Client", lambda **kw: real_client(transport=transport, **kw))
    return search


def test_the_ollama_stream_gives_the_tokens_then_the_last_counts(monkeypatch):
    search = _ollama_lines(monkeypatch, [
        {"response": "An ", "done": False},
        {"response": "agent", "done": False},
        {"response": "", "done": True, "prompt_eval_count": 120, "eval_count": 2},
    ])

    assert list(search._ollama_stream_with_usage("p")) == [
        {"kind": "token", "text": "An "},
        {"kind": "token", "text": "agent"},
        {"kind": "token", "text": ""},
        {"kind": "usage", "prompt_tokens": 120, "answer_tokens": 2},
    ]


def test_the_ollama_stream_gives_null_for_a_cached_prompt(monkeypatch):
    search = _ollama_lines(monkeypatch, [{"response": "Hi", "done": True, "eval_count": 1}])

    assert list(search._ollama_stream_with_usage("p"))[-1] == {"kind": "usage", "prompt_tokens": None, "answer_tokens": 1}
