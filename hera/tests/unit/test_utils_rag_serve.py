"""The RAG's POST /chat: one search, then JSON lines (#543). No Qdrant, Cassandra or Ollama needed."""
import json
import math
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from fastapi.testclient import TestClient

from hera.tests.unit import _rag_stubs

_rag_stubs.install()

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
# The guess for CHUNK as it sits in the prompt: its title line, then its text.
PIECES_TOKENS = math.ceil(len(f"[{CHUNK['source']} § {CHUNK['section']}]\n{CHUNK['text']}") / 4)


class FakeSearch:
    """Stands in for retrieve, the model limit and _ollama_stream_with_usage, and keeps what they were asked."""

    def __init__(self, chunks, tokens=(), fail_after=None, usage=USAGE, limit=8192):
        self.chunks = chunks
        self.limit = limit
        self.limit_asks = 0
        self.tokens = tokens
        self.fail_after = fail_after
        self.usage = usage
        self.searches = []
        self.prompts = []
        self.num_ctxs = []

    def retrieve(self, query, top_k=None, chunk_type=None):
        self.searches.append((query, top_k, chunk_type))
        return self.chunks

    def context_length(self):
        self.limit_asks += 1
        return self.limit

    def generate(self, prompt, num_ctx=None):
        self.prompts.append(prompt)
        self.num_ctxs.append(num_ctx)
        for i, token in enumerate(self.tokens):
            if i == self.fail_after:
                raise RuntimeError("Ollama timed out")
            yield {"kind": "token", "text": token}
        yield self.usage


def _estimate(prompt, project_tokens=None):
    """The prompt_estimate message the RAG sends for this prompt, with CHUNK as the only piece."""
    return {"kind": "prompt_estimate", "prompt_tokens": math.ceil(len(prompt) / 4), "pieces_tokens": PIECES_TOKENS,
            "project_tokens": project_tokens, "history_tokens": None, "history_pairs": 0}


def _too_big(prompt_tokens, limit):
    """The error text the RAG sends for a too big prompt."""
    return (f"The prompt is too big for this model (about {prompt_tokens} tokens, the limit is {limit}). "
            "Turn off the project details or use a bigger model.")


@pytest.fixture(autouse=True)
def _block_network():
    """Lets TestClient's event loop make its local socket pair; search and LLM are faked, so no network."""


@pytest.fixture
def chat(monkeypatch):
    """Posts to /chat with the given fake search, and answers the JSON messages."""
    def _chat(fake, **body):
        monkeypatch.setattr(serve, "retrieve", fake.retrieve)
        monkeypatch.setattr(serve, "_ollama_stream_with_usage", fake.generate)
        monkeypatch.setattr(serve, "model_context_length", SimpleNamespace(get=fake.context_length))
        response = TestClient(serve.app).post("/chat", json={"query": "what is an agent?", **body})
        assert response.headers["content-type"].startswith("application/x-ndjson")
        return [json.loads(line) for line in response.text.splitlines()]
    return _chat


def test_sends_the_pieces_then_the_tokens_then_the_usage_then_done(chat):
    fake = FakeSearch([CHUNK], tokens=["An ", "[DONE]", "a\ngas."])

    messages = chat(fake, llm=True)

    assert messages == [
        {"kind": "pieces", "chunks": [PIECE]},
        _estimate(fake.prompts[0]),
        {"kind": "token", "text": "An "},
        {"kind": "token", "text": "[DONE]"},
        {"kind": "token", "text": "a\ngas."},
        USAGE,
        DONE,
    ]
    assert len(fake.searches) == 1
    assert "An agent is" in fake.prompts[0]
    assert fake.num_ctxs == [8192]


def test_without_the_llm_sends_only_the_pieces(chat):
    fake = FakeSearch([CHUNK], tokens=["unused"])

    assert chat(fake, llm=False) == [{"kind": "pieces", "chunks": [PIECE]}, DONE]
    assert fake.prompts == []
    assert fake.limit_asks == 0


def test_a_missing_prompt_count_is_sent_as_null(chat):
    fake = FakeSearch([CHUNK], tokens=["Hi"], usage={"kind": "usage", "prompt_tokens": None, "answer_tokens": 1})

    messages = chat(fake, llm=True)

    assert messages[-2:] == [{"kind": "usage", "prompt_tokens": None, "answer_tokens": 1}, DONE]


def test_the_prompt_estimate_is_the_prompt_length_over_4_rounded_up(chat, monkeypatch):
    monkeypatch.setattr(serve, "_build_prompt", lambda query, chunks, project, history: "x" * 9)
    fake = FakeSearch([CHUNK], tokens=["Hi"])

    messages = chat(fake, llm=True)

    assert messages[1] == {"kind": "prompt_estimate", "prompt_tokens": 3, "pieces_tokens": PIECES_TOKENS,
                           "project_tokens": None, "history_tokens": None, "history_pairs": 0}


def test_no_pieces_found_sends_no_tokens(chat):
    fake = FakeSearch([], tokens=["unused"])

    assert chat(fake, llm=True) == [{"kind": "pieces", "chunks": []}, DONE]
    assert fake.prompts == []
    assert fake.limit_asks == 0


def test_passes_top_k_and_chunk_type_to_the_search(chat):
    fake = FakeSearch([])

    chat(fake, llm=True, top_k=3, chunk_type="markdown")

    assert fake.searches == [("what is an agent?", 3, "markdown")]


def test_an_llm_failure_ends_with_an_error(chat):
    fake = FakeSearch([CHUNK], tokens=["An ", "agent"], fail_after=1)

    messages = chat(fake, llm=True)

    assert messages == [
        {"kind": "pieces", "chunks": [PIECE]},
        _estimate(fake.prompts[0]),
        {"kind": "token", "text": "An "},
        {"kind": "error", "error": "Ollama timed out"},
    ]


def test_a_search_failure_is_an_error_message(chat, monkeypatch):
    fake = FakeSearch([])
    monkeypatch.setattr(fake, "retrieve", MagicMock(side_effect=RuntimeError("Qdrant is down")))

    assert chat(fake, llm=True) == [{"kind": "error", "error": "Qdrant is down"}]


def test_the_project_goes_in_the_prompt_between_the_pieces_and_the_question(chat):
    fake = FakeSearch([CHUNK], tokens=["Hi"])
    project = '{"project":"RISK_DEMO","documents":[]}'

    messages = chat(fake, llm=True, project=project)

    prompt = fake.prompts[0]
    assert prompt.index("An agent is") < prompt.index(project) < prompt.index("Question: what is an agent?")
    assert messages[1] == _estimate(prompt, project_tokens=math.ceil(len(project) / 4))
    assert fake.searches == [("what is an agent?", 5, None)]


def test_the_pieces_guess_is_for_the_pieces_text_in_the_prompt(chat):
    fake = FakeSearch([CHUNK, CHUNK | {"section": "Effects"}], tokens=["Hi"])

    messages = chat(fake, llm=True)

    pieces = serve._pieces_text(fake.chunks)
    assert pieces in fake.prompts[0]
    assert messages[1]["pieces_tokens"] == math.ceil(len(pieces) / 4)


def test_without_a_project_the_prompt_is_as_before(chat):
    fake = FakeSearch([CHUNK], tokens=["Hi"])

    chat(fake, llm=True)

    assert fake.prompts == [serve._build_prompt("what is an agent?", [CHUNK])]
    assert "open project" not in fake.prompts[0]


def test_a_too_big_prompt_is_an_error_and_ollama_is_not_called(chat, monkeypatch):
    monkeypatch.setattr(serve, "_build_prompt", lambda query, chunks, project, history: "x" * 4004)
    fake = FakeSearch([CHUNK], tokens=["unused"], limit=2000)

    messages = chat(fake, llm=True, answer_room_tokens=1000)

    assert messages == [
        {"kind": "pieces", "chunks": [PIECE]},
        {"kind": "prompt_estimate", "prompt_tokens": 1001, "pieces_tokens": PIECES_TOKENS, "project_tokens": None,
         "history_tokens": None, "history_pairs": 0},
        {"kind": "error", "error": _too_big(1001, 1000)},
    ]
    assert "about 1001 tokens, the limit is 1000" in messages[-1]["error"]
    assert fake.prompts == []


def test_a_prompt_at_the_limit_is_sent(chat, monkeypatch):
    monkeypatch.setattr(serve, "_build_prompt", lambda query, chunks, project, history: "x" * 4000)
    fake = FakeSearch([CHUNK], tokens=["Hi"], limit=2000)

    messages = chat(fake, llm=True, answer_room_tokens=1000)

    assert messages[-1] == DONE
    assert fake.num_ctxs == [2000]


def test_without_answer_room_it_keeps_1000(chat, monkeypatch):
    monkeypatch.setattr(serve, "_build_prompt", lambda query, chunks, project, history: "x" * 4 * 7193)
    fake = FakeSearch([CHUNK], tokens=["unused"])

    messages = chat(fake, llm=True)

    # 8192 - 1000 = 7192
    assert messages[-1] == {"kind": "error", "error": _too_big(7193, 7192)}
    assert fake.prompts == []


def test_a_limit_failure_is_an_error_and_ollama_is_not_called(chat, monkeypatch):
    fake = FakeSearch([CHUNK], tokens=["unused"])
    monkeypatch.setattr(fake, "context_length", MagicMock(side_effect=RuntimeError("Ollama is down")))

    messages = chat(fake, llm=True)

    assert messages[-1] == {"kind": "error", "error": "Ollama is down"}
    assert fake.prompts == []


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


def test_the_ollama_stream_sends_num_ctx_as_an_option(monkeypatch):
    import httpx
    from hera.utils.rag import search
    sent = []

    def _answer(request):
        sent.append(json.loads(request.content))
        return httpx.Response(200, text=json.dumps({"response": "", "done": True}) + "\n")
    transport = httpx.MockTransport(_answer)
    real_client = httpx.Client
    monkeypatch.setattr(search.httpx, "Client", lambda **kw: real_client(transport=transport, **kw))

    list(search._ollama_stream_with_usage("p", num_ctx=8192))

    assert sent[0]["options"] == {"num_ctx": 8192}


def test_the_ollama_stream_gives_null_for_a_cached_prompt(monkeypatch):
    search = _ollama_lines(monkeypatch, [{"response": "Hi", "done": True, "eval_count": 1}])

    assert list(search._ollama_stream_with_usage("p"))[-1] == {"kind": "usage", "prompt_tokens": None, "answer_tokens": 1}
