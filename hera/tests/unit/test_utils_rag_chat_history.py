"""The RAG's POST /chat with earlier pairs: one search per question, and the "Earlier chat" block (#543)."""
import json
import math
from types import SimpleNamespace

import pytest
from fastapi.testclient import TestClient

from hera.tests.unit import _rag_stubs

_rag_stubs.install()

from hera.utils.rag import serve  # noqa: E402


def _chunk(section, score):
    return {"text": f"About {section}", "source": "docs/a.md", "section": section, "chunk_type": "markdown",
            "metadata": {}, "score": score}


OLD = {"question": "what is an agent?", "answer": "A gas."}
OLDER = {"question": "what is risk?", "answer": "A number."}


class FakeSearch:
    """Answers set pieces per question, and keeps the searches and prompts."""

    def __init__(self, pieces_by_question, limit=8192):
        self.pieces_by_question = pieces_by_question
        self.limit = limit
        self.searches = []
        self.prompts = []

    def retrieve(self, query, top_k=None, chunk_type=None):
        self.searches.append((query, top_k, chunk_type))
        return self.pieces_by_question.get(query, [])

    def generate(self, prompt, num_ctx=None):
        self.prompts.append(prompt)
        yield {"kind": "token", "text": "Hi"}


@pytest.fixture(autouse=True)
def _block_network():
    """Lets TestClient's event loop make its local socket pair; search and LLM are faked, so no network."""


@pytest.fixture
def chat(monkeypatch):
    """Posts to /chat with the given fake search, and answers the JSON messages."""
    def _chat(fake, **body):
        monkeypatch.setattr(serve, "retrieve", fake.retrieve)
        monkeypatch.setattr(serve, "_ollama_stream_with_usage", fake.generate)
        monkeypatch.setattr(serve, "model_context_length", SimpleNamespace(get=lambda: fake.limit))
        response = TestClient(serve.app).post("/chat", json={"query": "and after that?", "llm": True, **body})
        return [json.loads(line) for line in response.text.splitlines()]
    return _chat


def test_searches_once_per_question_oldest_first(chat):
    fake = FakeSearch({})

    chat(fake, history=[OLDER, OLD], top_k=3)

    assert fake.searches == [("what is risk?", 3, None), ("what is an agent?", 3, None), ("and after that?", 3, None)]


def test_merges_the_pieces_of_all_questions(chat):
    fake = FakeSearch({
        "what is an agent?": [_chunk("Agents", 0.9), _chunk("Gas", 0.5)],
        "and after that?": [_chunk("Gas", 0.7), _chunk("Effects", 0.6)],
    })

    messages = chat(fake, history=[OLD], top_k=2)

    assert [(c["section"], c["score"]) for c in messages[0]["chunks"]] == [("Agents", 0.9), ("Gas", 0.7)]


def test_earlier_pieces_alone_still_give_an_answer(chat):
    fake = FakeSearch({"what is an agent?": [_chunk("Agents", 0.9)]})

    messages = chat(fake, history=[OLD])

    assert messages[-1] == {"kind": "done"}
    assert len(fake.prompts) == 1


def test_the_earlier_chat_goes_in_the_prompt_after_the_project_and_before_the_question(chat):
    fake = FakeSearch({"and after that?": [_chunk("Agents", 0.9)]})

    chat(fake, history=[OLDER, OLD], project='{"project":"P"}')

    prompt = fake.prompts[0]
    earlier = "Earlier chat (oldest first):\nQuestion: what is risk?\nAnswer: A number.\n\nQuestion: what is an agent?\nAnswer: A gas."
    assert prompt.index("About Agents") < prompt.index('{"project":"P"}') < prompt.index(earlier)
    assert prompt.index(earlier) < prompt.index("Question: and after that?\n\nAnswer:")
    assert prompt.count('{"project":"P"}') == 1


def test_the_estimate_has_the_history_guess_and_the_pairs_sent(chat):
    fake = FakeSearch({"and after that?": [_chunk("Agents", 0.9)]})

    messages = chat(fake, history=[OLDER, OLD])

    history = serve._history_text([OLDER, OLD])
    assert messages[1]["history_tokens"] == math.ceil(len(history) / 4)
    assert messages[1]["history_pairs"] == 2
    assert messages[1]["prompt_tokens"] == math.ceil(len(fake.prompts[0]) / 4)


def test_drops_the_oldest_pairs_until_the_prompt_fits(chat):
    fake = FakeSearch({"and after that?": [_chunk("Agents", 0.9)]})
    big = {"question": "old", "answer": "x" * 4000}
    without_big = serve._build_prompt("and after that?", [_chunk("Agents", 0.9)], None, [OLDER, OLD])
    fake.limit = math.ceil(len(without_big) / 4) + 10

    messages = chat(fake, history=[big, OLDER, OLD], answer_room_tokens=10)

    assert messages[1]["history_pairs"] == 2
    assert fake.prompts == [without_big]


def test_sends_no_pairs_when_none_fit_and_the_rest_fits(chat):
    fake = FakeSearch({"and after that?": [_chunk("Agents", 0.9)]})
    alone = serve._build_prompt("and after that?", [_chunk("Agents", 0.9)])
    fake.limit = math.ceil(len(alone) / 4) + 10

    messages = chat(fake, history=[OLDER, OLD], answer_room_tokens=10)

    assert messages[1]["history_pairs"] == 0
    assert messages[1]["history_tokens"] is None
    assert fake.prompts == [alone]
    assert "Earlier chat" not in fake.prompts[0]


def test_too_big_without_any_pairs_is_still_an_error(chat):
    fake = FakeSearch({"and after that?": [_chunk("Agents", 0.9)]}, limit=20)

    messages = chat(fake, history=[OLD], answer_room_tokens=10)

    assert messages[1]["history_pairs"] == 0
    assert messages[-1]["kind"] == "error"
    assert fake.prompts == []


def test_a_bad_pair_is_refused():
    response = TestClient(serve.app).post("/chat", json={"query": "q", "llm": True, "history": [{"question": "q"}]})

    assert response.status_code == 422
