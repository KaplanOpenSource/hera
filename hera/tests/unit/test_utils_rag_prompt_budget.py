"""The token numbers for one RAG chat prompt (#543). No Ollama needed."""
from hera.tests.unit import _rag_stubs

_rag_stubs.install()

from hera.utils.rag.prompt_budget import PromptBudget  # noqa: E402


class FakeContextLength:
    """Stands in for ModelContextLength and counts the asks."""

    def __init__(self, limit=8192):
        self.limit = limit
        self.asks = 0

    def get(self):
        self.asks += 1
        return self.limit


def _budget(prompt_chars, project=None, answer_room_tokens=None, limit=8192, pieces=""):
    fake = FakeContextLength(limit)
    return PromptBudget("x" * prompt_chars, pieces, project, answer_room_tokens, fake), fake


def test_the_guess_is_the_length_over_4_rounded_up():
    assert PromptBudget.token_guess("") == 0
    assert PromptBudget.token_guess("x" * 8) == 2
    assert PromptBudget.token_guess("x" * 9) == 3


def test_the_estimate_has_the_prompt_pieces_and_project_guesses():
    budget, _ = _budget(9, project="p" * 5, pieces="c" * 4)

    assert budget.estimate() == {"kind": "prompt_estimate", "prompt_tokens": 3, "pieces_tokens": 1, "project_tokens": 2,
                                 "history_tokens": None}


def test_the_estimate_has_the_history_guess():
    budget = PromptBudget("x" * 9, "", None, None, FakeContextLength(), "h" * 7)

    assert budget.history_tokens == 2
    assert budget.estimate()["history_tokens"] == 2


def test_without_a_project_the_project_guess_is_none():
    budget, _ = _budget(9)

    assert budget.project_tokens is None
    assert budget.estimate()["project_tokens"] is None


def test_the_estimate_does_not_ask_the_limit():
    budget, fake = _budget(9)

    budget.estimate()

    assert fake.asks == 0


def test_the_limit_is_asked_once():
    budget, fake = _budget(9, limit=2000)

    assert budget.limit() == 2000
    budget.error()
    budget.max_prompt_tokens()

    assert fake.asks == 1


def test_the_default_room_is_1000():
    budget, _ = _budget(9, limit=8192)

    assert budget.answer_room_tokens() == 1000
    assert budget.max_prompt_tokens() == 7192


def test_the_given_room_is_used():
    budget, _ = _budget(9, answer_room_tokens=500, limit=2000)

    assert budget.answer_room_tokens() == 500
    assert budget.max_prompt_tokens() == 1500


def test_a_prompt_at_the_max_fits():
    budget, _ = _budget(4000, answer_room_tokens=1000, limit=2000)

    assert not budget.too_big()
    assert budget.error() is None


def test_a_prompt_over_the_max_is_too_big():
    budget, _ = _budget(4004, answer_room_tokens=1000, limit=2000)

    assert budget.too_big()
    assert budget.error() == {"kind": "error", "error": budget.error_text()}


def test_the_error_text_names_the_guess_and_the_max():
    budget, _ = _budget(4004, answer_room_tokens=1000, limit=2000)

    assert budget.error_text() == ("The prompt is too big for this model (about 1001 tokens, the limit is 1000). "
                                   "Turn off the project details or use a bigger model.")
