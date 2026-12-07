"""
hera/utils/rag/prompt_budget.py

The token numbers for one chat prompt: the guesses, the model limit and the "too big" check (#543).
"""
from __future__ import annotations
import math
from typing import Optional

from .model_context_length import ModelContextLength

# Tokens kept free for the answer when none is given.
DEFAULT_ANSWER_ROOM_TOKENS = 1000


class PromptBudget:
    """Guesses the prompt size and checks it fits the model, leaving room for the answer."""

    def __init__(self, prompt: str, pieces: str, project: Optional[str], answer_room_tokens: Optional[int],
                 context_length: ModelContextLength, history: Optional[str] = None) -> None:
        self.prompt_tokens = self.token_guess(prompt)
        self.pieces_tokens = self.token_guess(pieces)
        self.project_tokens = self.token_guess(project) if project else None
        self.history_tokens = self.token_guess(history) if history else None
        self._answer_room_tokens = answer_room_tokens
        self._context_length = context_length
        self._limit: Optional[int] = None

    @staticmethod
    def token_guess(text: str) -> int:
        """About 4 characters per token for English text, see https://help.openai.com/en/articles/4936856-what-are-tokens-and-how-to-count-them."""
        return math.ceil(len(text) / 4)

    def estimate(self) -> dict:
        """The prompt_estimate message, sent before the limit is asked."""
        return {
            "kind": "prompt_estimate",
            "prompt_tokens": self.prompt_tokens,
            "pieces_tokens": self.pieces_tokens,
            "project_tokens": self.project_tokens,
            "history_tokens": self.history_tokens,
        }

    def limit(self) -> int:
        """The model's token limit, asked once on first use."""
        if self._limit is None:
            self._limit = self._context_length.get()
        return self._limit

    def answer_room_tokens(self) -> int:
        """The given room for the answer, or DEFAULT_ANSWER_ROOM_TOKENS."""
        if self._answer_room_tokens is None:
            return DEFAULT_ANSWER_ROOM_TOKENS
        return self._answer_room_tokens

    def max_prompt_tokens(self) -> int:
        """The biggest prompt guess that leaves room for the answer."""
        return self.limit() - self.answer_room_tokens()

    def too_big(self) -> bool:
        """True when the prompt guess does not fit."""
        return self.prompt_tokens > self.max_prompt_tokens()

    def error_text(self) -> str:
        """The error sent instead of the answer when the prompt does not fit the model."""
        return (f"The prompt is too big for this model (about {self.prompt_tokens} tokens, "
                f"the limit is {self.max_prompt_tokens()}). "
                "Turn off the project details or use a bigger model.")

    def error(self) -> Optional[dict]:
        """The error message when the prompt is too big, else None."""
        if self.too_big():
            return {"kind": "error", "error": self.error_text()}
        return None
