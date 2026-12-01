"""Cuts the RAG's GET /stream text into single words.

The RAG sends each word (token) like this, in a format called SSE (server-sent events):

    data: Hello

    data:  world

    data: [DONE]

The text arrives over the network in random bits. One bit can hold half a word, or three words.
The splitter:
1. collects the bits,
2. cuts out each word between `data: ` and the blank line after it,
3. keeps a half word until the rest arrives.

It cuts at "blank line + `data: `", not at every line break.
That way a word that has a line break in it stays whole.
"""
from __future__ import annotations

# Each event the RAG's GET /stream sends is `data: <token>` and a blank line.
EVENT_START = "data: "
EVENT_GAP = "\n\n"


class SseDataSplitter:
    """Cuts the RAG's GET /stream text into its data values, even ones with line breaks (#543)."""

    def __init__(self) -> None:
        # Text read so far that is not a whole value yet.
        self._rest = ""
        self._started = False

    def push(self, text: str) -> list[str]:
        """The values that are whole now; a value cut across reads waits for the next one."""
        # The network splits text at random, so collect it first.
        self._rest += text
        if not self._started:
            if len(self._rest) < len(EVENT_START):
                return []
            self._rest = self._rest.removeprefix(EVENT_START)
            self._started = True
        values = []
        # Cut at blank line + `data: `, not at any line break, so a token with one stays whole.
        marker = EVENT_GAP + EVENT_START
        while marker in self._rest:
            value, self._rest = self._rest.split(marker, 1)
            values.append(value)
        # What is left may be half a value; it waits for the next push.
        return values

    def end(self) -> list[str]:
        """The last value, once the stream is over."""
        if not self._started or not self._rest:
            return []
        last = self._rest.removesuffix(EVENT_GAP)
        self._rest = ""
        return [last]
