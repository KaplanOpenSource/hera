"""
hera/utils/rag/piece_merge.py

Merges the doc pieces found for each question in a chat into one list (#543).
"""
from __future__ import annotations


def _piece_key(chunk: dict) -> tuple:
    """The same doc piece found twice has the same source, section and text."""
    return chunk["source"], chunk["section"], chunk["text"]


def merge_pieces(results: list[list[dict]], top_k: int) -> list[dict]:
    """Merges the pieces per question, oldest first: no repeats, best scores first, newest question wins ties, top_k kept."""
    # Each kept piece with its sort key: score, question number, then its place in that search.
    best: dict[tuple, tuple] = {}
    for question_index, chunks in enumerate(results):
        for place, chunk in enumerate(chunks):
            rank = (chunk["score"], question_index, -place)
            key = _piece_key(chunk)
            if key not in best or rank > best[key][0]:
                best[key] = (rank, chunk)
    ranked = sorted(best.values(), key=lambda kept: kept[0], reverse=True)
    return [chunk for _, chunk in ranked[:top_k]]
