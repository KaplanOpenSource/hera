"""Merging the doc pieces found for each question in a chat (#543)."""
from hera.tests.unit import _rag_stubs

_rag_stubs.install()

from hera.utils.rag.piece_merge import merge_pieces  # noqa: E402


def _piece(section, score, text="t"):
    return {"text": text, "source": "docs/a.md", "section": section, "chunk_type": "markdown", "metadata": {},
            "score": score}


def _sections(chunks):
    return [(c["section"], c["score"]) for c in chunks]


def test_one_question_keeps_its_order():
    chunks = [_piece("A", 0.9), _piece("B", 0.8), _piece("C", 0.8)]

    assert merge_pieces([chunks], 5) == chunks


def test_repeats_are_dropped_and_the_best_score_is_kept():
    old = [_piece("A", 0.9), _piece("B", 0.5)]
    new = [_piece("B", 0.7), _piece("A", 0.4)]

    assert _sections(merge_pieces([old, new], 5)) == [("A", 0.9), ("B", 0.7)]


def test_the_same_section_with_other_text_is_not_a_repeat():
    merged = merge_pieces([[_piece("A", 0.9, "one")], [_piece("A", 0.8, "two")]], 5)

    assert [c["text"] for c in merged] == ["one", "two"]


def test_on_a_tie_the_newest_question_wins():
    oldest = [_piece("A", 0.8)]
    middle = [_piece("B", 0.8)]
    newest = [_piece("C", 0.8)]

    assert _sections(merge_pieces([oldest, middle, newest], 2)) == [("C", 0.8), ("B", 0.8)]


def test_a_repeat_at_the_same_score_counts_as_the_newest_question():
    oldest = [_piece("B", 0.8), _piece("A", 0.8)]
    newest = [_piece("A", 0.8)]

    assert _sections(merge_pieces([oldest, newest], 1)) == [("A", 0.8)]


def test_keeps_top_k_by_score():
    old = [_piece("A", 0.6), _piece("B", 0.3)]
    new = [_piece("C", 0.9), _piece("D", 0.1)]

    assert _sections(merge_pieces([old, new], 3)) == [("C", 0.9), ("A", 0.6), ("B", 0.3)]


def test_no_pieces_found_gives_none():
    assert merge_pieces([[], []], 5) == []
