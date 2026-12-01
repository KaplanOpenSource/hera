"""SseDataSplitter: the RAG's GET /stream text, cut into its values (#543)."""
from sse_data_splitter import SseDataSplitter


def _split(reads: list[str]) -> list[str]:
    splitter = SseDataSplitter()
    values = []
    for text in reads:
        values += splitter.push(text)
    return values + splitter.end()


def test_whole_events_in_one_read():
    assert _split(["data: An \n\ndata: answer\n\ndata: [DONE]\n\n"]) == ["An ", "answer", "[DONE]"]


def test_events_cut_across_reads():
    assert _split(["da", "ta: A", "n \n", "\nd", "ata: [DONE]", "\n\n"]) == ["An ", "[DONE]"]


def test_values_keep_their_line_breaks():
    assert _split(["data: a\nb\n\ndata: \n\n\n\ndata: [DONE]\n\n"]) == ["a\nb", "\n\n", "[DONE]"]


def test_a_value_waits_until_the_next_event_starts():
    splitter = SseDataSplitter()

    assert splitter.push("data: An \n\n") == []
    assert splitter.push("data: [DONE]\n\n") == ["An "]
    assert splitter.end() == ["[DONE]"]


def test_nothing_sent_gives_nothing():
    assert _split([]) == []
