"""The /llm/chats routes, against a fake hera."""
import pytest
from fastapi.testclient import TestClient

import dependencies
from args_settings import parse_args_settings
from server import create_app

ONE = "chat-2026-12-07T10-15-00-123-A5H9"
TURNS = [{"question": "What datasources?", "answer": "Two.", "answerState": "done", "error": None}]


@pytest.fixture
def client():
    return TestClient(create_app(parse_args_settings([])))


@pytest.fixture
def alpha(fake_hera, warmed, tmp_path):
    fake_hera(["Alpha"], {"Alpha": []}, {"Alpha": str(tmp_path)})
    return tmp_path


class TestLlmChatsRoutes:
    def test_lists_nothing_at_first_and_can_save(self, client, alpha):
        answer = client.get("/llm/chats/Alpha")

        assert answer.status_code == 200
        assert answer.json() == {"canSave": True, "chats": []}

    def test_put_then_get_then_list(self, client, alpha):
        put = client.put(f"/llm/chats/Alpha/{ONE}", json={"turns": TURNS})

        assert put.status_code == 200
        assert put.json() == {"chatId": ONE}
        assert client.get(f"/llm/chats/Alpha/{ONE}").json() == {"turns": TURNS}
        assert client.get("/llm/chats/Alpha").json() == {
            "canSave": True, "chats": [{"chatId": ONE, "title": "What datasources?", "turnCount": 1}]}
        assert (alpha / ".chats" / "Alpha" / (ONE + ".json")).is_file()

    def test_delete(self, client, alpha):
        client.put(f"/llm/chats/Alpha/{ONE}", json={"turns": TURNS})

        assert client.delete(f"/llm/chats/Alpha/{ONE}").json() == {"chatId": ONE}
        assert client.get(f"/llm/chats/Alpha/{ONE}").status_code == 404
        assert client.delete(f"/llm/chats/Alpha/{ONE}").status_code == 404

    def test_missing_chat_is_404(self, client, alpha):
        assert client.get(f"/llm/chats/Alpha/{ONE}").status_code == 404

    def test_bad_chat_id_is_400(self, client, alpha):
        for method in ("get", "delete"):
            assert getattr(client, method)("/llm/chats/Alpha/..secret").status_code == 400
        answer = client.put("/llm/chats/Alpha/chat-x", json={"turns": []})
        assert answer.status_code == 400
        assert answer.json() == {"detail": "bad chat id: chat-x"}

    def test_turns_must_be_a_list(self, client, alpha):
        assert client.put(f"/llm/chats/Alpha/{ONE}", json={"turns": {}}).status_code == 422
        assert client.put(f"/llm/chats/Alpha/{ONE}", json={}).status_code == 422

    def test_unknown_project_is_404(self, client, alpha):
        assert client.get("/llm/chats/Nope").status_code == 404

    def test_warming_up_is_503(self, client, fake_hera, monkeypatch):
        fake_hera(["Alpha"], {"Alpha": []})
        monkeypatch.setattr(dependencies.warmup, "_ready", False)

        assert client.get("/llm/chats/Alpha").json() == {"detail": "WARMING_UP"}


class TestCannotSave:
    def test_missing_folder_lists_cannot_save_and_put_fails(self, client, fake_hera, warmed, tmp_path):
        folder = tmp_path / "gone"
        fake_hera(["Alpha"], {"Alpha": []}, {"Alpha": str(folder)})

        assert client.get("/llm/chats/Alpha").json() == {"canSave": False, "chats": []}
        answer = client.put(f"/llm/chats/Alpha/{ONE}", json={"turns": TURNS})
        assert answer.status_code == 409
        assert answer.json() == {"detail": "project cannot save chats: Alpha"}
        assert not folder.exists()

    def test_no_folder_set(self, client, fake_hera, warmed):
        fake_hera(["Alpha"], {"Alpha": []})

        assert client.get("/llm/chats/Alpha").json() == {"canSave": False, "chats": []}
        assert client.put(f"/llm/chats/Alpha/{ONE}", json={"turns": TURNS}).status_code == 409
