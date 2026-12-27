"""The chat folder rules and the chat files of one project."""
import json

from project_api.project_chats import ProjectChats

ONE = "chat-2026-12-07T10-15-00-123-A5H9"
TWO = "chat-2026-12-07T11-00-00-000-ZZ01"


class TestChatId:
    def test_accepts_the_client_form(self):
        assert ProjectChats.is_chat_id(ONE)

    def test_refuses_anything_else(self):
        for bad in ["", "..", "../x", "chat-2026-12-07T10-15-00-123-a5h9", ONE + ".json",
                    "chat-2026-12-07T10-15-00-123-A5H9/..", "x" + ONE, ONE + "\n"]:
            assert not ProjectChats.is_chat_id(bad), bad


class TestChatFolder:
    def test_a_folder_named_after_the_project_holds_chats_directly(self, tmp_path):
        folder = tmp_path / "Alpha"

        assert ProjectChats(str(folder), "Alpha").folder() == str(folder / ".chats")

    def test_a_trailing_slash_still_counts_as_the_project_name(self, tmp_path):
        folder = tmp_path / "Alpha"

        assert ProjectChats(str(folder) + "/", "Alpha").folder() == str(folder) + "/.chats"

    def test_a_shared_folder_gets_a_subfolder_per_project(self, tmp_path):
        assert ProjectChats(str(tmp_path), "Alpha").folder() == str(tmp_path / ".chats" / "Alpha")


class TestCanSave:
    def test_no_folder_set(self):
        assert not ProjectChats("", "Alpha").can_save()

    def test_missing_folder_is_not_made(self, tmp_path):
        folder = tmp_path / "gone"

        assert not ProjectChats(str(folder), "Alpha").can_save()
        assert not folder.exists()

    def test_a_file_in_place_of_the_folder(self, tmp_path):
        (tmp_path / "f").write_text("x")

        assert not ProjectChats(str(tmp_path / "f"), "Alpha").can_save()

    def test_an_empty_folder(self, tmp_path):
        assert ProjectChats(str(tmp_path), "Alpha").can_save()


class TestChatFiles:
    def test_write_then_read(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")
        turns = [{"question": "q", "answer": "a", "tokens": {"real": {"prompt": 1}}}]

        chats.write(ONE, turns)

        assert chats.read(ONE) == {"turns": turns}
        assert json.loads((tmp_path / ".chats" / "Alpha" / (ONE + ".json")).read_text()) == {"turns": turns}

    def test_write_replaces_and_leaves_no_partial_file(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")
        chats.write(ONE, [{"question": "old"}])

        chats.write(ONE, [{"question": "new"}])

        assert chats.read(ONE) == {"turns": [{"question": "new"}]}
        assert sorted(p.name for p in (tmp_path / ".chats" / "Alpha").iterdir()) == [ONE + ".json"]

    def test_read_of_a_missing_or_bad_id_is_none(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")

        assert chats.read(ONE) is None
        assert chats.read("../secret") is None

    def test_summaries_newest_first_with_title_and_count(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")
        chats.write(ONE, [{"question": "first"}])
        chats.write(TWO, [{"question": "second"}, {"question": "more"}])
        (tmp_path / ".chats" / "Alpha" / "notes.json").write_text("{}")
        (tmp_path / ".chats" / "Alpha" / "chat-bad.json").write_text("{}")

        assert chats.summaries() == [
            {"chatId": TWO, "title": "second", "turnCount": 2},
            {"chatId": ONE, "title": "first", "turnCount": 1},
        ]

    def test_an_empty_chat_has_no_title(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")
        chats.write(ONE, [])

        assert chats.summaries() == [{"chatId": ONE, "title": "", "turnCount": 0}]

    def test_no_files_folder_lists_nothing(self):
        assert ProjectChats("", "Alpha").summaries() == []

    def test_delete(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")
        chats.write(ONE, [])

        assert chats.delete(ONE)
        assert not chats.delete(ONE)
        assert chats.read(ONE) is None


class TestRemoveAll:
    def test_removes_the_chats_and_the_empty_folders(self, tmp_path):
        chats = ProjectChats(str(tmp_path), "Alpha")
        chats.write(ONE, [])

        chats.remove_all()

        assert not (tmp_path / ".chats").exists()

    def test_keeps_other_projects_chats(self, tmp_path):
        ProjectChats(str(tmp_path), "Beta").write(TWO, [])
        chats = ProjectChats(str(tmp_path), "Alpha")
        chats.write(ONE, [])

        chats.remove_all()

        assert not (tmp_path / ".chats" / "Alpha").exists()
        assert (tmp_path / ".chats" / "Beta" / (TWO + ".json")).exists()

    def test_chats_directly_in_dot_chats_keep_other_projects_subfolders(self, tmp_path):
        folder = tmp_path / "Alpha"
        folder.mkdir()
        ProjectChats(str(folder), "Beta").write(TWO, [])
        chats = ProjectChats(str(folder), "Alpha")
        chats.write(ONE, [])

        chats.remove_all()

        assert not (folder / ".chats" / (ONE + ".json")).exists()
        assert (folder / ".chats" / "Beta" / (TWO + ".json")).exists()

    def test_no_files_folder_does_nothing(self):
        ProjectChats("", "Alpha").remove_all()
