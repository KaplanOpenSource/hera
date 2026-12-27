"""Finding the untracked notebooks in a files folder, without the database."""
from project_api.find_new_notebooks import find_new_notebooks


class TestFindNewNotebooks:
    def test_finds_notebooks_in_subfolders(self, tmp_path):
        (tmp_path / "a.ipynb").write_text("{}")
        (tmp_path / "sub").mkdir()
        (tmp_path / "sub" / "b.ipynb").write_text("{}")

        found = find_new_notebooks(str(tmp_path), set())

        assert sorted(found) == [str(tmp_path / "a.ipynb"), str(tmp_path / "sub" / "b.ipynb")]

    def test_skips_other_files(self, tmp_path):
        (tmp_path / "data.csv").write_text("")

        assert find_new_notebooks(str(tmp_path), set()) == []

    def test_skips_known_notebooks(self, tmp_path):
        (tmp_path / "a.ipynb").write_text("{}")
        (tmp_path / "b.ipynb").write_text("{}")

        found = find_new_notebooks(str(tmp_path), {str(tmp_path / "a.ipynb")})

        assert found == [str(tmp_path / "b.ipynb")]

    def test_skips_hidden_folders_and_files(self, tmp_path):
        (tmp_path / ".ipynb_checkpoints").mkdir()
        (tmp_path / ".ipynb_checkpoints" / "a-checkpoint.ipynb").write_text("{}")
        (tmp_path / ".hidden.ipynb").write_text("{}")

        assert find_new_notebooks(str(tmp_path), set()) == []

    def test_reads_known_from_a_generator(self, tmp_path):
        (tmp_path / "a.ipynb").write_text("{}")
        (tmp_path / "b.ipynb").write_text("{}")
        known = (path for path in [str(tmp_path / "a.ipynb"), None])

        assert find_new_notebooks(str(tmp_path), known) == [str(tmp_path / "b.ipynb")]

    def test_works_on_a_very_deep_tree(self, tmp_path):
        folders = [tmp_path]
        for _ in range(1200):
            folders.append(folders[-1] / "d")
            folders[-1].mkdir()
        notebook = folders[-1] / "a.ipynb"
        notebook.write_text("{}")

        try:
            assert find_new_notebooks(str(tmp_path), []) == [str(notebook)]
        # pytest's own cleanup crashes on a tree this deep, so remove it from the bottom up.
        finally:
            notebook.unlink()
            for folder in reversed(folders[1:]):
                folder.rmdir()

    def test_answers_nothing_for_a_missing_folder(self, tmp_path):
        assert find_new_notebooks(str(tmp_path / "missing"), []) == []
