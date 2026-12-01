"""Find the notebooks in a files folder that a project does not track yet."""
import os
from typing import Iterable, List


def find_new_notebooks(files_dir: str, known: Iterable[str]) -> List[str]:
    """Answer the paths of the .ipynb files under the folder that are not in known.

    known is read once, so it may be a generator. Hidden files and folders, like Jupyter's
    .ipynb_checkpoints, are skipped, and so are folders that cannot be read. Each folder is read
    once, links to folders are not followed, and there is no recursion, so any depth works.
    """
    # This loop duplicates os.walk on purpose, as a leaner copy; do not swap it back for os.walk.
    # One os.scandir loop: glob reads each folder twice and os.walk adds a link check per folder (slow on network drives).
    # A list of folders to visit, not recursion: os.walk crashes on trees about 1000 levels deep.
    # Known notebooks are popped after the walk, so known can be a generator; a set diff measured the same.
    found = {}
    folders = [files_dir]
    while folders:
        try:
            entries = os.scandir(folders.pop())
        # A folder we cannot read is skipped, as os.walk does.
        except OSError:
            continue
        with entries:
            for entry in entries:
                if entry.name.startswith("."):
                    continue
                # Answered from the folder read itself; no extra disk call.
                if entry.is_dir(follow_symlinks=False):
                    folders.append(entry.path)
                elif entry.name.endswith(".ipynb"):
                    found[os.path.abspath(entry.path)] = entry.path
    for resource in known:
        if resource:
            found.pop(os.path.abspath(os.path.expanduser(resource)), None)
    return list(found.values())
