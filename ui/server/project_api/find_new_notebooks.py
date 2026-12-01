"""Find the notebooks in a files folder that a project does not track yet."""
import os
from typing import Iterable, List


def find_new_notebooks(files_dir: str, known: Iterable[str]) -> List[str]:
    """Answer the paths of the .ipynb files under the folder that are not in known.

    known is read once, so it may be a generator. Hidden folders, like Jupyter's .ipynb_checkpoints, are skipped.
    """
    found = {}
    for dirpath, dirnames, filenames in os.walk(files_dir):
        # Skip hidden folders, which also skips .ipynb_checkpoints.
        dirnames[:] = [d for d in dirnames if not d.startswith(".")]
        for f in filenames:
            if f.endswith(".ipynb") and not f.startswith("."):
                path = os.path.join(dirpath, f)
                found[os.path.abspath(path)] = path
    for resource in known:
        if resource:
            found.pop(os.path.abspath(os.path.expanduser(resource)), None)
    return list(found.values())
