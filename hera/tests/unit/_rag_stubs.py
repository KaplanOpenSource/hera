"""Stubs for the RAG stores and the embed model, used by the RAG unit tests (#543)."""
import importlib.util
import sys
from unittest.mock import MagicMock

# Package -> its submodules that hera.utils.rag imports.
_RAG_STORES = {
    "sentence_transformers": (),
    "qdrant_client": ("models",),
    "cassandra": ("cluster", "policies"),
}


def install():
    """Stub each RAG store package with MagicMock, only when it is missing."""
    for package, parts in _RAG_STORES.items():
        if package not in sys.modules and importlib.util.find_spec(package) is None:
            for name in (package, *(f"{package}.{part}" for part in parts)):
                sys.modules[name] = MagicMock()
