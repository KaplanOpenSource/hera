"""A compact JSON summary of one project, for the LLM chat prompt (#543)."""
from __future__ import annotations

import json
from typing import Any, Dict


class ProjectSummary:
    """Builds the summary from what ProjectApi.documents() answers: the name, its settings, one entry per document."""

    def __init__(self, project: Dict[str, Any]) -> None:
        self._name = project["name"]
        self._documents = project["documents"]

    def text(self) -> str:
        """The summary as compact JSON: no spaces, no line breaks."""
        return json.dumps(self.as_dict(), separators=(",", ":"), default=str)

    def as_dict(self) -> Dict[str, Any]:
        """The project name and settings once, then the documents; _id, projectName and resource are left out."""
        config_type = f"{self._name}__config__"
        settings: Dict[str, Any] = {}
        documents = []
        for doc in self._documents:
            if doc.get("type") == config_type:
                settings = doc.get("desc") or {}
                continue
            documents.append(self._entry(doc))
        return {"project": self._name, "settings": settings, "documents": documents}

    @staticmethod
    def _entry(doc: Dict[str, Any]) -> Dict[str, Any]:
        """One document: its collection (from mongoengine's _cls, like Metadata.Cache), type, dataFormat and whole desc."""
        return {
            "collection": doc.get("_cls", "").split(".")[-1],
            "type": doc.get("type"),
            "dataFormat": doc.get("dataFormat"),
            "desc": doc.get("desc"),
        }
