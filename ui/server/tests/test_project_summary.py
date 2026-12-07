"""The project summary sent with the chat question, and its way to the RAG (#543)."""
import json

import pytest
from fastapi.testclient import TestClient

import dependencies
from args_settings import parse_args_settings
from project_summary import ProjectSummary
from rag_chat import ANSWER_ROOM_TOKENS, RagChat
from routers import llm
from server import create_app
from fake_rag import FakeRag

BIG_DESC = {"workflow": {"nodes": {f"node{i}": {"x": "y" * 50} for i in range(20)}}}

PROJECT = {
    "name": "RISK_DEMO",
    "documents": [
        {"_cls": "Metadata.Cache", "_id": {"$oid": "1"}, "projectName": "RISK_DEMO",
         "type": "RISK_DEMO__config__", "resource": "", "dataFormat": "JSON_dict", "desc": {"defaultCRS": 2039}},
        {"_cls": "Metadata.Measurements", "_id": {"$oid": "2"}, "projectName": "RISK_DEMO",
         "type": "ToolkitDataSource", "resource": "/data/yavneel.parquet", "dataFormat": "parquet",
         "desc": {"datasourceName": "YAVNEEL"}},
        {"_cls": "Metadata.Simulations", "_id": {"$oid": "3"}, "projectName": "RISK_DEMO",
         "type": "hermesWorkflow", "resource": "/runs/a", "dataFormat": "string", "desc": BIG_DESC},
    ],
}


@pytest.fixture
def rag():
    fake = FakeRag()
    yield fake
    fake.stop()


def test_the_name_and_settings_come_once_at_the_top():
    summary = ProjectSummary(PROJECT).as_dict()

    assert summary["project"] == "RISK_DEMO"
    assert summary["settings"] == {"defaultCRS": 2039}
    assert [doc["type"] for doc in summary["documents"]] == ["ToolkitDataSource", "hermesWorkflow"]


def test_keeps_the_collection_type_data_format_and_desc():
    documents = ProjectSummary(PROJECT).as_dict()["documents"]

    assert documents[0] == {"collection": "Measurements", "type": "ToolkitDataSource",
                            "dataFormat": "parquet", "desc": {"datasourceName": "YAVNEEL"}}
    assert documents[1]["collection"] == "Simulations"


def test_drops_the_id_the_project_name_and_the_resource():
    text = ProjectSummary(PROJECT).text()

    for dropped in ('"_id"', '"projectName"', '"resource"', '"_cls"', "/data/yavneel.parquet"):
        assert dropped not in text


def test_the_desc_is_whole_and_not_cut():
    documents = ProjectSummary(PROJECT).as_dict()["documents"]

    assert documents[1]["desc"] == BIG_DESC


def test_the_text_is_compact_json():
    text = ProjectSummary(PROJECT).text()

    assert " " not in text and "\n" not in text
    assert json.loads(text) == ProjectSummary(PROJECT).as_dict()


def test_a_project_without_settings_has_empty_settings():
    summary = ProjectSummary({"name": "P", "documents": []}).as_dict()

    assert summary == {"project": "P", "settings": {}, "documents": []}


def test_the_project_is_passed_to_the_rag(rag):
    b"".join(RagChat(url=rag.url).stream("q", True, '{"project":"P"}'))

    assert rag.chats == [{"query": "q", "llm": True, "answer_room_tokens": ANSWER_ROOM_TOKENS, "project": '{"project":"P"}'}]


def test_the_route_reads_the_project_and_sends_its_summary(monkeypatch, rag):
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    monkeypatch.setattr(dependencies.warmup, "_ready", True)
    asked = []

    class FakeProjectApi:
        def __init__(self, projectName):
            asked.append(projectName)

        def documents(self):
            return PROJECT

    monkeypatch.setattr(llm, "ProjectApi", FakeProjectApi)
    client = TestClient(create_app(parse_args_settings([])))

    client.post("/llm/chat", json={"question": "what now?", "llm": True, "projectName": "RISK_DEMO"})

    assert asked == ["RISK_DEMO"]
    assert rag.chats == [{"query": "what now?", "llm": True, "answer_room_tokens": ANSWER_ROOM_TOKENS,
                          "project": ProjectSummary(PROJECT).text()}]


def test_the_route_without_a_project_name_sends_no_project(monkeypatch, rag):
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    client = TestClient(create_app(parse_args_settings([])))

    client.post("/llm/chat", json={"question": "q", "llm": True})

    assert rag.chats == [{"query": "q", "llm": True, "answer_room_tokens": ANSWER_ROOM_TOKENS}]


def test_the_route_waits_for_hera_before_reading_a_project(monkeypatch, rag):
    monkeypatch.setattr(llm, "rag_chat", RagChat(url=rag.url))
    monkeypatch.setattr(dependencies.warmup, "_ready", False)
    client = TestClient(create_app(parse_args_settings([])))

    response = client.post("/llm/chat", json={"question": "q", "llm": True, "projectName": "RISK_DEMO"})

    assert response.status_code == 503
    assert rag.chats == []
