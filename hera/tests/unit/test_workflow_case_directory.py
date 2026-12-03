"""The case directory of a stored workflow.

The resource of a workflow document is its JSON file
(``<FilesDirectory>/<workflowName>.json``); the case it builds is the
directory named after the workflow next to that file.  Running the case,
deleting it and reading its mesh all have to go through that directory, not
through the resource.
"""
import os
import subprocess
from types import SimpleNamespace

import pytest

from hera.simulations.hermesWorkflowToolkit import hermesWorkflowToolkit
from hera.simulations.openFoam.toolkit import OFToolkit

_REQUIRED_NODES = ["controlDict", "fvSolution", "fvSchemes", "fileWriter", "Parameters"]


def _workflowJSON():
    nodes = {
        nodeName: {"type": "general.Parameters", "Execution": {"input_parameters": {}}}
        for nodeName in _REQUIRED_NODES
    }
    return {"workflow": {"nodeList": list(_REQUIRED_NODES), "nodes": nodes, "solver": "simpleFoam"}}


def _document(resource, workflowName="flow_0001"):
    return SimpleNamespace(resource=str(resource), desc={"workflowName": workflowName})


def _ofToolkit(documents):
    toolkit = OFToolkit.__new__(OFToolkit)
    toolkit.getWorkflowDocumentFromDB = lambda *args, **kwargs: documents
    toolkit.getWorkflowListDocumentFromDB = lambda *args, **kwargs: documents
    toolkit.executeWorkflowFromDB = lambda *args, **kwargs: None
    return toolkit


@pytest.mark.unit
class TestGetWorkflowCaseDirectory:
    def test_it_is_the_directory_named_after_the_workflow_next_to_the_json(self, tmp_path):
        doc = _document(tmp_path / "flow_0001.json")
        result = hermesWorkflowToolkit.getWorkflowCaseDirectory(hermesWorkflowToolkit, doc)
        assert result == str(tmp_path / "flow_0001")

    def test_the_workflow_name_decides_not_the_file_name(self, tmp_path):
        doc = _document(tmp_path / "myFile.json", workflowName="flow_0003")
        result = hermesWorkflowToolkit.getWorkflowCaseDirectory(hermesWorkflowToolkit, doc)
        assert result == str(tmp_path / "flow_0003")

    def test_an_older_document_whose_resource_is_the_directory_is_returned_as_is(self, tmp_path):
        doc = _document(tmp_path / "flow_0001")
        result = hermesWorkflowToolkit.getWorkflowCaseDirectory(hermesWorkflowToolkit, doc)
        assert result == str(tmp_path / "flow_0001")


@pytest.mark.unit
class TestRunOFSimulation:
    def test_allrun_is_started_in_the_case_directory(self, tmp_path, monkeypatch):
        calls = []
        monkeypatch.setattr(subprocess, "run", lambda *args, **kwargs: calls.append((args, kwargs)))
        toolkit = _ofToolkit([_document(tmp_path / "flow_0001.json")])
        toolkit.runOFSimulation("flow_0001")
        assert calls == [((["./Allrun"],), {"check": True, "cwd": str(tmp_path / "flow_0001")})]

    def test_the_working_directory_of_the_caller_is_left_alone(self, tmp_path, monkeypatch):
        monkeypatch.setattr(subprocess, "run", lambda *args, **kwargs: None)
        before = os.getcwd()
        _ofToolkit([_document(tmp_path / "flow_0001.json")]).runOFSimulation("flow_0001")
        assert os.getcwd() == before


@pytest.mark.unit
class TestMeshAndTimesByName:
    @pytest.fixture()
    def toolkit(self, tmp_path):
        return _ofToolkit([_document(tmp_path / "flow_0001.json")])

    def test_the_mesh_is_read_from_the_case_directory(self, toolkit, tmp_path):
        seen = []
        toolkit.getMesh = lambda caseDirectory, **kwargs: seen.append((caseDirectory, kwargs))
        toolkit.getMeshFromName("flow_0001", readParallel=False, time=5)
        assert seen == [(str(tmp_path / "flow_0001"), {"readParallel": False, "time": 5})]

    def test_the_mesh_extent_is_read_from_the_case_directory(self, toolkit, tmp_path):
        seen = []
        toolkit.getMeshExtent = seen.append
        toolkit.getMeshExtentFromName("flow_0001")
        assert seen == [str(tmp_path / "flow_0001")]

    def test_the_time_list_looks_for_processors_in_the_case_directory(self, toolkit, tmp_path):
        processor = tmp_path / "flow_0001" / "processor0"
        (processor / "0").mkdir(parents=True)
        (processor / "20").mkdir()
        assert toolkit.getTimeList("flow_0001") == [0.0, 20.0]


@pytest.mark.unit
class TestDeepDelete:
    @pytest.fixture()
    def tk(self, unit_toolkit_factory):
        from hera import toolkitHome

        return unit_toolkit_factory(toolkitHome.SIMULATIONS_WORKFLOWS)

    @pytest.fixture()
    def storedWorkflow(self, tk):
        """A workflow added the default way, with its JSON and its case on disk."""
        doc = tk.addWorkflowToGroup(_workflowJSON(), "flow", writeWorkflowToFile=True)
        caseDirectory = tk.getWorkflowCaseDirectory(doc)
        os.makedirs(os.path.join(caseDirectory, "system"))
        return doc, caseDirectory

    def test_the_document_is_removed(self, tk, storedWorkflow):
        tk.deleteWorkflowInGroup("flow", deepDelete=True)
        assert len(tk.getWorkflowDocumentsInGroup("flow")) == 0

    def test_the_case_directory_is_removed(self, tk, storedWorkflow):
        tk.deleteWorkflowInGroup("flow", deepDelete=True)
        assert not os.path.exists(storedWorkflow[1])

    def test_the_workflow_json_is_removed(self, tk, storedWorkflow):
        tk.deleteWorkflowInGroup("flow", deepDelete=True)
        assert not os.path.exists(storedWorkflow[0].resource)

    def test_a_shallow_delete_leaves_both_on_disk(self, tk, storedWorkflow):
        doc, caseDirectory = storedWorkflow
        tk.deleteWorkflowInGroup("flow")
        assert os.path.isdir(caseDirectory)
        assert os.path.isfile(doc.resource)
