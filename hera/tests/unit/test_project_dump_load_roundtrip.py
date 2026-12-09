"""A document dumped by `hera-project project dump` must load back."""
import json

import pytest


@pytest.mark.unit
class TestDumpThenLoad:
    @pytest.fixture()
    def dumped(self, unit_project):
        """The dict that project_dump writes for one measurements document."""
        doc = unit_project.addMeasurementsDocument(resource="/data/x.parquet", dataFormat="string",
                                                  type="myType", desc={"station": "A"})
        dumped = json.loads(json.dumps(doc.asDict(with_id=True)))
        doc.delete()
        return dumped

    def test_the_dumped_document_loads_back(self, unit_project, dumped):
        unit_project.addDocumentFromDict(dumped)
        loaded = unit_project.getMeasurementsDocuments(type="myType")
        assert [(doc.resource, doc.desc) for doc in loaded] == [("/data/x.parquet", {"station": "A"})]

    def test_the_callers_dict_is_not_changed(self, unit_project, dumped):
        before = dict(dumped)
        unit_project.addDocumentFromDict(dumped)
        assert dumped == before
