"""machineLearningDeepLearning: packing by a list of ids, the two recursive
JSON walks, and validate-only.

torch, pytorch_lightning, tensorboard and SALib may be missing from the unit
environment, and none of the code under test calls into them, so whichever
is absent is stood in for by an empty mock, for the import only.
"""
import importlib
import importlib.util
import sys
from unittest import mock

import pytest

_HEAVY = [
    "torch", "torch.utils", "torch.utils.data",
    "pytorch_lightning", "pytorch_lightning.callbacks", "pytorch_lightning.loggers",
    "pytorch_lightning.utilities", "pytorch_lightning.utilities.exceptions",
    "tensorboard", "tensorboard.backend", "tensorboard.backend.event_processing",
    "SALib", "SALib.sample", "SALib.analyze",
]
_OURS = [
    "hera.simulations.machineLearningDeepLearning.toolkit",
    "hera.simulations.machineLearningDeepLearning.torch.modelContainer",
    "hera.simulations.machineLearningDeepLearning.torch",
    "hera.utils.SALibUtils",
]


@pytest.fixture()
def ml(monkeypatch):
    """The toolkit module and the container module, importable without torch."""
    missing = [name for name in _HEAVY if importlib.util.find_spec(name.split(".")[0]) is None]
    for name in missing:
        monkeypatch.setitem(sys.modules, name, mock.MagicMock())
    if missing:
        for name in _OURS:
            monkeypatch.delitem(sys.modules, name, raising=False)
    toolkitModule = importlib.import_module(_OURS[0])
    containerModule = importlib.import_module(_OURS[1])
    yield toolkitModule, containerModule
    for name in _OURS:
        monkeypatch.delitem(sys.modules, name, raising=False)


@pytest.fixture()
def toolkit(ml, tmp_path):
    cls = ml[0].machineLearningDeepLearningToolkit
    tk = cls.__new__(cls)
    tk._projectName = "UNIT_TEST_PROJECT"
    tk._FilesDirectory = str(tmp_path)
    return tk


@pytest.mark.unit
class TestPackTorchModelByID:
    def test_a_list_of_existing_ids_is_packed(self, toolkit):
        packed = []
        toolkit.getTorchModelContainerByID = lambda modelID: f"container{modelID}"
        toolkit.packTorchModel = lambda containers, fileName: packed.append((containers, fileName))
        toolkit.packTorchModelByID([1, 2], "out.zip")
        assert packed == [(["container1", "container2"], "out.zip")]

    def test_a_list_with_a_missing_id_names_it(self, toolkit):
        toolkit.getTorchModelContainerByID = lambda modelID: None if modelID == 2 else "container"
        toolkit.packTorchModel = lambda containers, fileName: None
        with pytest.raises(ValueError, match=r"\[2\] not found"):
            toolkit.packTorchModelByID([1, 2], "out.zip")


@pytest.mark.unit
class TestRecursiveJSONWalks:
    def test_pathToData_inside_a_list_of_dicts_is_prefixed_and_the_list_keeps_its_shape(self, toolkit):
        modelJSON = {"datasets": [{"pathToData": "a"}, {"pathToData": "b"}, "plain"]}
        result = toolkit.append_filesDirectory_to_pathToData(modelJSON)
        prefix = toolkit.filesDirectory
        assert result == {"datasets": [{"pathToData": f"{prefix}/a"}, {"pathToData": f"{prefix}/b"}, "plain"]}

    def test_classpath_inside_a_list_of_dicts_gets_its_filepath_and_the_list_keeps_its_shape(self, ml):
        cls = ml[0].machineLearningDeepLearningToolkit
        with mock.patch.object(cls, "get_class_info", return_value=("X", {"filepath": "/code"})):
            result = cls.update_classes_filepath({"layers": [{"classpath": "a.B"}, 5]})
        assert result == {"layers": [{"classpath": "a.B", "filepath": "/code"}, 5]}


@pytest.mark.unit
class TestOnlyValidate:
    @pytest.fixture()
    def container(self, ml, tmp_path):
        cls = ml[1].torchLightingModelContainer
        container = cls.__new__(cls)
        container.modelID = 1
        container.modelJSON = {"model": {}}
        container.state_other_models = []
        container.load = lambda: None
        container.getValidateDatasetLoader = lambda: "validationLoader"
        container.initClass = lambda description: "model"
        container.trainer = mock.MagicMock()
        container.getTrainer = lambda **kwargs: container.trainer
        checkpoint = tmp_path / "model.ckpt"
        type(container).checkpoint_path = property(lambda self: str(checkpoint))
        yield container, checkpoint
        del type(container).checkpoint_path

    def test_the_trained_weights_are_the_ones_validated(self, container):
        container, checkpoint = container
        checkpoint.write_text("weights")
        container.only_validate()
        container.trainer.validate.assert_called_once_with(
            "model", dataloaders="validationLoader", ckpt_path=str(checkpoint))

    def test_the_checkpoint_survives_whatever_continueTraining_says(self, container):
        container, checkpoint = container
        checkpoint.write_text("weights")
        container.only_validate(continueTraining=False)
        assert checkpoint.exists()

    def test_without_a_checkpoint_the_model_is_validated_as_built(self, container):
        container, checkpoint = container
        container.only_validate()
        container.trainer.validate.assert_called_once_with("model", dataloaders="validationLoader")
