"""Loading a registered (dynamic) toolkit through toolkitHome.getToolkit."""
import sys

import pytest

from hera import toolkitHome

PROJECT = "UNIT_TEST_PROJECT"

_TOOLKIT_SOURCE = '''
class {name}:
    def __init__(self, projectName=None, filesDirectory=None, **kwargs):
        self.projectName = projectName
'''


@pytest.fixture()
def registered(tmp_path):
    """Registers a single-file toolkit and returns its name."""
    registeredNames = []

    def _register(name):
        (tmp_path / f"{name}.py").write_text(_TOOLKIT_SOURCE.format(name=name), encoding="utf-8")
        toolkitHome.registerToolkit(toolkit_name=name, toolkit_path=str(tmp_path))
        registeredNames.append(name)
        return name

    yield _register
    for name in registeredNames:
        sys.modules.pop(name, None)
    while str(tmp_path) in sys.path:
        sys.path.remove(str(tmp_path))


@pytest.mark.unit
class TestDynamicToolkit:
    def test_it_loads(self, registered):
        toolkit = toolkitHome.getToolkit(registered("UnitDynamicToolkitA"), projectName=PROJECT)
        assert type(toolkit).__name__ == "UnitDynamicToolkitA"

    def test_it_loads_a_second_time_in_the_same_process(self, registered):
        name = registered("UnitDynamicToolkitB")
        toolkitHome.getToolkit(name, projectName=PROJECT)
        again = toolkitHome.getToolkit(name, projectName="OTHER_PROJECT")
        assert again.projectName == "OTHER_PROJECT"

    def test_a_package_toolkit_loads_a_second_time_too(self, tmp_path):
        name = "UnitDynamicToolkitPackage"
        (tmp_path / name).mkdir()
        (tmp_path / name / "__init__.py").write_text(_TOOLKIT_SOURCE.format(name=name), encoding="utf-8")
        toolkitHome.registerToolkit(toolkit_name=name, toolkit_path=str(tmp_path))
        try:
            toolkitHome.getToolkit(name, projectName=PROJECT)
            assert toolkitHome.getToolkit(name, projectName="OTHER_PROJECT").projectName == "OTHER_PROJECT"
        finally:
            sys.modules.pop(name, None)
            while str(tmp_path) in sys.path:
                sys.path.remove(str(tmp_path))

    def test_a_name_that_shadows_an_installed_module_is_still_rejected(self, registered):
        with pytest.raises(ValueError, match="would shadow"):
            toolkitHome.getToolkit(registered("json"), projectName=PROJECT)
