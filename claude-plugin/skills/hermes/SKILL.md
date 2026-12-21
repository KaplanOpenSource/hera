---
name: hermes
description: >-
  Use when reading, editing, building or running Hermes workflow JSON files (`{"workflow": {"nodeList": ..., "nodes": ...}}`), the `hermes` Python package or the `hermes-workflow` CLI, or when storing, varying, comparing or executing OpenFOAM/simulation workflows through Hera (`hermesWorkflows` / `OpenFOAM` toolkits, `addWorkflowToGroup`, `executeWorkflowFromDB`, `hera-workflows`).
---

# Hermes workflows

Hermes turns a JSON workflow (a graph of nodes) into a Luigi pipeline. Each node
does one step: write an OpenFOAM dictionary, run a command, copy files, render a
Jinja template. In practice, a workflow is how an OpenFOAM case gets built and run.
Hera stores workflows in a project and manages runs and variations
(see "Through Hera" below; the hera skill covers the rest of Hera).

Find the installed source: `python -c "import hermes, os; print(os.path.dirname(hermes.__file__))"`.
Hermes is often not pip-installed but on `PYTHONPATH` (Hera's `Hermes/` git submodule).
Docs: https://kaplanopensource.github.io/Hermes/

## Workflow JSON anatomy (expanded form)

```json
{"workflow": {
   "root": null,
   "solver": "simpleFoam",
   "SolvedFields": "p U k omega nut",
   "AuxFields": "",
   "Templates": [],
   "nodeList": ["Parameters", "controlDict", "defineNewBoundaryConditions", "runSimulation"],
   "nodes": {
     "Parameters": {"type": "general.Parameters",
                    "Execution": {"input_parameters": {"OFversion": "of10",
                                  "targetDirectory": "{#moduleName}", "decomposeProcessors": 30}}},
     "controlDict": {"type": "openFOAM.system.ControlDict",
                     "Execution": {"input_parameters": {"values": {"application": "{workflow.solver}",
                                   "endTime": 500, "deltaT": 0.1, "writeInterval": 50}}}},
     "defineNewBoundaryConditions": {"type": "openFOAM.system.ChangeDictionary",
         "Execution": {"input_parameters": {"fields": {"U": {"internalField": "uniform (0 0 0)",
             "boundaryField": {"inlet": {"type": "fixedValue", "value": "uniform (15 0 0)"}}}}}}},
     "runSimulation": {"type": "general.RunOsCommand", "requires": ["buildAllRun"],
         "Execution": {"input_parameters": {"Method": "Command list", "Command": "./Allrun",
                                            "changeDirTo": "{Parameters.output.targetDirectory}"}}}
   }}}
```

- Every node: `type` (where its code lives: `general.X` -> `hermes/Resources/general/X/`,
  `openFOAM.system.X` -> `hermes/Resources/openFOAM/system/X/`), `Execution.input_parameters`,
  optional `requires` (nodes that must run first).
- References inside values: `{NodeName.output.key}` (another node's output),
  `{workflow.solver}` (a workflow field), `{#moduleName}` (the workflow/run name).
- **Template form**: nodes like `{"Template": "general.CopyDirectory.jsonForm"}` with no
  `Execution`. `hermes.workflow(...)` fails on it with `KeyError: 'Execution'`; expand first:
  `hermes-workflow expand wf.json caseName`.
- Node type catalog: `general.{Parameters, RunOsCommand, RunPythonCode, CopyDirectory, CopyFile,
  FilesWriter, JinjaTransform}`, `openFOAM.mesh.{BlockMesh, SnappyHexMesh, ...}`,
  `openFOAM.system.{ControlDict, FvSchemes, FvSolution, DecomposePar, ChangeDictionary, SetFields, ...}`,
  `openFOAM.constant.*`, `openFOAM.dispersion.*`, `openFOAM.BuildAllrun`. The parameters a node
  accepts are in its `jsonForm.json`.

## Where common parameters live

| You want to change | Path inside `workflow.nodes` |
|---|---|
| Inlet / boundary values (e.g. wind speed) | `defineNewBoundaryConditions.Execution.input_parameters.fields.U.boundaryField.<patch>.value`, a string such as `"uniform (5 0 0)"` (a vector, not a speed) |
| Initial field | `...fields.<field>.internalField` in the same node |
| End time, time step, write interval | `controlDict.Execution.input_parameters.values.{endTime,deltaT,writeInterval}` |
| Number of processors | `Parameters...decomposeProcessors` and `decomposePar...numberOfSubdomains` |
| Case directory | `Parameters...targetDirectory` (default `{#moduleName}`, relative to the working dir) |

Node names are chosen by the workflow author. Read `nodeList` and each node's `type`
before assuming a name; match by `type` when the name differs.

## Changing parameters: edit the dict

```python
import copy, json
wf = json.load(open("flows/base.json"))
new = copy.deepcopy(wf)
bc = new["workflow"]["nodes"]["defineNewBoundaryConditions"]["Execution"]["input_parameters"]
bc["fields"]["U"]["boundaryField"]["inlet"]["value"] = "uniform (5 0 0)"
```

Do **not** use `hermes.workflow.updateNodes`, `updateNodeValue` or `getNodeValue`: in
Hermes 3.4 they raise `AttributeError: 'str' object has no attribute 'parse'` (the
`jsonpath` argument shadows a module that is never imported). Editing the dict, then
passing the dict on, is the reliable path.

## Running with Hermes alone

```bash
hermes-workflow expand    wf.json caseName      # template form -> expanded JSON
hermes-workflow build     wf.json caseName [--parameters params.json]   # writes the Luigi module
hermes-workflow execute   caseName [--force]     # runs it
hermes-workflow buildExecute wf.json [--force]  # all of the above
```

Python: `from hermes import workflow; w = workflow(wfDict, WD_path=None, name="case1")`,
`code = w.build(workflow.BUILDER_LUIGI)` (Python source string),
`w.write(workflowName="case1", directory=".")`, `w.nodeList`, `w.nodes`, `w.solver`,
`w.getNodesParametersTable()`.

**Execution runs every node.** Hermes adds a `finalnode_xx` that requires all nodes, so a
workflow that contains a node running `./Allrun` builds *and runs* the simulation.
To only build the case, remove just the node(s) whose `Command` runs the solver or
`./Allrun` (often named `runSimulation`), and drop them from other nodes' `requires`.
Keep the other `general.RunOsCommand` nodes: e.g. `createEmptyCase`
(`hera-openFoam <solver> case createEmpty ...`) is what creates the case directory.

## Through Hera (store, vary, compare, execute)

```python
from hera import toolkitHome
wftk = toolkitHome.getToolkit(toolkitHome.SIMULATIONS_WORKFLOWS, projectName="P")
# or toolkitHome.SIMULATIONS_OPENFOAM: OFToolkit is a subclass with the same methods

doc = wftk.addWorkflowToGroup(workflowJSON=new, groupName="windRuns", writeWorkflowToFile=True)
name = doc.desc["workflowName"]          # "<group>_<NNNN>", 4-digit per-group counter; read it, never assume it
wftk.executeWorkflowFromDB(name, scheduler="local")   # builds the Luigi module and runs it
```

- `workflowJSON` accepts a file path, JSON string or dict. Adding is idempotent: a workflow
  with identical parameters returns the existing document (same name).
- Stored in the **Simulations** collection, `desc`: `groupName`, `groupID`, `workflowName`,
  `solver`, `workflow`, `parameters`. `doc.resource` = `<filesDirectory>/<workflowName>.json`.
- `executeWorkflowFromDB` writes `<filesDirectory>/<name>.py`, runs
  `python3 -m luigi --module <name> finalnode_xx_0 --local-scheduler` in the **current
  working directory** and deletes the module. Run it from `wftk.FilesDirectory` so the
  module imports and `{#moduleName}` cases land there. Needs `luigi` installed.
- **A failed node does not raise.** Luigi exits 0 by default even when tasks fail, so
  `executeWorkflowFromDB` returns normally. Check the "Luigi Execution Summary" in the
  output (or the case directory) before reporting success.
- `OFToolkit.runOFSimulation(name)` calls the above, then `os.chdir(doc.resource)` and
  `./Allrun`. With the default resource (a `.json` path) the chdir fails, and a workflow
  with its own `./Allrun` node has already run. Prefer `executeWorkflowFromDB` and run
  `./Allrun` yourself if the workflow does not.
- Look up: `getWorkflowDocumentByName(name)`, `getWorkflowDocumentsInGroup(group)`,
  `getHermesWorkflowFromDB(name)` (a hermes workflow object, class from `solver`),
  `listGroups()`, `listWorkflows(group, listParameters=True)`.
- Compare runs: `compareWorkflowInGroup`, `compareWorkflows`, `workflowTable` and
  `hera-workflows compare` currently fail with `TypeError: workflow.__init__() got an
  unexpected keyword argument 'resource'` (Hera passes `resource=`, Hermes takes
  `Resource_path=`). Compare the stored parameters directly instead:

  ```python
  import pandas as pd
  docs = wftk.getWorkflowDocumentsInGroup("windRuns")
  t = pd.DataFrame({d.desc["workflowName"]: pd.json_normalize(d.desc["parameters"], sep=".").iloc[0]
                    for d in docs})
  print(t[t.astype(str).nunique(axis=1) > 1])     # rows = parameter paths that differ
  ```
- Delete: `deleteWorkflowInGroup(group, deepDelete=False, resetCounter=True)`.

CLI (`--projectName` or `caseConfiguration.json` in the cwd):

```bash
hera-workflows list groups --projectName P
hera-workflows list workflows windRuns --projectName P --parameters
hera-workflows add windRuns_1.json --projectName P       # group taken from the file name
hera-workflows buildExecute windRuns_0001 --projectName P
hera-workflows compare windRuns --projectName P      # broken now, see above
hera-workflows variation windRuns_0001 variations.json --projectName P [--dry-run]
```
