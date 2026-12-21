# Data layer: Project, documents, repositories

Full pages: https://kaplanopensource.github.io/hera/user_guide/projects/ ,
.../user_guide/working_with_data/ , .../user_guide/repositories/ , .../cli/reference/

## Project

```python
from hera import Project
proj = Project(projectName="MY_PROJECT", connectionName=None, filesDirectory=None)
proj.filesDirectory               # where toolkits write files
proj.setConfig(key=value) ; proj.getConfig()          # per-project config dict (e.g. defaultSRTM)
from hera.datalayer.project import getProjectList ; getProjectList()
```

Every toolkit **is** a Project (`abstractToolkit` subclasses `Project`), so all calls
below also work on a toolkit object.

## Documents (one API per collection)

```python
doc = proj.addMeasurementsDocument(resource="/abs/file.parquet", dataFormat="parquet",
                                   type="StationData", desc={"station": "BET_DAGAN"})
doc = proj.addSimulationsDocument(resource=..., dataFormat=..., type=..., desc={...})
doc = proj.addCacheDocument(resource=..., dataFormat=..., type=..., desc={...})

docs = proj.getMeasurementsDocuments(type="StationData", station="BET_DAGAN")  # desc fields as kwargs
docs = proj.getSimulationsDocuments(type=..., **desc) ; proj.getCacheDocuments(type=..., **desc)
data = docs[0].getData()               # loads `resource` by dataFormat
docs[0].desc ; docs[0].resource ; docs[0].id
proj.getDocumentByID(id)
proj.deleteMeasurementsDocuments(**query)   # also deleteSimulations/deleteCache
```

- Query kwargs match `desc` fields; nested fields use `__` (`params__wind__speed=5`),
  Mongo operators as suffixes (`speed__gt=3`, `name__in=[...]`).
- `proj.saveMeasurementData(name, data, desc)` (also `saveCacheData`,
  `saveSimulationData`) writes `data` to a file in `filesDirectory` in a format
  chosen from its type, and adds the document.
- Counters for unique ids: `proj.getCounterAndAdd("myCounter")`.

## Function cache

```python
from hera import cacheFunction
@cacheFunction(projectName="MY_PROJECT")
def heavy(x, y): ...          # result stored in the Cache collection, keyed by the arguments
```

## Repositories

A repository JSON gives, per toolkit (registry key), `Config` and `DataSource`
entries (also `Measurements`, `Simulations`, `Cache`, `Function`):

```json
{
  "GIS_Raster_Topography": {
    "Config": {"defaultSRTM": "SRTMGL1"},
    "DataSource": {
      "SRTMGL1": {"isRelativePath": "True",
                  "item": {"resource": "data/srtm", "dataFormat": "string"}}
    }
  }
}
```

- `isRelativePath: "True"` resolves `resource` against the JSON file's directory.
- A DataSource `item` is passed to `toolkit.addDataSource(**item)` (`version` optional,
  default `[0, 0, 1]`).

```bash
hera-project repository add /path/repo.json          # register for the user
hera-project project create MY_PROJECT               # new project loads registered repositories
hera-project repository load /path/repo.json MY_PROJECT [--overwrite]
hera-project project updateRepositories --projectName MY_PROJECT
hera-project project measurements list --project MY_PROJECT --shortcut ds   # list datasources
hera-project project version update MY_PROJECT YAVNEEL "0,0,2"              # set default version
```

Python equivalent: `from hera.utils.data.toolkit import dataToolkit; dtk = dataToolkit()`,
then `dtk.addRepository(name, path)`, `dtk.getRepositoryTable()`,
`dtk.loadAllDatasourcesInRepositoryJSONToProject(projectName, repositoryJSON, basedir)`.

## Connection

`~/.pyhera/config.json`: `{"<os user>": {"dbIP": ..., "dbName": ..., "username": ..., "password": ...}}`.
`hera-project db list|create|remove` manages it. Tests and scratch work should use their own
project name, never a shared production project.
