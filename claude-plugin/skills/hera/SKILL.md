---
name: hera
description: >-
  Use when writing, reading or debugging Python code that uses Hera (the `pyhera` package, `from hera import toolkitHome, Project`), or when a task mentions Hera projects, datasources, repositories or toolkits such as GIS topography, buildings, land cover, tiles, demography, low/high-frequency meteorology, LSM, OpenFOAM, gaussian dispersion, wind profile, risk assessment or experiments. Hermes workflow JSON is covered by the hermes skill.
---

# Hera

Hera is a Python platform for scientific data: a MongoDB-backed data layer plus
domain **toolkits** (GIS, meteorology, dispersion simulations, risk assessment).
This skill is the map. Read the matching reference file before writing calls
into a toolkit; read the source only for what the reference does not cover.

## Find the installed source (do this instead of scanning)

```bash
python -c "import hera, os; print(hera.__version__, os.path.dirname(hera.__file__))"
```

Then open only the file the table below names. Hera pulls in heavy packages
lazily; `import hera` itself is cheap.

## Mental model

- **Project**: a named workspace. All its documents live in MongoDB in three
  collections, each document carrying `projectName`, `type`, `resource`,
  `dataFormat` and a free `desc` dict:
  - **Measurements**: observed/input data, and every toolkit datasource.
  - **Simulations**: simulation runs and outputs (e.g. Hermes workflows).
  - **Cache**: intermediate results and configs.
- `resource` is usually a *path* to a file (parquet, netcdf, geojson, ...), and
  `doc.getData()` loads it according to `dataFormat`. Mongo holds metadata, not data.
- **Datasource**: a Measurements document of `type="ToolkitDataSource"` with
  `desc` keys `toolkit`, `datasourceName`, `version` (a 3-tuple). With
  `version=None`, the default version is used (set it with
  `setDataSourceDefaultVersion`; if none is set, the latest version becomes the default).
- **Repository**: a JSON file listing datasources per toolkit. Registered
  repositories are loaded into every new project (`hera-project project create`).
- **Connection**: `~/.pyhera/config.json`, keyed by the OS user name, holds the
  Mongo host, db name, user and password. No Mongo = every Project call fails.
- If `projectName` is omitted, Hera reads it from `caseConfiguration.json` in
  the current directory (`{"projectName": "..."}`).

## Get a toolkit (never instantiate the class directly)

```python
from hera import toolkitHome
topo = toolkitHome.getToolkit(toolkitHome.GIS_RASTER_TOPOGRAPHY, projectName="MY_PROJECT")
topo.analysis      # domain calculations
topo.presentation  # plots
```

| Constant (`toolkitHome.`) | Name string | Class (module under `hera/`) | Reference |
|---|---|---|---|
| `GIS_RASTER_TOPOGRAPHY` | `GIS_Raster_Topography` | `measurements/GIS/raster/topography.py` TopographyToolkit | gis.md |
| `GIS_VECTOR_TOPOGRAPHY` | `GIS_Vector_Topography` | `measurements/GIS/vector/topography.py` TopographyToolkit | gis.md |
| `GIS_LANDCOVER` | `GIS_LandCover` | `measurements/GIS/raster/landcover.py` LandCoverToolkit | gis.md |
| `GIS_TILES` | `GIS_Tiles` | `measurements/GIS/raster/tiles.py` TilesToolkit | gis.md |
| `GIS_BUILDINGS` | `GIS_Buildings` | `measurements/GIS/vector/buildings/toolkit.py` BuildingsToolkit | gis.md |
| `GIS_DEMOGRAPHY` | `GIS_Demography` | `measurements/GIS/vector/demography.py` DemographyToolkit | gis.md |
| `METEOROLOGY_LOWFREQ` | `MeteoLowFreq` | `measurements/meteorology/lowfreqdata/toolkit.py` lowFreqToolKit | meteorology.md |
| `METEOROLOGY_HIGHFREQ` | `MeteoHighFreq` | `measurements/meteorology/highfreqdata/toolkit.py` HighFreqToolKit | meteorology.md |
| `EXPERIMENT` | `experiment` | `measurements/experiment/experiment.py` experimentHome | risk-experiment.md |
| `LSM` | `LSM` | `simulations/LSM/toolkit.py` LSMToolkit | simulations.md |
| *(no constant)* | `OF_LSM` | `simulations/openFoam/lagrangian/LSM/toolkit.py` OFLSMToolkit | simulations.md |
| `SIMULATIONS_OPENFOAM` | `OpenFOAM` | `simulations/openFoam/toolkit.py` OFToolkit | simulations.md + hermes skill |
| `SIMULATIONS_WORKFLOWS` | `hermesWorkflows` | `simulations/hermesWorkflowToolkit.py` hermesWorkflowToolkit | hermes skill |
| `GAUSSIANDISPERSION` | `GaussianDispersion` | `simulations/gaussian/toolkit.py` gaussianToolkit | simulations.md |
| `WINDPROFILE` | `WindProfile` | `simulations/windProfile/toolkit.py` WindProfileToolkit | simulations.md |
| `MACHINELEARNING_DEEPLEARNING` | `machine_deep_learning` | `simulations/machineLearningDeepLearning/toolkit.py` | read source |
| `RISKASSESSMENT` | `RiskAssessment` | `riskassessment/riskToolkit.py` RiskToolkit | risk-experiment.md |

The registry is `ToolkitHome._toolkits` in `hera/toolkit.py`. Names not in it are
looked up as toolkits registered at runtime (`toolkitHome.registerToolkit`,
`hera-project addToolkit`), then as experiments. `toolkitHome.getToolkitTable(projectName)`
lists what a project can load. `toolkitHome.DATA` (`heraData`) is **not** in the
registry: for repositories use `from hera.utils.data.toolkit import dataToolkit; dataToolkit()`
or the `hera-project repository ...` CLI (references/datalayer.md).

## Datasource and document API (every toolkit inherits it)

```python
tk.addDataSource("BET_DAGAN", resource="/abs/path/BET_DAGAN.parquet", dataFormat="parquet",
                 version=(0, 0, 1), overwrite=True, **extra_desc)
tk.setDataSourceDefaultVersion("BET_DAGAN", (0, 0, 1))
tk.getDataSourceList()                 # names
tk.getDataSourceTable()                # pandas table
df = tk.getDataSourceData("BET_DAGAN") # loaded data; version=None -> default version
doc = tk.getDataSourceDocument("BET_DAGAN")
```

Extra keyword arguments of `addDataSource` land at the top of `desc`. Some toolkits read
their settings from a nested `desc["desc"]` instead (buildings and vector topography `crs`),
so pass settings as `desc={...}`: `addDataSource(..., desc={"crs": ITM})`. Land cover's
`type` is read from either place; `desc={"type": 1}` is safe everywhere.
The registration recipe for each GIS source is in references/gis.md.

Format constants: `from hera import datatypes` (`datatypes.PARQUET` = `"parquet"`,
`CSV_PANDAS`, `NETCDF_XARRAY`, `ZARR_XARRAY`, `GEOPANDAS`, `JSON_GEOPANDAS`, `GEOTIFF`,
`JSON_DICT`, `DICT`, `STRING`, `PICKLE`, `IMAGE`, ...); the string values work too.
Project-level document calls (`addMeasurementsDocument`, `getSimulationsDocuments(type=..., **desc)`,
`addCacheDocument`, `saveData`) are in references/datalayer.md.

## Units, coordinates, angles

```python
from hera.utils import ureg, tonumber, tounit, toMeteorologicalAngle, toMathematicalAngle
from hera.measurements.GIS.utils import WGS84, ITM, convertCRS   # 4326, 2039
```

- Physical quantities are `pint` quantities from Hera's `ureg` (`5 * ureg.m / ureg.s`).
- `WSG84` (typo) is an alias of `WGS84`; both exist and equal 4326. `ITM` = 2039 (Israel).
- `convertCRS(points=[(lon, lat)], inputCRS=WGS84, outputCRS=ITM)` returns a **list of shapely
  Points** (`p = convertCRS(...)[0]; p.x, p.y`). Points are `(x, y)` = `(lon, lat)`.
  The raster topography method `topo.convertPointsCRS(...)` returns a GeoDataFrame instead.
- Meteorological angle: 0 = north, clockwise (where the wind comes from).
  Mathematical: 0 = east, counter-clockwise. Convert with the helpers, not by hand.

## Traps that cost time

| Trap | What is true |
|---|---|
| Argument order of points | Raster topography `getPointElevation(lat, long)` is lat first; land cover `getLandCoverAtPoint(lon, lat)` is lon first. Pass by keyword. |
| `createElevationSTL(...)` "writes the STL" | It **returns the STL text**. Write it yourself: `open(path, "w").write(stl)`. |
| Box corners of raster grids | Raster topography `getElevation/createElevationSTL` and land cover `getLandCover/getRoughness` take `(minx, miny, maxx, maxy, dxdy=30, inputCRS=WGS84)`. With WGS84, **`minx/maxx` are latitudes and `miny/maxy` longitudes** (the shared grid builder makes points as `(miny, minx)`). With `inputCRS=ITM` they are ITM x/y in meters. Vector toolkits (buildings, vector topography) use the normal x = longitude. Some doc examples get this backwards. |
| Default GIS datasource | Raster topography, land cover and buildings do **not** fall back to the datasource you registered. With `dataSourceName=None` they read a project config key: `defaultSRTM`, `defaultLandCover`, `defaultBuildingDataSource` (tiles: `defaultTileServer`). Missing -> `KeyError`. After `addDataSource`, call `tk.setConfig(defaultLandCover="NAME")` (etc.) or pass `dataSourceName=` on every call. |
| Registry key vs. stored name | Docs are stored under the toolkit's internal `toolkitName`, which can differ from the registry key (low-frequency meteorology: key `MeteoLowFreq`, stored `lowFreqMeteorology`). Always go through `getToolkit`, never query by guessed `toolkit=` strings. |
| Plot that "should exist" | Low-frequency meteorology has **no wind rose**: its presentation has `dailyPlots` and `seasonalPlots` only. Say so and build it (e.g. `windrose`/matplotlib) rather than invent a Hera call. |
| Module-level aliases | `from hera import toolkitHome` is an instance (singleton), `ToolkitHome` is the class. |
| Version tuples | Datasource versions are 3-tuples `(major, minor, patch)`; the CLI takes `"0,0,1"`. |

## When the reference is not enough

Read the specific toolkit file from the table: every public method has a NumPy
docstring. Full docs: https://kaplanopensource.github.io/hera/ (user guide,
per-toolkit pages, CLI reference). CLIs: `hera-project`, `hera-GIS`, `hera-LSM`,
`hera-openFoam`, `hera-workflows`, `hera-riskassessment`, `hera-experiment`,
each with `--help`; commands that touch data take `--projectName`.

References (read the one you need):
- references/datalayer.md: Project, documents, queries, cache, repositories, `hera-project` CLI
- references/gis.md: topography (raster/vector), land cover, tiles, buildings, demography
- references/meteorology.md: low- and high-frequency meteorology
- references/simulations.md: LSM, OpenFOAM toolkit, gaussian, wind profile
- references/risk-experiment.md: risk assessment and experiments
