# Simulation toolkits

Simulation runs and outputs go in the **Simulations** collection. Full pages:
https://kaplanopensource.github.io/hera/toolkits/simulations/{lsm,openfoam,gaussian,windprofile,workflows}/

## LSM (Lagrangian Stochastic Model, Fortran executable): `LSM`

```python
lsm = toolkitHome.getToolkit(toolkitHome.LSM, projectName="P", to_xarray=True, to_database=False, forceKeep=False)
lsm.getTemplatesTable()                           # registered templates (datasources)
tpl = lsm.getTemplateByName(templateName, templateVersion=None)   # names from getTemplatesTable()
run = tpl.run(topography=None, stations=None, canopy=None, params={...},
              saveMode=toolkitHome.TOOLKIT_SAVEMODE_FILEANDDB, simulationName=None, saveDir=None)
sims = lsm.getSimulations(simulationName=None, **query)   # documents; .getData() -> xarray
lsm.getSimulationsList(wideFormat=False, **query)          # table of runs and parameters
lsm.prepareSlurmLSMExecution(baseParameters, jsonVariations, templateName, ...)
```

- Concentrations/dosages come back as pint quantities (since 2.16.3).
- CLI: `hera-LSM --help`.

## OpenFOAM: `SIMULATIONS_OPENFOAM`

`OFToolkit` **is a** `hermesWorkflowToolkit`: everything in the hermes skill
(`addWorkflowToGroup`, `executeWorkflowFromDB`, `compareWorkflowInGroup`, ...) works on it,
plus OpenFOAM-specific calls:

```python
of = toolkitHome.getToolkit(toolkitHome.SIMULATIONS_OPENFOAM, projectName="P")
of.runOFSimulation(nameOrWorkflowFileOrJSONOrResource)       # build then ./Allrun (see hermes skill caveat)
mesh = of.getMesh(caseDirectory, readParallel=True, time=0)  # DataFrame of cell-centre x, y, z
of.getMeshExtent(caseDirectory)
of.getTimeList(nameOrDirectory)
of.createEmptyCase(caseDirectory, fieldList, flowType, additionalFieldsDescription={})
of.writeEmptyField(fieldName, flowType, caseDirectory, timeOrLocation=0)
of.datasetToCaseFields(caseDirectory, dataset, fieldMap, xCoordinate, yCoordinate)
of.netcdfToCaseFields(caseDirectory, netcdfFile, fieldMap, xCoordinate, yCoordinate)
of.xarrayToSetFieldsDictDomain(xarrayData, xColumnName="x", yColumnName="y", zColumnName="z")
of.prepareSlurmWorkflowExecution(baseConfiguration, ...)
of.analysis.getVTKPipeline() ; of.analysis.executeVTKFiltersAndLoad(vtkPipeline, ...)
of.presentation.toUnstructuredVTK(data, outputdirectory, filename)
```

- Solver-specific workflow classes are chosen from the workflow `solver` field
  (`hera/simulations/openFoam/OFWorkflow.py`: `workflow_simpleFoam`,
  `workflow_buoyantReactingFoam`, `workflow_scalarTransportFoam`,
  `workflow_StochasticLagrangianSolver`, `workflow_indoorFOAMBoussinesq`, ...).
- Lagrangian dispersion on top of a flow field: `OF_LSM` toolkit
  (`hera/simulations/openFoam/lagrangian/LSM/toolkit.py`).
- CLI: `hera-openFoam --help`, `hera-workflows --help`.

## Gaussian dispersion: `GAUSSIANDISPERSION`

A tested recipe (instantaneous 10 kg release, 2 m high, 3 m/s at 10 m, neutral):

```python
from hera.utils import ureg
g = toolkitHome.getToolkit(toolkitHome.GAUSSIANDISPERSION, projectName="P")
met = g.getMeteorologyFromU10(u10=3*ureg.m/ureg.s, inversion=1000*ureg.m, stability="D")
size = (1*ureg.m, 1*ureg.m, 1*ureg.m)            # initialCloudSize: (x, y, z) sigmas
st = g.getSpaceTime(meteorology=met, sourceHeight=2*ureg.m, wind_profile_type="default",
                    maxx=5000*ureg.m, maxz=500*ureg.m, dt=1*ureg.min, dz=10*ureg.m,
                    dxdy_multiplier=1, minimal_maxy=500*ureg.m, initialCloudSize=size)
cloud = g.getGasCloud(sourceQ=10*ureg.kg, sourceHeight=2*ureg.m, initialCloudSize=size,
                      meteorology=met, wind_profile_type="default", spaceTime=st,
                      deposition_velocity=0*ureg.m/ureg.s, sigmaTypeName="briggsRural")
C = cloud.getConcentration_inst(numOfReflections=3)       # xarray over time, x, y, z
D = cloud.getDosage_inst()                                 # also getTIAC_inst(specifitActivity), *_noQ
g.presentation.plotMaxConcentrationOverTime(C, y=0*ureg.m, z=0*ureg.m)  # max over time vs distance
plt.savefig("gauss.png")                                   # plots call plt.show(); save yourself
```

- `wind_profile_type`: `"default"` or `"HotSpot"`; `stability` is a Pasquill class letter (e.g. `"D"`); `g.listSigmaTypes()`
  (e.g. `briggsRural`). Every dimensional argument is a pint quantity (`ureg`).
- Other plots: `plotFixedPointConcentrationOverTime(C, x, y, z)`,
  `plotDosagePerDistance(D, y, z, time)`, `plotFixedPointDosageOverTime(D, x, y, z)`.

## Wind profile: `WINDPROFILE`

```python
wp = toolkitHome.getToolkit(toolkitHome.WINDPROFILE, projectName="P")
ds = wp.getSpatialWind(minlat, minlon, maxlat, maxlon, IMS_TOKEN, dxdy=30)   # needs IMS API token
prof = wp.getWindProfile(xarray, height, dz)
```
