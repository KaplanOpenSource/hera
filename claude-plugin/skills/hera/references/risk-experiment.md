# Risk assessment and experiments

Full pages: https://kaplanopensource.github.io/hera/toolkits/risk_assessment/ and
https://kaplanopensource.github.io/hera/toolkits/measurements/experiment/

## Risk assessment: `RISKASSESSMENT`

```python
risk = toolkitHome.getToolkit(toolkitHome.RISKASSESSMENT, projectName="P")
risk.listAgentsNames()
agent = risk.getAgent("SomeAgent", version=None)          # name or description dict
risk.loadAgent(name, agentDescription, version)            # register an agent (JSON description)
areas = risk.analysis.getRiskAreas(tenbergeCoefficient, levels, Q=1*ureg.kg,
                                   protectionPolicy=None, LSMfile=None, **LSMparams)
Policy = risk.ProtectionPolicy                              # property returning the class (ActionIndoor, ActionMasks, ...)
risk.presentation.plotCasualtiesRose(results, area, severityList, ...)  # casualties by wind direction
```

- An agent = effects (injury per concentration/dosage) + injury levels + calculators.
  Effect classes are created by name through `pydoc.locate`, so custom subclasses
  must follow `Calculator<Name>`, `InjuryLevel<Name>`, `Injury<Name>`, `Action<Name>`.
- Concentration fields usually come from an LSM run (xarray, pint units).
- Code: `hera/riskassessment/` (`agents/`, `effects/`, `protectionpolicy/`,
  `presentation/casualtiesFigs.py`). CLI: `hera-riskassessment --help`.

## Experiments: `EXPERIMENT`

Field-experiment data (devices, trials) described by an Argos experiment zip.

```python
home = toolkitHome.getToolkit(toolkitHome.EXPERIMENT, projectName="P")
home.getExperimentsTable()
exp = home.getExperiment("EXPERIMENT_NAME")                # experimentSetupWithData
df = exp.getDataFromDateRange(deviceType, startTime, endTime, deviceName=None, withMetadata=True)
trial = exp.trialSet["TrialSetName"]["TrialName"]          # Argos objects with data
df = trial.getData(deviceType, deviceName=None, startTime=None, endTime=None)
```

An experiment name passed to `toolkitHome.getToolkit("EXPERIMENT_NAME", ...)` also
resolves (third step of the lookup). CLI: `hera-experiment --help`.
