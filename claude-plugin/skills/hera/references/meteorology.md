# Meteorology toolkits

Full pages: https://kaplanopensource.github.io/hera/toolkits/measurements/meteorology/lowfreq/
and .../meteorology/highfreq/

## Low frequency (station data): `METEOROLOGY_LOWFREQ`

Registry key `MeteoLowFreq`; datasources are stored under toolkit name
`lowFreqMeteorology`. Data: parquet with a `DatetimeIndex`; column names come from
the station (IMS: `TD`, `RH`, `WS`, `WD`, ...). The toolkit does not fix them.

```python
lf = toolkitHome.getToolkit(toolkitHome.METEOROLOGY_LOWFREQ, projectName="P")

lf.addDataSource("BET_DAGAN", resource=os.path.abspath("data/BET_DAGAN.parquet"),
                 dataFormat="parquet", version=(0, 0, 1), overwrite=True)
lf.setDataSourceDefaultVersion("BET_DAGAN", (0, 0, 1))
df = lf.getDataSourceData("BET_DAGAN")          # may be dask; .compute() after filtering

df = lf.analysis.addDatesColumns(df, datecolumn=None, monthcolumn=None)
# adds curdate, yearonly, monthonly, dayonly, timeonly, Time (hour*100+minute), season
x, y, M = lf.analysis.calcHourlyDist(df, Field="WS", bins=30, normalization="density")  # capital F
lf.analysis.resampleSecondMoments(df, SamplingWindow, fieldsFirstMoments, fieldsSecondMoments)

# Plots: two groups only. Every plot needs a `datetime` column or an index named
# "datetime", else it raises "No column 'datetime' in dataframe". IMS files often
# have another index name, so: df.index.name = "datetime"
lf.presentation.dailyPlots.plotScatter(df, plotField="WS", ax=None)
lf.presentation.dailyPlots.dateLinePlot(df, plotField="WS", date="2020-07-01", ax=None)
lf.presentation.dailyPlots.plotProbContourf(df, plotField="WS", levels=None, scatter=True, ax=None)
lf.presentation.seasonalPlots.plotProbContourf_bySeason(df, plotField="WS", levels=None, scatter=True)
```

- Hour-of-day statistics by season (2x2 panels, DJF/MAM/JJA/SON) =
  `seasonalPlots.plotProbContourf_bySeason`; for one period = `dailyPlots.plotProbContourf`.
  The plots derive month/season themselves; `addDatesColumns` is only for your own grouping.
- The plots return matplotlib axes (`plotProbContourf` returns `(CS, CFS, ax)`); call
  `plt.savefig(...)` yourself.
- **No wind rose and no monthly-by-hour heatmap exist in Hera.** If asked, say so and
  draw it with matplotlib, which Hera already depends on: a polar axes with
  `set_theta_zero_location("N")`, `set_theta_direction(-1)`, and stacked `bar`s of a
  `numpy.histogram2d(WD, WS)`. Bin WD with edges `np.arange(-11.25, 360, 22.5)` after
  mapping WD >= 348.75 to WD - 360, so there are 16 sectors (16 edges -> 15 bins is the
  usual off-by-one). Use another package only if `import` of it already works.
- Station no-data marker: values <= -5000 (dropped by `calcHourlyDist`).
- Wind direction columns are meteorological degrees.

## High frequency (sonic anemometers, 10-20 Hz): `METEOROLOGY_HIGHFREQ`

```python
hf = toolkitHome.getToolkit(toolkitHome.METEOROLOGY_HIGHFREQ, projectName="P")
df = hf.parseData(path, fromTime=None, toTime=None, parser="auto")   # "auto" | "campbell" (binary) | "toa5" (ASCII)
hf.loadData(name, path, outputDirectory, fromTime=None, toTime=None, parser="auto",
            version=(0, 0, 1), overwrite=False, append=False, metadata=None)  # parquet + datasource

calc = hf.analysis.singlePointTurbulenceStatistics(sonicData, samplingWindow="30min",
                                                   start, end, height, buildingHeight, averagedHeight)
calc.fluctuations().sigma().Ustar().TKE().MOLength_Sonic()   # chainable; each adds columns
result = calc.compute()                                        # returns the averaged DataFrame

mean = hf.analysis.MeanDataCalculator(TurbCalcOrData=calc)     # derived quantities (zOverL, ...)
avg = hf.analysis.AveragingCalculator(deviceNameOrData, samplingWindow, start, end,
                                      height, buildingHeight, averagedHeight)   # T/RH data
```

The calculators are lazy (dask): nothing runs until `compute()`. Read
`highfreqdata/analysis/turbulencestatistics.py` for the full list of statistics
(`uu`, `wT`, `Rvw`, `StrucFun`, ...).
