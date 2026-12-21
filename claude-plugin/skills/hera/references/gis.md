# GIS toolkits

Constants: `from hera.measurements.GIS.utils import WGS84, ITM, convertCRS`
(`WSG84` is the same value, kept for old code). Signatures below are exact.

## Raster topography: `GIS_RASTER_TOPOGRAPHY` (SRTM .hgt tiles)

```python
topo = toolkitHome.getToolkit(toolkitHome.GIS_RASTER_TOPOGRAPHY, projectName="P")
h = topo.getPointElevation(lat=32.08, long=34.78)                 # float, m above sea level. Arg is `long`.
df = topo.getPointListElevation(pointList, inputCRS=WGS84)        # adds `elevation` column; WGS84 only
ds = topo.getElevation(minx=lat0, miny=lon0, maxx=lat1, maxy=lon1, dxdy=30, inputCRS=WGS84)
stl = topo.createElevationSTL(minx=lat0, miny=lon0, maxx=lat1, maxy=lon1, dxdy=30,
                              shiftx=0, shifty=0, inputCRS=WGS84, solidName="Topography")
with open("topography.stl", "w") as f:
    f.write(stl)                                                    # the method only returns text
stl = topo.getElevationSTL(ds, shiftx=0, shifty=0, solidName="Topography")  # from an existing grid
ds2 = topo.getElevationOfXarray(xarray_dataset)                    # needs lat/lon variables
pts = topo.convertPointsCRS(points, inputCRS=WGS84, outputCRS=ITM)  # GeoDataFrame (module-level convertCRS returns a list of Points)
topo.analysis.calculateStastics(ds)                                 # (sic) spelling
```

- WGS84 box: `minx/maxx` = latitude, `miny/maxy` = longitude. ITM box: x/y meters.
- `dxdy` is meters. More than 1,000,000 grid points raises `MemoryError`.
- Result of `getElevation`: xarray Dataset over `(i, j)` with `lat`, `lon` and `elevation`.
- Datasource: `dataSourceName=` argument, else project config `defaultSRTM`
  (`proj.getConfig()["defaultSRTM"]`). The datasource resource is a directory of `.hgt` files
  named like `N32E034.hgt`.
- A 2 km box around a point in WGS84: about 0.009 deg latitude per km, and
  0.009/cos(lat) deg longitude per km. Or convert the center to ITM, add/subtract
  1000 m, and pass `inputCRS=ITM`.

## Land cover: `GIS_LANDCOVER`

```python
lc = toolkitHome.getToolkit(toolkitHome.GIS_LANDCOVER, projectName="P")
lc.addDataSource("Type-1", resource=os.path.abspath("data/landcover.tif"), dataFormat="string",
                 version=(0, 0, 1), overwrite=True, desc={"type": 1})   # "string" = path opened with rasterio
lc.setConfig(defaultLandCover="Type-1")      # else pass dataSourceName= to every call
code = lc.getLandCoverAtPoint(lon=34.78, lat=32.08, inputCRS=WGS84)   # lon first here
z0 = lc.getRoughnessAtPoint(lon=34.78, lat=32.08)
grid = lc.getLandCover(minx=lat0, miny=lon0, maxx=lat1, maxy=lon1, dxdy=30)          # same lat-first box as topography
rough = lc.getRoughness(minx, miny, maxx, maxy, dxdy=30, isBuilding=False,
                        windMeteorologicalDirection=None, resolution=None)
rough = lc.getRoughnessFromLandcover(grid, windMeteorologicalDirection=None, resolution=None, isBuilding=False)
lc.getCodingMap(datasourceName)                                        # dict: land-cover int -> name
lc.presentation.plotLandcover(plot, landcover) ; lc.presentation.plotRoughness(plot, landcover)
```

## Tiles (map images): `GIS_TILES`

```python
tiles = toolkitHome.getToolkit(toolkitHome.GIS_TILES, projectName="P")
img = tiles.getImageFromCorners(minx, miny, maxx, maxy, zoomlevel=15, tileServer=None,
                                inputCRS=WGS84, outputCRS=WGS84)
tiles.setDefaultTileServer(url_template)   # stored in project config "defaultTileServer"
tiles.presentation.plot(img, inputCRS=WGS84, outputCRS=ITM, ax=None)
```

## Vector topography: `GIS_VECTOR_TOPOGRAPHY` (contour shapefiles)

```python
vt = toolkitHome.getToolkit(toolkitHome.GIS_VECTOR_TOPOGRAPHY, projectName="P")
gdf = vt.cutRegionFromSource(shapeDataOrName, datasourceName, isBounds=False, crs=None)
stl = vt.regionToSTL(shapeDataOrName, dxdy, datasourceName, crs=None)   # STL text
stl = vt.geoPandasToSTL(gdf, dxdy=50, solidName="Topography")
dem = vt.toDEM(regionNameOrData, dxdy=50)
vt.analysis.addHeight(data, groundData, coord1="x", coord2="y", coord3="z", resolution=10)
```

## Buildings: `GIS_BUILDINGS`

```python
b = toolkitHome.getToolkit(toolkitHome.GIS_BUILDINGS, projectName="P")
b.addDataSource("BNTL", resource=os.path.abspath("data/buildings/BLDG.shp"), dataFormat="geopandas",
                version=(0, 0, 1), overwrite=True, desc={"crs": ITM})   # crs MUST be inside desc={...}
b.setConfig(defaultBuildingDataSource="BNTL")  # else pass dataSourceName= to every call
gdf = b.getBuildingsFromRectangle(minx=lon0, miny=lat0, maxx=lon1, maxy=lat1,
                                  dataSourceName=None, inputCRS=WGS84, withElevation=False)  # normal x=lon
gdf = b.getBuildingHeightFromRasterTopographyToolkit(gdf, topographyDataSource=None)
gdf.columns   # height column varies by source: BNTL layers use HEIGHT; Hera's default name is BLDG_HT
b.buildingsGeopandasToSTLRasterTopography(gdf, buildingHeightColumn, buildingElevationColumn,
                                          outputFileName, flatTerrain=False,
                                          referenceTopography=0, nonFlatTopographyShift=10)  # writes the file; needs FreeCAD
```

- The box query reads the CRS from `desc["desc"]["crs"]`. Registered with `crs=ITM` as a plain
  keyword, it fails with `KeyError: 'desc'`; pass `desc={"crs": ITM}`.
- Buildings partly inside the box are included (intersects, not within).
- STL export of buildings needs the FreeCAD Python module; without it Hera logs
  "FreeCAD module is not installed" and writes nothing.

## Demography: `GIS_DEMOGRAPHY`

```python
d = toolkitHome.getToolkit(toolkitHome.GIS_DEMOGRAPHY, projectName="P")
d.loadData(regionaName, dataOrFileName, version=(0, 0, 1), metadata={}, overwrite=False)  # (sic) regionaName
pop = d.analysis.calculatePopulationInPolygon(shapelyPolygon, dataSourceOrData, populationTypes=None)
area = d.analysis.createNewArea(shapeNameOrData, dataSourceOrData, populationTypes=None, convex=True)
d.presentation.plotPopulationDensity(gdf, populationType="total_pop")   # also plotPopulation, plotPopulationOnMap(gdf, tilesToolkit, ...)
```

## CLI

`hera-GIS topography_raster list|toSTL ...`, `hera-GIS buildings list|toSTL ...`,
`hera-GIS landcover getLandcover ...`; run `hera-GIS <sub> --help` for arguments.
