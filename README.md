# MODELVUE

A collection of Python tools that read hydraulic and hydrological model setups and show
their configuration, in the terminal or as a self-contained HTML report.

## Installation

```bash
pip install -e .
pip install -e ".[modflow]"    # + flopy, numpy, matplotlib for flovue
pip install -e ".[ansmsh]"     # + numpy, h5py, and pyvista / PySide6 for the ansmsh window
pip install -e ".[mesh]"       # + numpy, netCDF4, pyvista / PySide6 for d3d4msh, dfm12msh, dfm23msh, sfmsh
pip install -e ".[all]"        # + netCDF4 for NetCDF-4 map / his / xboutput files
```

`dfmvue`, `dfmvue23`, `epanetvue`, `swmmvue` and `xbvue` need only the Python standard
library (classic NetCDF-3 files are read by a built-in reader); numpy makes them faster.

## Features

- **dfmvue**: Configuration of a Delft3D FM / D-HYDRO 1D2D model (`.mdu`, `.dsproj`)
- **dfmvue23**: Configuration of a Delft3D FM 2D/3D model, incl. sediment/morphology and D-Waves
- **epanetvue**: Configuration of an EPANET 2.x model, with network checks and results (`.inp`, `.rpt`, `.out`)
- **swmmvue**: Configuration of an EPA SWMM 5 model, with network checks and results (`.inp`, `.rpt`, `.out`)
- **flovue**: Configuration of a MODFLOW 6 / 2005 / NWT / USG, MT3D or SEAWAT model, read with FloPy
- **xbvue**: Configuration of an XBeach model or OET `.config` case set
- **rasvue**: Configuration of a HEC-RAS project: geometry (1D and 2D), steady / unsteady flow, plans, run messages
- **hmsvue**: Configuration of a HEC-HMS project: basin and meteorologic models, controls, runs and their results
- **f3dvue**: Configuration of a FLOW-3D simulation: physics, mesh, boundaries, geometry (STL), initial fluid, run history
- **ofvue**: Configuration of an OpenFOAM case, telling OpenFOAM.org from OpenFOAM.com: mesh, fields and BCs, numerics, results, logs
- **sfvue**: Configuration of a SFINCS model: grid and mask, inputs and forcing, structures, map / his results, run log
- **ansmsh**: Meshes of ANSYS Fluent and Workbench (Mechanical) projects: zones, loads, quality, pictures, 3D window
- **d3d4msh**: Grid of a Delft3D 4 model: bed level, boundaries, dams, observation points, grid quality, window
- **dfm12msh**: Grid of a Delft3D FM 1D2D model: 2D cells, 1D network, 1D2D links, structures, grid quality, window
- **dfm23msh**: Grid of a Delft3D FM 2D/3D model: cells, boundaries, structures, weirs, layers, grid quality, window
- **sfmsh**: Grid of a SFINCS model, regular or quadtree: mask, bed level, infiltration, boundaries, structures, window, browser map
- **modelvue**: Detect the model type of a file or folder and run the matching tool

Every tool prints to the terminal by default, except the mesh viewers (`ansmsh`, `d3d4msh`, `dfm12msh`, `dfm23msh`, `sfmsh`), which open a window (`--info` prints). `--html [FILE]` writes an HTML report instead
and opens it in the browser (`--no-browser` to skip that); `--json FILE` also dumps the
configuration to JSON.

## Usage

### Check version

```bash
modelvue --version
```

### List all available commands

```bash
modelvue-info
modelvue-info swmmvue
```

### modelvue

Detect the model type and run the matching tool. `.inp` files are told apart by their
sections (SWMM or EPANET), binary `.out` files by their header, and an `.mdu` goes to
`dfmvue` when it names 1D input files or its net file holds a 1D network, otherwise to
`dfmvue23`. A folder holding several kinds of model is reported as ambiguous.

```bash
modelvue model.inp
modelvue FlowFM.mdu --html
modelvue detect folder
modelvue dfmvue23 FlowFM.mdu --all     # same as: dfmvue23 FlowFM.mdu --all
```

### dfmvue

Delft3D FM 1D2D model: MDU, UGRID network/mesh, branches, cross sections, roughness,
storage nodes, structures, external forcing (`.ext` / `.bc`), polylines, initial fields,
and the `.dia`, map and his output when the model has been run.

```bash
dfmvue FlowFM.mdu
dfmvue project_folder                  # finds the .mdu (incl. *.dsproj_data)
dfmvue Project.dsproj --model FlowFM   # pick one MDU when several exist
dfmvue FlowFM.mdu --all                # every MDU keyword
dfmvue FlowFM.mdu --html report.html --no-browser
```

### dfmvue23

Delft3D FM 2D/3D model: mesh, boundary conditions (time series, harmonic, astronomic,
3D profiles), thin dams, fixed weirs, observation points, cross sections, structures,
vertical layers, physics and numerics, sediment / morphology (`.sed` / `.mor`), and a
coupled D-Waves model (`.mdw`). Option codes are decoded from the MDU's own comments.

```bash
dfmvue23 FlowFM.mdu
dfmvue23 FlowFM.mdu --html
dfmvue23 FlowFM.mdu --json config.json
```

### epanetvue

EPANET 2.x model: every section of the `.inp`, network checks (references, connectivity,
supply sources, valves, curves, patterns), and the `.rpt` and binary `.out` results.

```bash
epanetvue Net1.inp
epanetvue folder                       # every .inp in the folder (and below)
epanetvue Net1.inp --rpt run.rpt --out run.out
epanetvue Net1.out                     # only a binary output file
epanetvue Net1.inp --all --html
```

### swmmvue

EPA SWMM 5 model: every section of the `.inp`, network checks, and the `.rpt`
(continuity errors, flooding, instability) and binary `.out` results.

```bash
swmmvue model.inp
swmmvue model.inp --rpt run.rpt --out run.out
swmmvue model.inp --html
```

### flovue

MODFLOW model read with FloPy: MODFLOW 6 simulations and classic name-file models
(MODFLOW-2005, NWT, USG, MODFLOW-2000, MT3DMS / MT3D-USGS, SEAWAT). Grid, time
discretisation, solver, every package, FloPy's model check, and the listing, head and
budget files. Needs `flopy` and `numpy` (`matplotlib` for the figures).

```bash
flovue mfsim.nam
flovue model.nam --version mfnwt
flovue folder --model sagehen
flovue mfsim.nam --no-check --html
```

### xbvue

XBeach model: `params.txt`, grid and bathymetry, wave boundary, water-level and
vegetation files, OET test-bed `.config` case sets, and `xboutput.nc` when present.

```bash
xbvue params.txt
xbvue case_folder
xbvue Holland1976 --case Raai1085      # one case of a set
xbvue Holland1976 --details            # full detail for every case
```

### rasvue

HEC-RAS project: the `.prj` and every file it lists.

- **Geometry** (`.gNN`): river reaches, cross sections, bridges, culverts, inline and
  lateral structures, junctions, storage areas, 2D flow areas, SA/2D connections, BC
  lines, break lines and pump stations. The report adds a map, longitudinal profiles,
  sample cross sections and data checks (bank stations, Manning's n, station order).
- **Steady flow** (`.fNN`) and **unsteady flow** (`.uNN`): boundary and initial
  conditions, plus hydrographs and rating curves stored as tables.
- **Plans** (`.pNN`): simulation window, intervals, solver settings, and the computation
  messages and volume accounting when the plan has been run.
- **RAS Mapper** (`.rasmap`): layers and projection.

With `h5py` installed the geometry HDF (`.gNN.hdf`) adds 2D mesh statistics, and the
plan HDF (`.pNN.hdf`) adds a results summary. A file name or folder is enough: GIS
`.prj` projection files are skipped.

```bash
rasvue Muncie.prj
rasvue Muncie.g04                      # any file of the project
rasvue "7.0.2 Examples"                # every project below
rasvue "7.0.2 Examples" --project Muncie
rasvue Muncie.prj --all --html
```

### hmsvue

HEC-HMS project: the `.hms` and its basin models (element network, loss / transform /
baseflow / routing methods, map with the GIS layers), meteorologic models (methods,
gage weights), control specifications, simulation runs, time-series gages, paired data and
grids. For computed runs it reads `results/RUN_<name>.results` (peak flow and time,
volumes, Nash-Sutcliffe and bias against observed flow) and the run log. DSS files are
listed, not read.

```bash
hmsvue castro.hms
hmsvue samples                         # every .hms below
hmsvue castro.hms --all                # every element parameter
hmsvue castro.hms --html
```

### f3dvue

FLOW-3D simulation: the solver input `prepin.<name>` (Fortran namelists) - title and
notes, physics (gravity, viscosity, turbulence model), fluid properties and property
tables, mesh blocks, mesh boundary conditions, geometry components (STL files are read
for their triangle count and extent; boxes), fluid regions and the initial fluid
elevation, baffles / flux planes, output requests and numerical options. The report
draws a side view of the domain with the mesh, the geometry outline, the initial water
and the boundary fluid elevations.

When the simulation has run it also reads `report.<name>` (cell summary, boundaries,
completion), `hd3msg.<name>` or `<name>.simHist` (time step, fluid volume and volume
error per short print, plotted), `hd3out.<name>` (solver timing), `hd3opt.<name>`
(solver options in effect) and `g_flsgrf*.<name>` (output times and the variables in
the result file). The binary `flsgrf` result file itself is not read.

```bash
f3dvue prepin.Ogee_Weir_001
f3dvue Ogee_Weir_001                   # a simulation folder, or a workspace with several
f3dvue workspace --sim Ogee_Weir_001
f3dvue prepin.Ogee_Weir_001 --all      # every namelist parameter and short print
f3dvue prepin.Ogee_Weir_001 --html
```

### ofvue

OpenFOAM case: a folder with `system/controlDict` (or any file inside it, such as the
empty `case.foam` ParaView opens).

- **Distribution**: whether the case was made with **OpenFOAM.org** (The OpenFOAM
  Foundation, versions 4-13 and dev) or **OpenFOAM.com** (ESI-OpenCFD, vYYMM versions such
  as v2206), with the version and every piece of evidence: the file banners, the build
  line of logs, `solver <module>;` in controlDict (OpenFOAM.org v11+ `foamRun`), and files
  only one distribution uses - `momentumTransport`, `physicalProperties`,
  `fvConstraints`, `fvModels`, `surfaceFeaturesDict` (.org) against `PDRblockMeshDict`,
  `surfaceFeatureExtractDict`, `setExprFieldsDict` (.com).
- **Set-up**: controlDict (time control, function objects), turbulence and physical
  properties, fvSchemes, fvSolution (linear solvers, PISO / PIMPLE / SIMPLE, relaxation),
  decomposeParDict, and every other dictionary in `system/` and `constant/`.
- **Mesh**: `constant/polyMesh` (counts, patches, extent), blockMeshDict (drawn with its
  patches), PDRblockMeshDict, snappyHexMeshDict, mesh logs.
- **Fields**: the initial and boundary conditions in `0/` as a patch-by-field table; the
  written times with field statistics in time, and colour maps of the latest fields for
  2D (one-cell-thick) meshes.
- **Runs**: logs (`log.*`, `*.log`) - residuals, Courant number, run time, errors - and
  the data files in `postProcessing/`.

ASCII, binary and gzip-compressed files are read with the standard library.

```bash
ofvue cavity
ofvue cavity/cavity.foam
ofvue tutorials --case cavity          # one case of many below a folder
ofvue cavity --all                     # every dictionary entry
ofvue cavity --html
```

### sfvue

SFINCS model: a folder with `sfincs.inp` (or the file itself).

- **Set-up**: grid (size, origin, rotation, EPSG), times, processes, physics, numerics
  and output settings, with a short meaning for each `sfincs.inp` key.
- **Inputs**: the active-cell index and mask (binary or ASCII), per-cell grids (bed level,
  Manning, infiltration files), subgrid tables, water level boundaries (`bnd` / `bzs`),
  point discharges (`src` / `dis`), uniform meteo (`prc`, `wnd`), Delft3D meteo and
  spiderweb files, and NetCDF forcing (e.g. `netamprfile` rainfall: grid mean and maximum
  in time, and a map of the total).
- **Structures**: observation points, cross-sections, thin dams, weirs, drainage structures,
  drawn on maps of the mask and the bed level.
- **Results**: `sfincs_map.nc` (maps of the maximum depth and water level, cumulative
  rainfall and infiltration, time of the maximum) and `sfincs_his.nc` (water levels at
  the observation points, discharge through the cross-sections).
- **Run**: the log (SFINCS version, active cells, processes, progress, time per part) and
  run scripts.

SFINCS writes NetCDF-4 files; reading them needs `pip install netCDF4` (the other files
use only the standard library).

```bash
sfvue 201707_Nesat_Haitang
sfvue 201707_Nesat_Haitang/sfincs.inp
sfvue runs --sim event01               # one model of many below a folder
sfvue 201707_Nesat_Haitang --all       # every sfincs.inp key
sfvue 201707_Nesat_Haitang --html
```

### ansmsh

Meshes of ANSYS Fluent and of the Mechanical systems in Workbench projects. ANSYS is not
needed, and projects are never changed.

| Program | Files |
|---|---|
| Fluent | `.msh`, `.cas`, also `.gz` and `.h5` |
| Mechanical | `ds.dat` in a solved project; `.cdb`, `.inp`, `.dat` with NBLOCK / EBLOCK sections |

It shows node and element counts, element shapes, size, cell and face zones (Fluent) or
bodies, supports, loads, contacts and named selections (Mechanical), and mesh quality. The
HTML report adds pictures of the mesh, outside and cut through the middle.

- Mechanical writes `ds.dat` when it solves. After remeshing, solve again, or the previous
  mesh is shown.
- Of the numbered saves of one run (`FFF-3-00045.cas.gz` ...) the latest is read.
- Quality for Fluent: orthogonal quality, equiangle skewness, cell volume, face area ratio.
  For Mechanical: element quality, skewness from face angles, volume or area, edge ratio
  (Mechanical uses a volume-based skewness for tetrahedra, so its numbers differ).

```bash
ansmsh                                 # window on the current folder
ansmsh project.wbpj                    # a folder, a project or one mesh
ansmsh --info FFF.msh                  # print the details, no window
ansmsh folder --mesh clamper --all     # print meshes with this text in their name or path, in full
ansmsh FFF.msh --html                  # HTML report, no window
```

`ansmsh` opens a window to rotate the mesh, hide parts, cut it, colour it by quality, show
only the worst elements and click an element to identify it. It needs
`pip install "modelvue[ansmsh]"`. `--info`, `--all`, `--mesh`, `--json` and `--html` work
without the window and need only numpy (`h5py` for `.h5` files).

The readers can be used in scripts:

```python
from modelvue.ansmsh import read_mesh
m = read_mesh("FFF.msh")
q = m.metric("Orthogonal quality")     # one value per cell
```

### d3d4msh, dfm12msh, dfm23msh

Grids of Delft3D models, in the same window as `ansmsh`. Delft3D is not needed, and models are
never changed.

| Tool | Model | Files |
|---|---|---|
| `d3d4msh` | Delft3D 4 (Delft3D-FLOW) | `.mdf`, or a `.grd` alone |
| `dfm12msh` | Delft3D FM 1D2D | `.dsproj`, `.mdu`, or a `_net.nc` / `_map.nc` alone |
| `dfm23msh` | Delft3D FM 2D / 3D | the same |

They show the cells, bed level, open boundaries, structures, thin dams and observation points.
`d3d4msh` adds dry points, discharges and the (M,N) number of each cell; `dfm12msh` the 1D
network, its calculation points, the 1D2D links, and what lies on the branches; `dfm23msh` fixed
weirs, dry areas and the layers of a 3D model (listed, not drawn: the grid is the same in every
layer).

Grid quality per cell, with the advised values of the Deltares manuals:

- Orthogonality, 0 is best. Delft3D 4: cosine of the angle between the two grid directions at the
  cell centre (advised 0.02 or lower). Delft3D FM: cosine of the angle between an edge and the line
  through the circumcentres beside it (advised 0.01 or lower).
- Smoothness, 1 is best. Delft3D 4: length ratio of adjacent cells, in M and in N (advised 1.2 or
  lower). Delft3D FM: area ratio of adjacent cells.
- Aspect ratio, cell size and cell area.

```bash
d3d4msh                                # window on the current folder
d3d4msh 001.mdf                        # one model
dfm12msh Project.dsproj
dfm23msh --info FlowFM.mdu             # print the details, no window
dfm23msh FlowFM.mdu --all              # with every part and the quality distribution
dfm12msh FlowFM_net.nc --html          # HTML report, no window
```

The window needs `pip install "modelvue[mesh]"`; the rest needs only numpy, and netCDF4 for
NetCDF-4 files. In scripts:

```python
from modelvue.dfm23msh import read_mesh
m = read_mesh("FlowFM.mdu")
q = m.metric("Orthogonality")          # one value per cell
```

### sfmsh

Grid of a SFINCS model, in the same window. SFINCS is not needed, the model does not need to have
been run, and it is never changed.

- **Grids**: regular (`indexfile` and `mskfile`, binary or ASCII) and quadtree (`qtrfile`), rotated
  or not. Cells are shown by mask: active, water level boundary, outflow boundary and so on.
- **Values per cell**: bed level, or with subgrid tables the lowest, mean and highest level in the
  cell and the range; Manning, infiltration and other per-cell inputs; cell size.
- **On the map**: water level boundary points, discharge points, drainage structures, thin dams,
  weirs, cross-sections and observation points. Points outside the active cells are reported.
- Click a cell for its SFINCS numbers (m,n), counted from 1, and its values. On a quadtree grid the
  numbers count per level, level 1 being the coarsest.

`--html` shows the pictures on OpenStreetMap when `sfincs.inp` gives an `epsg` code (needs `pyproj`, part of the
`mesh` extra). Each picture has a choice of map and a slider for the opacity of the cells. The map comes from
[OpenFreeMap](https://openfreemap.org) (OpenStreetMap data) when the page is opened, drawn with MapLibre from unpkg.com, so it
needs a connection and tells OpenFreeMap which area you look at.

`--bathy FILE` lays your own bathymetry below the cells, with a colour scale and relief shading
(which can be switched off): in the window, in `--html` and in `--map`.
The detail follows the zoom, down to the cells of the file, whose edges
show when zoomed in (up to 12 million of them; a larger file is averaged). A file in other coordinates than the model is
resampled, so there the cells are those of the resampled bathymetry.
In the window, File > Open bathymetry does the same. The opacity of the cells and the bathymetry itself can be changed in
all three; the pictures of `--html` can also be switched to the street map. It is stored in the pages, so it needs no connection.

- **Files**: GeoTIFF (needs `tifffile`, and `imagecodecs` for some compressions), ESRI ASCII grid (`.asc`), NetCDF with
  evenly spaced x and y or lon and lat, and XYZ points on a regular grid (`.xyz`, `.txt`, `.csv`).
- **Values**: elevations in m, positive up (sea bed negative). NetCDF variables marked `positive: down` are turned round.
- **Coordinates**: converted to those of the model. If the file does not give its system (a `.asc` or `.xyz` without a
  `.prj`), that of the model is assumed; `--bathy-epsg 4326` sets another.

`--map` writes a single web page with a zoomable map of every cell. It works offline and needs no
Python, so it can be sent to others.

```bash
sfmsh                                  # window on the current folder
sfmsh 201907_Danas                     # a model folder, or its sfincs.inp
sfmsh sfincs.nc                        # a quadtree grid without its model
sfmsh --info 201907_Danas              # print the details, no window
sfmsh 201907_Danas --html              # HTML report with pictures to zoom and drag
sfmsh 201907_Danas --bathy bathy.tif   # your bathymetry below the cells; also with --html and --map
sfmsh 201907_Danas --map               # zoomable map in the browser
sfmsh runs --mesh Gaemi --map          # one model of many below a folder
```

`modelvue PATH` runs `sfvue` for a SFINCS model; call `sfmsh` for its grid. In scripts:

```python
from modelvue.sfmsh import read_mesh
m = read_mesh("201907_Danas/sfincs.inp")
z = m.metric("Bed level")              # one value per active cell
row = m.cells_at([(173933, 2512890)])  # active cell at a point, -1 if there is none
```

## Python API

```python
import modelvue

cfg = modelvue.load("Net1.inp")        # tool picked from the path
modelvue.show(cfg)
modelvue.report(cfg, "net1.html")

from modelvue import swmmvue           # or use one tool directly
cfg = swmmvue.build_config("model.inp", rpt="run.rpt", out="run.out")
swmmvue.write_html(cfg, "model.html", open_browser=False)
```

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check modelvue
```
