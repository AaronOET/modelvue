# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

---

## [0.9.2] - 2026-12-27

### Added

- `sfmsh --bathy FILE`: your own bathymetry below the cells, with a colour scale and relief shading that can be switched off and detail that follows the zoom down to the cells of the file, in the window (also File > Open bathymetry), `--html` and `--map`, from a GeoTIFF, ESRI ASCII grid, NetCDF or regular XYZ file. It is converted to the coordinates of the model (`--bathy-epsg` for a file that does not give its own) and stored in the pages, so they need no connection. Each picture of `--html` has a choice of Streets, Bathymetry or None instead of the on/off switch for the map. GeoTIFF needs `tifffile` (now in the `mesh` and `all` extras, with `imagecodecs`).

---

## [0.9.1] - 2026-12-27

### Added

- `sfmsh --html`: OpenStreetMap below the cells, following zoom and drag, with a switch for the map and a slider for the opacity of the cells. The map is reprojected to the model's coordinates (`epsg` in `sfincs.inp`; a geographic grid without one is taken as WGS 84), so the grid itself is not distorted. It needs `pyproj` when the report is written (now in the `mesh` and `all` extras) and a connection when it is viewed (map tiles from OpenFreeMap, drawn with MapLibre); without them, or without an EPSG code, the report is as before and says why.

---

## [0.9.0] - 2026-12-27

### Added

- `sfmsh`: a **Mean bed level** layer from the subgrid tables (the cell's average ground level, `z_zmax - z_volmax / cell area`), between the lowest and the highest subgrid level, in the window, `--info`, `--html` and `--map`; the subgrid file and its number of levels are listed with the grid facts. On a geographic grid the layer is left out with a warning, and subgrid files without `z_volmax` do not get it.
- `sfmsh --html`: the pictures can be zoomed and dragged about: Ctrl + mouse wheel (or plain wheel once zoomed in) zooms around the pointer, double click zooms in and Shift + double click out, two fingers pinch on a touch screen, and buttons on each picture zoom in, zoom out, show all and go full screen. The resolution follows the zoom (up to 200x): the browser draws the visible cells, lines and points again for each view, with cell outlines once the cells are large enough. The report carries the grid for this, which makes it about a third larger; a browser too old for it only enlarges the picture. The other grid viewers can switch this on with `Viewer(..., zoom=True)`.

---

## [0.8.0] - 2026-12-27

### Added

- `sfmsh`: grid of a SFINCS model (`sfincs.inp`, or a quadtree `.nc` alone) - regular (binary or ASCII) and quadtree grids, rotated or not; cells by mask, bed level, subgrid levels, Manning, infiltration, boundary points, discharges, observation points, cross-sections, thin dams, weirs and drainage structures. Opens the interactive window of the other mesh viewers; `--info` prints instead, and `--html` writes a report with pictures. Install with `pip install "modelvue[mesh]"`.
- `sfmsh --map` writes a self-contained, zoomable browser map of every cell.

### Changed

- Grid viewers (`d3d4msh`, `dfm12msh`, `dfm23msh`, `sfmsh`): the table of values per cell leaves out the *Best*, *Advised* and *Cells above* columns when no value has them, and values that a reader brings along are listed with their unit.

---

## [0.7.0] - 2026-12-27

### Added

- `d3d4msh`: grid of a Delft3D 4 (Delft3D-FLOW) model (`.mdf`, or a `.grd` alone) - bed level, open boundaries, dry points, thin dams, observation points, cross sections, discharges, and grid quality (orthogonality, M- / N-smoothness, aspect ratio).
- `dfm12msh`: grid of a Delft3D FM 1D2D model (`.mdu`, `.dsproj`, `_net.nc`) - 2D cells, 1D network, 1D2D links, structures and cross sections on branches, boundaries, laterals, and grid quality.
- `dfm23msh`: grid of a Delft3D FM 2D / 3D model - 2D cells, boundaries, structures, thin dams, fixed weirs, dry areas, observation points, layers (listed) and grid quality.
- All three open the interactive window of `ansmsh`; `--info` prints instead, and `--html` writes a report with pictures. Install with `pip install "modelvue[mesh]"`.
- `modelvue` detects Delft3D 4 models (`.mdf`), RGFGRID grids (`.grd`) and Delft3D FM net files (`_net.nc`); a grid file next to a model is taken as an input of that model.

---

## [0.6.0] - 2026-12-27

### Added

- `ansmsh`: meshes of ANSYS Fluent (`.msh`, `.cas`, also `.gz` / `.h5`) and Workbench Mechanical (`ds.dat`, `.cdb`, `.inp`) - counts, shapes, size, zones or bodies, supports, loads, contacts, named selections and quality; opens an interactive 3D window; `--info` prints instead, and `--html` writes a report with pictures of the mesh. Needs numpy; the window needs `pip install "modelvue[ansmsh]"`.
- `modelvue` detects Fluent meshes, Workbench projects (`.wbpj`) and ANSYS input files; a mesh file next to another model is taken as an input of that model.
- The `all` extra also installs the packages of the mesh window (pyvista, pyvistaqt, PySide6, qtpy).

---

## [0.5.0] - 2026-12-26

### Added

- `sfvue`: configuration of a SFINCS model - grid, mask and per-cell inputs, times, processes, boundaries and forcing (incl. gridded NetCDF rainfall), observation points and structures, map / his results (bed level, maximum depth, rainfall maps, water levels, discharges) and the run log; HTML report with raster maps of the regular grid.
- `modelvue` detects SFINCS models (`sfincs.inp`, or any `.inp` with SFINCS keys and no `[SECTIONS]`); SWMM and EPANET `.inp` files are detected as before. NetCDF-4 inputs and results need netCDF4.
- `svg_lines(..., legend=False)` leaves out the in-chart legend.

---

## [0.4.0] - 2026-12-04

### Added

- `ofvue`: configuration of an OpenFOAM case, with the distribution it was made with
  (OpenFOAM.org or OpenFOAM.com), its version and the evidence; controlDict, physical
  properties, schemes and solvers, mesh (polyMesh, blockMesh with a drawing,
  PDRblockMesh, snappyHexMesh), initial and boundary conditions, written times with
  field statistics and 2D field maps, logs (residuals, Courant number) and
  postProcessing data. ASCII, binary and .gz files; standard library only
- `modelvue` detects OpenFOAM cases (`system/controlDict`, `.foam`)

---

## [0.3.0] - 2026-12-03

### Added

- `f3dvue`: configuration of a FLOW-3D simulation - the `prepin.<name>` namelists
  (physics, fluids, mesh blocks, mesh boundary conditions, geometry components with
  STL extent, fluid regions, baffles, output and numerical options), a side view of
  the domain in the HTML report, and for a run simulation the report, short-print
  history (time step, fluid volume, volume error), solver timing and options and the
  catalogue of the `flsgrf` result file. Standard library only
- `modelvue` detects FLOW-3D simulations (`prepin.<name>`, `.Flow3dProj`)

---

## [0.2.1] - 2026-11-26

### Added

- All HTML reports have a light / dark theme switch in the header. Reports open in the
  light theme; a switch to dark is remembered by the browser for every modelvue report

---

## [0.2.0] - 2026-11-26

### Added

- `rasvue`: configuration of a HEC-RAS project - geometry (reaches, cross sections,
  bridges, culverts, inline / lateral structures, junctions, storage areas, 2D flow
  areas, SA/2D connections, BC lines, break lines, pump stations), steady and unsteady
  flow, plans, RAS Mapper, computation messages; map, longitudinal profiles and cross
  section plots in the HTML report; checks of bank stations, Manning's n and station
  order. Standard library only; with h5py also the geometry HDF (2D mesh statistics)
  and the plan HDF (results summary)
- `hmsvue`: configuration of a HEC-HMS project - basin models (element network and
  methods, schematic with the basin's GIS layers), meteorologic models, control
  specifications, runs with their results (peak flow, volumes, observed-flow
  statistics) and logs, gages, paired data and grids; network and reference checks
- `modelvue` detects HEC-RAS (`.prj` starting with `Proj Title=`, `.rasmap`) and
  HEC-HMS (`.hms`, `.basin`, `.met`, `.control`) projects; folder search now goes
  5 levels deep
- `hdf` extra (`pip install modelvue[hdf]`) for h5py

---

## [0.1.0] - 2026-11-26

### Added

- Initial release of `modelvue`, built from the prototype scripts
- `dfmvue`: configuration of a Delft3D FM / D-HYDRO 1D2D model (MDU, UGRID network,
  cross sections, roughness, structures, forcing, .dia / map / his output)
- `dfmvue23`: configuration of a Delft3D FM 2D/3D model, incl. sediment /
  morphology and a coupled D-Waves (SWAN) model
- `epanetvue`: configuration of an EPANET 2.x model, with network checks and the
  .rpt / binary .out results
- `swmmvue`: configuration of an EPA SWMM 5 model, with network checks and the
  .rpt / binary .out results
- `flovue`: configuration of a MODFLOW 6 / 2005 / NWT / USG, MT3D or SEAWAT model,
  read with FloPy
- `xbvue`: configuration of an XBeach model or OET `.config` case set
- Every tool prints to the terminal, or writes a self-contained HTML report
  (`--html`) and a JSON dump (`--json`)
- `modelvue` command: detects the model type from a file or folder and runs the
  matching tool; `modelvue detect PATH` only reports the type
- `modelvue-info` command: lists the tools and their usage
- Python API: `modelvue.load()`, `modelvue.show()`, `modelvue.report()`
- GitHub Actions workflow for publishing to PyPI and TestPyPI

### Fixed

- `dfmvue23`: no longer crashes on an MDU without `Idensform`, `ICdtyp` or
  `TimeStepType` (these were unhandled in the prototype script)
