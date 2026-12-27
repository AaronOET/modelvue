#!/usr/bin/env python
"""
Command-line utility to display descriptions of modelvue functionality.
"""

import argparse
from textwrap import dedent

TOOL_DESCRIPTIONS = {
    'dfmvue': """
        Show the configuration of a Delft3D FM (D-Flow FM / D-HYDRO) 1D2D model.

        Reads the MDU and the files it points to: UGRID network/mesh (*_net.nc),
        branches, cross sections, roughness, storage nodes, structures, external
        forcing (.ext / .bc), polylines and initial fields. If the model has been
        run, also the .dia, map and his output. Standard library only.

        Examples:
            dfmvue FlowFM.mdu
            dfmvue project_folder              # finds the .mdu (incl. *.dsproj_data)
            dfmvue Project.dsproj --model FlowFM
            dfmvue FlowFM.mdu --all            # every MDU keyword
            dfmvue FlowFM.mdu --html           # HTML report, opens in the browser
            dfmvue FlowFM.mdu --json config.json
    """,
    'dfmvue23': """
        Show the configuration of a Delft3D FM 2D or 3D model.

        Reads the MDU, UGRID mesh, boundary conditions (time series, harmonic,
        astronomic, 3D profiles), thin dams, fixed weirs, observation points and
        cross sections, structures, initial fields, sediment / morphology, and a
        coupled D-Waves (SWAN) model. Option codes are decoded from the MDU's own
        comments. Summarises the .dia, map and his files when present.

        Examples:
            dfmvue23 FlowFM.mdu
            dfmvue23 project_folder --all
            dfmvue23 FlowFM.mdu --html report.html --no-browser
    """,
    'epanetvue': """
        Show the configuration of an EPANET 2.x water distribution model.

        Parses the .inp file, checks the network (references, connectivity,
        supply sources, valves, curves, patterns) and, if the model has been run,
        reads the .rpt and the binary .out file (pressures, velocities, tank
        levels, pump energy, water quality). Standard library only.

        Examples:
            epanetvue Net1.inp
            epanetvue folder                   # every .inp in the folder
            epanetvue Net1.inp --rpt run.rpt --out run.out
            epanetvue Net1.out                 # only a binary output file
            epanetvue Net1.inp --html
    """,
    'swmmvue': """
        Show the configuration of an EPA SWMM 5 model.

        Parses the .inp file section by section, checks the network and, if the
        model has been run, reads the .rpt (continuity errors, flooding,
        instability) and the binary .out file (peak values, time series,
        profiles). Standard library only.

        Examples:
            swmmvue model.inp
            swmmvue model.inp --all            # every row of every section
            swmmvue model.inp --rpt run.rpt --out run.out
            swmmvue model.inp --html
    """,
    'flovue': """
        Show the configuration of a MODFLOW model, read with FloPy.

        MODFLOW 6 simulations (every model in mfsim.nam) and classic name-file
        models: MODFLOW-2005, NWT, USG, MODFLOW-2000, MT3DMS / MT3D-USGS and
        SEAWAT. Shows grid, time discretisation, solver, every package, FloPy's
        model check, and the listing / head / budget files when present.
        Needs flopy and numpy (matplotlib for figures).

        Examples:
            flovue mfsim.nam
            flovue model.nam --version mfnwt
            flovue folder --model sagehen
            flovue mfsim.nam --no-check --html
    """,
    'xbvue': """
        Show the configuration of an XBeach model or case set.

        Reads params.txt, grid and bathymetry files, wave boundary files,
        water-level and vegetation files, and the Deltares OET test-bed .config
        file that lists several runs. Summarises xboutput.nc when present.

        Examples:
            xbvue params.txt
            xbvue case_folder
            xbvue Holland1976 --case Raai1085  # one case of a set
            xbvue Holland1976 --details        # full detail for every case
            xbvue case_folder --html
    """,
    'rasvue': """
        Show the configuration of a HEC-RAS project.

        Reads the project (.prj) and every file it lists: geometries (reaches,
        cross sections, bridges, culverts, inline / lateral structures,
        junctions, storage areas, 2D flow areas, connections, BC lines),
        steady flow, unsteady flow (boundary and initial conditions,
        hydrographs), plans (simulation window, intervals, solver settings)
        and RAS Mapper. Reports computation messages and volume accounting.
        Text files need only the standard library; with h5py also the 2D mesh
        (.gNN.hdf) and a results summary (.pNN.hdf).

        Examples:
            rasvue Muncie.prj
            rasvue project_folder              # every HEC-RAS project below
            rasvue examples --project Muncie   # one project of many
            rasvue Muncie.prj --all            # every plan, XS and boundary
            rasvue Muncie.prj --html
    """,
    'hmsvue': """
        Show the configuration of a HEC-HMS project.

        Reads the project (.hms) and its basin models (element network, loss /
        transform / baseflow / routing methods), meteorologic models, control
        specifications, simulation runs, gages, paired data and grids, and -
        for computed runs - the results (peak flow, volume, observed-flow
        statistics such as Nash-Sutcliffe) and the run logs.
        Standard library only (DSS files are listed, not read).

        Examples:
            hmsvue castro.hms
            hmsvue samples_folder              # every .hms below
            hmsvue castro.hms --all            # every element parameter
            hmsvue castro.hms --html
    """,
    'f3dvue': """
        Show the configuration of a FLOW-3D simulation.

        Reads the solver input (prepin.<name>): physics, fluids, mesh blocks,
        mesh boundary conditions, geometry components (STL files are read and
        drawn in a side view of the domain), fluid regions, baffles and output
        requests. For a simulation that has run, also the report, the
        short-print history (time step, fluid volume, volume error), solver
        timing and options, and the catalogue of the flsgrf result file
        (the binary results are not read). Standard library only.

        Examples:
            f3dvue prepin.Ogee_Weir_001
            f3dvue simulation_folder           # every prepin.* below
            f3dvue workspace --sim Ogee_Weir_001
            f3dvue prepin.Ogee_Weir_001 --all  # every namelist parameter
            f3dvue prepin.Ogee_Weir_001 --html
    """,
    'ofvue': """
        Show the configuration of an OpenFOAM case.

        Tells whether the case comes from OpenFOAM.org (Foundation, v4-13)
        or OpenFOAM.com (ESI, vYYMM) and lists the evidence. Reads
        controlDict, fvSchemes, fvSolution, decomposeParDict, the mesh
        dictionaries (blockMesh, PDRblockMesh, snappyHexMesh), constant/
        properties, constant/polyMesh, the initial and boundary conditions
        in 0/, written times (field statistics, 2D field maps), solver logs
        (residuals, Courant number) and postProcessing data.
        ASCII, binary and .gz files; standard library only.

        Examples:
            ofvue cavity                       # a case folder
            ofvue cavity/cavity.foam           # any file inside the case
            ofvue tutorials --case cavity      # one case of many below
            ofvue cavity --all                 # every dictionary entry
            ofvue cavity --html
    """,
    'sfvue': """
        Show the configuration of a SFINCS model.

        Reads sfincs.inp (grid, times, processes, numerics, output) and the
        files it names: active-cell index and mask, bed level and other
        per-cell grids, water level boundaries (bnd / bzs), discharges
        (src / dis), observation points, cross-sections, thin dams, weirs,
        drainage structures, uniform and gridded meteo, subgrid tables.
        Results from sfincs_map.nc (bed level, maximum depth, rainfall,
        infiltration maps) and sfincs_his.nc (water levels, discharges);
        the run log gives version, processes, progress and timing.
        NetCDF-4 files need netCDF4; everything else is standard library.

        Examples:
            sfvue model                        # a folder with sfincs.inp
            sfvue model/sfincs.inp
            sfvue runs --sim event01           # one model of many below
            sfvue model --all                  # every sfincs.inp key
            sfvue model --html
    """,
    'ansmsh': """
        View the meshes of ANSYS Fluent and Workbench (Mechanical) projects.

        Opens an interactive 3D window; --info prints the details instead.
        Reads Fluent meshes and cases (.msh, .cas, also .gz and .h5) and the
        meshes of Mechanical systems (ds.dat of a solved project; .cdb, .inp,
        .dat with NBLOCK / EBLOCK). Shows node and element counts, shapes,
        size, cell and face zones or bodies, supports, loads, contacts and
        named selections, and mesh quality; the HTML report adds pictures.
        ANSYS is not needed.
        Needs numpy (h5py for .h5 files); the window needs
        pip install "modelvue[ansmsh]".

        Examples:
            ansmsh                             # window on the current folder
            ansmsh project.wbpj
            ansmsh FFF.msh
            ansmsh --info FFF.msh              # print, no window
            ansmsh folder --mesh clamper --all # print some meshes in full
            ansmsh FFF.msh --html
    """,
    'd3d4msh': """
        View the grid of a Delft3D 4 (Delft3D-FLOW) model.

        Opens an interactive window; --info prints the details instead.
        Reads the .mdf and the files it names: curvilinear grid (.grd), depth
        (.dep), open boundaries, dry points, thin dams, observation points,
        cross sections and discharges; or a .grd alone. Shows the size, bed
        level and grid quality (orthogonality, M- and N-smoothness, aspect
        ratio); the HTML report adds pictures. Cells have their (M,N) numbers.
        Needs numpy; the window needs pip install "modelvue[mesh]".

        Examples:
            d3d4msh                            # window on the current folder
            d3d4msh 001.mdf
            d3d4msh --info 001.mdf             # print, no window
            d3d4msh 001.mdf --html
    """,
    'dfm12msh': """
        View the grid of a Delft3D FM 1D2D model.

        Opens an interactive window; --info prints the details instead.
        Reads the .mdu and its net file (UGRID, or written before UGRID): 2D
        cells, 1D network and calculation points, 1D2D links, structures,
        cross sections, laterals, open boundaries, thin dams, fixed weirs and
        observation points; or a net file alone. Shows bed level and grid
        quality (orthogonality, smoothness, aspect ratio).
        Needs numpy (netCDF4 for NetCDF-4 files); the window needs
        pip install "modelvue[mesh]".

        Examples:
            dfm12msh project_folder
            dfm12msh Project.dsproj
            dfm12msh --info FlowFM.mdu         # print, no window
            dfm12msh FlowFM_net.nc --html
    """,
    'dfm23msh': """
        View the grid of a Delft3D FM 2D or 3D model.

        Opens an interactive window; --info prints the details instead.
        Reads the .mdu and its net file (UGRID, or written before UGRID): 2D
        cells, open boundaries, structures, thin dams, fixed weirs, dry areas,
        observation points and cross sections; or a net file alone. Shows bed
        level and grid quality. The layers of a 3D model are listed, not drawn.
        Needs numpy (netCDF4 for NetCDF-4 files); the window needs
        pip install "modelvue[mesh]".

        Examples:
            dfm23msh project_folder
            dfm23msh Project.dsproj
            dfm23msh --info FlowFM.mdu --all   # with the quality distribution
            dfm23msh FlowFM.mdu --html
    """,
    'sfmsh': """
        View the grid of a SFINCS model.

        Opens an interactive window; --info prints the details instead.
        Reads sfincs.inp and the files it names: regular grid (index and mask,
        binary or ASCII) or quadtree grid (qtrfile), rotated or not; bed level,
        subgrid levels, Manning and infiltration per cell; boundary points,
        discharge points, observation points, cross-sections, thin dams, weirs
        and drainage structures; or a quadtree file alone. Cells have their
        (m,n) numbers. The model does not need to have been run.
        --map writes a zoomable browser map of every cell, for sharing.
        Needs numpy (netCDF4 for NetCDF-4 files); the window needs
        pip install "modelvue[mesh]".

        Examples:
            sfmsh                              # window on the current folder
            sfmsh model/sfincs.inp
            sfmsh --info model                 # print, no window
            sfmsh model --html                 # report with pictures
            sfmsh model --map                  # zoomable map in the browser
    """,
}

GENERAL = """
    modelvue picks the right tool for you:

        modelvue PATH [options]            detect the model type and run its tool
        modelvue detect PATH               only print which tool would read PATH
        modelvue TOOL PATH [options]       run one tool (same as calling TOOL directly)

    Common options: --html [FILE], --no-browser, --json FILE.
"""


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog='modelvue-info',
        description='Display descriptions of modelvue commands',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        'tool',
        nargs='?',
        choices=list(TOOL_DESCRIPTIONS.keys()),
        help='Tool name to describe (omit to list all tools)',
    )
    args = parser.parse_args(argv)

    if args.tool:
        print(f"\n--- {args.tool} ---")
        print(dedent(TOOL_DESCRIPTIONS[args.tool]))
    else:
        print("\nMODELVUE — model configuration viewers\n")
        for tool, desc in TOOL_DESCRIPTIONS.items():
            first_line = dedent(desc).strip().splitlines()[0]
            print(f"  {tool:<14} {first_line}")
        print(dedent(GENERAL))
        print("Run 'modelvue-info <tool>' for details on a specific command.")


if __name__ == "__main__":
    main()
