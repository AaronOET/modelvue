#!/usr/bin/env python
"""
DFM12MSH - show the grid of a Delft3D FM 1D2D model.

    dfm12msh                     window listing the models of this folder
    dfm12msh folder              the same for another folder
    dfm12msh Project.dsproj      window on the model of a project
    dfm12msh FlowFM.mdu          window on one model
    dfm12msh FlowFM_net.nc       a net file without its model (also a _map.nc)
    dfm12msh --info [PATH]       print size, bed level, network, links and grid quality, no window
    dfm12msh FlowFM.mdu --html   HTML report with pictures of the grid, no window

Shows the 2D cells, the 1D network with its calculation points, the 1D2D links, structures and cross sections on branches,
open boundaries, laterals, thin dams, fixed weirs and observation points. A model may have only a 1D or only a 2D part.

Reads UGRID net files and those written before UGRID (NetNode_x ...). Delft3D FM is not needed and models are never changed.
Needs numpy (netCDF4 for NetCDF-4 files); the window needs pyvista, pyvistaqt and PySide6.
"""
from __future__ import annotations

from . import _dfmmesh
from ._gridmesh import MeshError
from ._gridvue import Viewer

__all__ = ["build_config", "show", "render_html", "write_html", "main", "view", "read_mesh", "open_scene", "MeshError"]


def read_mesh(path):
    """The grid of an .mdu (with everything on it) or of a net / map file."""
    return _dfmmesh.read_model(path, oned=True)


viewer = Viewer("dfm12msh", "Delft3D FM 1D2D grid", read_mesh, _dfmmesh.pick, (".dsproj", ".mdu", ".nc"),
                "Show the grid of a Delft3D FM 1D2D model.",
                "model (.mdu), project (.dsproj), net file (_net.nc), or a folder holding several (default: the current folder)",
                _dfmmesh.QUALITY_NOTE)
build_config, show, render_html, write_html = viewer.build_config, viewer.show, viewer.render_html, viewer.write_html
open_scene, view, main = viewer.open_scene, viewer.view, viewer.main

if __name__ == "__main__":
    main()
