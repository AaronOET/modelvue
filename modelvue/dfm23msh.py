#!/usr/bin/env python
"""
DFM23MSH - show the grid of a Delft3D FM 2D / 3D model.

    dfm23msh                     window listing the models of this folder
    dfm23msh folder              the same for another folder
    dfm23msh Project.dsproj      window on the model of a project
    dfm23msh FlowFM.mdu          window on one model
    dfm23msh FlowFM_net.nc       a net file without its model (also a _map.nc)
    dfm23msh --info [PATH]       print size, bed level, layers, boundaries and grid quality, no window
    dfm23msh FlowFM.mdu --html   HTML report with pictures of the grid, no window

Shows the 2D cells, open boundaries, structures, thin dams, fixed weirs, dry areas, observation points and cross sections.
A 3D model has this same grid in every layer: the number, type and thickness of its layers are listed, not drawn.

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
    return _dfmmesh.read_model(path, oned=False)


viewer = Viewer("dfm23msh", "Delft3D FM 2D/3D grid", read_mesh, _dfmmesh.pick, (".dsproj", ".mdu", ".nc"),
                "Show the grid of a Delft3D FM 2D / 3D model.",
                "model (.mdu), project (.dsproj), net file (_net.nc), or a folder holding several (default: the current folder)",
                _dfmmesh.QUALITY_NOTE)
build_config, show, render_html, write_html = viewer.build_config, viewer.show, viewer.render_html, viewer.write_html
open_scene, view, main = viewer.open_scene, viewer.view, viewer.main

if __name__ == "__main__":
    main()
