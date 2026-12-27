#!/usr/bin/env python
"""
SFMSH - show the grid of a SFINCS model.

    sfmsh                          window listing the models of this folder
    sfmsh folder                   the same for another folder
    sfmsh model/sfincs.inp         window on one model
    sfmsh sfincs.nc                a quadtree grid without its model
    sfmsh --info [PATH]            print size, mask, levels and cell values, no window
    sfmsh model --html             HTML report with pictures of the grid, no window
    sfmsh model --map              zoomable map of every cell in the browser, no window
    sfmsh model --bathy bathy.tif  this bathymetry below the cells; also with --html and --map

Reads sfincs.inp and the files it names: active cells and mask (binary or ASCII) of a regular grid, or a quadtree grid
(qtrfile), rotated or not; bed level, subgrid levels (lowest, mean, highest), Manning and infiltration per cell; boundary points, discharge points,
observation points, cross-sections, thin dams, weirs and drainage structures. The model does not need to have been run and is
never changed. Needs numpy, and netCDF4 for NetCDF-4 files; the window needs pyvista, pyvistaqt and PySide6.

Cells carry the (m,n) numbers of SFINCS, counted from 1; on a quadtree grid they count per refinement level, level 1 being the
coarsest. Inactive cells (mask 0) are left out.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ._gridmesh import BED, SIZE, Feature, GridMesh, MeshError, polylines
from ._gridvue import Viewer
from ._netcdf import open_nc
from ._report import find_ci, g, read_text
from .ansmsh.scenes import CELL_COLORS
from .sfvue import CELL_FILES, grid_info, looks_sfincs, parse_inp, read_drn, read_polylines, read_xy

__all__ = ["build_config", "show", "render_html", "write_html", "render_map", "main", "view", "read_mesh", "open_scene", "MeshError"]

TOP, MEAN, RANGE = "Highest bed level", "Mean bed level", "Bed level range"
#: mask value -> (name, type, colour)
MASK = {1: ("Active cells", "mask 1", CELL_COLORS[0]), 2: ("Water level boundary cells", "mask 2", "#eb6834"),
        3: ("Outflow boundary cells", "mask 3", "#2a78d6"), 4: ("Wave maker cells", "mask 4", "#eda100"),
        5: ("Downstream boundary cells", "mask 5", "#1baf7a"), 6: ("Neumann boundary cells", "mask 6", "#e87ba4")}
#: file key, NetCDF alternative, group, name, type, kind, colour
ON_MAP = [("bndfile", "netbndbzsbzifile", "Open boundaries", "Water level boundary points", "point", "#eb6834"),
          ("srcfile", "netsrcdisfile", "Sources", "Discharge points", "point", "#2a78d6"),
          ("drnfile", None, "Structures", "Drainage structures", "line", "#8a5a2b"),
          ("thdfile", None, "Structures", "Thin dams", "line", "#eda100"),
          ("weirfile", None, "Structures", "Weirs", "line", "#e34948"),
          ("crsfile", None, "Observation", "Cross-sections", "line", "#1baf7a"),
          ("obsfile", None, "Observation", "Observation points", "point", "#4a3aa7")]
UNREADABLE = (OSError, EOFError, ValueError, KeyError, IndexError)


def _given(params, key):
    v = params.get(key, "").strip().strip("'\"")
    return v if v.lower() != "none" else ""


def _numbers(nc, name):
    """A NetCDF variable as a flat array; not a number where it is missing."""
    v = np.array(nc.read(name), float)
    fill = nc.att(name, "_FillValue")
    v[(v <= -9999) | (v == fill if fill is not None else False)] = np.nan
    return v


# --------------------------------------------------------------------------- #
class Grid(GridMesh):
    """Active cells of a regular (one level) or quadtree grid. ``level``, ``n`` and ``m`` count from 0."""

    def __init__(self, path, title, level, n, m, mask, *, x0, y0, dx, dy, rotation=0.0, nmax, mmax, levels=1, spherical=False):
        self.keep = mask > 0                                    # cells of the files that are part of the grid
        level, n, m, mask = (np.asarray(v)[self.keep].astype(np.int64) for v in (level, n, m, mask))
        if not len(mask):
            raise MeshError("the grid has no active cells")
        self.level, self.cell_n, self.cell_m, self.mask = level, n + 1, m + 1, mask
        self.x0, self.y0, self.dx, self.dy, self.rotation = x0, y0, dx, dy, rotation
        self.nmax, self.mmax, self.levels = nmax, mmax, levels
        fine = 2 ** (levels - 1)                                # corners are counted in the smallest cells
        f = fine >> level
        wide = mmax * fine + 1
        s, w = n * f, m * f
        corner = [s * wide + w, s * wide + w + f, (s + f) * wide + w + f, (s + f) * wide + w]
        key = np.unique(np.concatenate(corner))
        # a side next to two smaller cells has their shared corner halfway: with it, neighbours share whole edges
        h = f // 2
        half = [s * wide + w + h, (s + h) * wide + w + f, (s + f) * wide + w + h, (s + h) * wide + w]
        ring = np.stack([v for pair in zip(corner, half) for v in pair], axis=1)
        at = np.minimum(np.searchsorted(key, ring), len(key) - 1)
        used = key[at] == ring
        used[:, 1::2] &= (h > 0)[:, None]
        self._turn = np.cos(np.radians(rotation)), np.sin(np.radians(rotation))
        xy = self._map(key % wide / fine, key // wide / fine)
        super().__init__(path, title, "SFINCS", xy, np.r_[0, np.cumsum(used.sum(1))], at[used])
        self.spherical = spherical
        self.zones, self.zone_colors = [], []
        for i, k in enumerate(np.unique(mask)):
            name, kind, color = MASK.get(int(k), (f"Cells with mask {k}", f"mask {k}", CELL_COLORS[1]))
            self.zones.append((name, kind))
            self.zone_colors.append(color)
            self.cell_zone[mask == k] = i
        self.on_map = []                                        # (key, name, kind, colour, [(label, vertices)])
        self.epsg = None
        area = (dx * dy / 4.0 ** level).sum()
        self.facts = [("Grid", "regular" if levels == 1 else f"quadtree, {levels} levels"),
                      ("Grid size", f"{mmax} x {nmax} (mmax x nmax)"),
                      ("Cell size", ", ".join(self._cell(k) for k in range(levels))),
                      ("Origin (x0, y0)", f"{x0:.10g}, {y0:.10g}"), ("Rotation", f"{g(rotation)}°"),
                      ("Active area", None if spherical else f"{area / 1e6:,.3f} km²"),
                      ("Faces between active cells", f"{int((self.edges[1][:, 1] >= 0).sum()):,}")]

    def _map(self, i, j):
        """Position (i, j) in cells of level 1 -> x, y."""
        c, s = self._turn
        return np.column_stack([self.x0 + i * self.dx * c - j * self.dy * s, self.y0 + i * self.dx * s + j * self.dy * c])

    def _cell(self, level):
        a, b = self.dx / 2 ** level, self.dy / 2 ** level
        return (g(a) if a == b else f"{g(a)} x {g(b)}") + ("°" if self.spherical else " m")

    def shape_counts(self):
        return {f"{self._cell(k)} cell": int(c) for k, c in enumerate(np.bincount(self.level, minlength=self.levels)) if c}

    def cell_name(self, c):
        return f"cell ({self.cell_m[c]},{self.cell_n[c]})" + (f" of level {self.level[c] + 1}" if self.levels > 1 else "")

    def cells_at(self, xy):
        """Row of the active cell at each point, or -1."""
        d = np.asarray(xy, float).reshape(-1, 2) - (self.x0, self.y0)
        c, s = self._turn
        u, v = (d[:, 0] * c + d[:, 1] * s) / self.dx, (d[:, 1] * c - d[:, 0] * s) / self.dy
        out = np.full(len(d), -1)
        wide = self.mmax * 2 ** (self.levels - 1)
        for k in range(self.levels):
            rows = np.flatnonzero(self.level == k)
            key = (self.cell_n[rows] - 1) * wide + self.cell_m[rows] - 1
            order = np.argsort(key)
            i, j = np.floor(u * 2 ** k), np.floor(v * 2 ** k)
            ok = (i >= 0) & (j >= 0) & (i < self.mmax * 2 ** k) & (j < self.nmax * 2 ** k)
            for p in np.flatnonzero(ok) if len(rows) else ():
                want = int(j[p]) * wide + int(i[p])
                q = min(np.searchsorted(key, want, sorter=order), len(rows) - 1)
                if key[order[q]] == want:
                    out[p] = rows[order[q]]
        return out

    # ---- values per cell -------------------------------------------------
    @property
    def metrics(self):
        """Squares have no orthogonality or aspect ratio to judge: show what the model has in each cell."""
        return (*([BED] if self.bed is not None else []), *self.extra, SIZE)

    @property
    def pictures(self):
        return self.metrics

    def add(self, name, unit, values, source):
        """Values of every cell in the files; a wrong number of them is a warning."""
        values = np.asarray(values, float)
        if len(values) != len(self.keep):
            self.warnings.append(f"{source}: {len(values):,} values for {len(self.keep):,} cells, not used")
            return False
        values = np.where(values > -9999, values, np.nan)[self.keep]
        if np.isnan(values).all():
            self.warnings.append(f"{source}: no values in the active cells")
            return False
        if name == BED:
            self.bed = values
        else:
            self.extra[name] = values
            self.units[name] = unit
        return True


# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #
class _Files:
    """The files that sfincs.inp names, with a warning for those that are missing."""

    def __init__(self, folder, params):
        self.folder, self.params, self.warnings = folder, params, []

    def __call__(self, key, needed=False):
        name = _given(self.params, key)
        f = find_ci(self.folder, name) if name else None
        if f is not None and f.is_file():
            return f
        if needed:
            raise MeshError(f"{key} '{name}' not found" if name else f"sfincs.inp names no {key}")
        if name:
            self.warnings.append(f"{key} '{name}' not found")
        return None


def _quadtree(path, source, title, spherical=False):
    """-> (grid, bed level of each cell in the file or None)"""
    with open_nc(source) as nc:
        name = next((k for k in ("mask", "msk") if k in nc.vars), None)
        lost = [k for k in ("level", "n", "m") if k not in nc.vars] + [k for k in ("x0", "y0", "dx", "dy", "nmax", "mmax") if k not in nc.attrs]
        if lost or not name:
            raise MeshError(f"{source.name} is not a SFINCS quadtree grid (no {', '.join(lost or ['mask'])})")
        level, n, m, mask = (np.array(nc.read(k), np.int64) for k in ("level", "n", "m", name))
        a = {k: float(nc.attrs[k]) for k in ("x0", "y0", "dx", "dy")}
        levels = max(int(nc.attrs.get("nr_levels", 1)), int(level.max(initial=1)))
        grid = Grid(path, title, level - 1, n - 1, m - 1, mask, **a, rotation=float(nc.attrs.get("rotation", 0)),
                    nmax=int(nc.attrs["nmax"]), mmax=int(nc.attrs["mmax"]), levels=levels, spherical=spherical)
        return grid, _numbers(nc, "z") if "z" in nc.vars else None


def _regular(path, title, params, files):
    """-> (grid, reader of a per-cell file)"""
    gi = grid_info(params)
    if not all(gi[k] for k in ("mmax", "nmax", "dx", "dy")):
        raise MeshError("sfincs.inp gives no mmax, nmax, dx (or a qtrfile)")
    nmax, mmax = gi["nmax"], gi["mmax"]
    ascii_ = params.get("inputformat", "bin").lower().startswith("asc")
    mskfile = files("mskfile", needed=True)
    if ascii_:                                                  # a row of the file is a row of the grid, n = 1 first
        def values(f):
            v = np.array(read_text(f).split(), float)
            if len(v) != nmax * mmax:
                raise MeshError(f"{f.name}: {len(v):,} values, expected {mmax} x {nmax}")
            return v
        n, m = np.divmod(np.arange(nmax * mmax), mmax)
        mask = values(mskfile).astype(np.int64)
    else:
        def values(f):
            return np.fromfile(f, "<f4")
        indexfile = files("indexfile", needed=True)
        ind = np.fromfile(indexfile, "<i4")                     # the number of cells, then their numbers, along n first
        count = int(ind[0]) if len(ind) else 0
        ind = ind[1:count + 1] - 1
        size = mskfile.stat().st_size
        mask = np.fromfile(mskfile, "<i4" if count and size == 4 * count else "i1").astype(np.int64)
        if not count or len(ind) != count or len(mask) != count or ind.min() < 0 or ind.max() >= nmax * mmax:
            raise MeshError(f"{indexfile.name} and {mskfile.name} do not match each other or the {mmax} x {nmax} grid")
        m, n = np.divmod(ind, nmax)
    grid = Grid(path, title, np.zeros(len(n), np.int64), n, m, mask, spherical=gi["crsgeo"],
                **{k: gi[k] for k in ("x0", "y0", "dx", "dy", "rotation", "nmax", "mmax")})
    return grid, values


def _subgrid(grid, f):
    """Bed level range of each cell from the subgrid tables."""
    if f.suffix.lower() != ".nc":
        grid.warnings.append(f"{f.name}: only subgrid tables in NetCDF are read")
        return False
    try:
        with open_nc(f) as nc:
            low, high = _numbers(nc, "z_zmin"), _numbers(nc, "z_zmax")
            volume = _numbers(nc, "z_volmax") if "z_volmax" in nc.vars else None
            levels = nc.dim("levels")
    except UNREADABLE as e:
        grid.warnings.append(f"subgrid levels not read: {e}")
        return False
    if not grid.add(BED, "m", low, f.name):
        return False
    grid.bed_source = f"{f.name}, lowest level in the cell"
    grid.facts.append(("Subgrid tables", f.name + (f", {levels} levels" if levels else "")))
    _mean_level(grid, low, high, volume, f.name)
    if grid.add(TOP, "m", high, f.name):
        grid.add(RANGE, "m", high - low, f.name)
    return True


def _mean_level(grid, low, high, volume, source):
    """Mean ground level of each cell: filled to its highest level the cell holds z_volmax, so the ground lies on average
    z_volmax / area below that level."""
    if volume is None or len(volume) != len(grid.keep) or len(high) != len(grid.keep):
        return
    if grid.spherical:
        grid.warnings.append(f"{source}: no {MEAN.lower()} on a geographic grid (the cell areas are not in m²)")
        return
    area = grid.dx * grid.dy / 4.0 ** grid.level                # cells of the grid, level 0 the coarsest
    mean = np.full(len(grid.keep), np.nan)
    lo, hi = low[grid.keep], high[grid.keep]
    mean[grid.keep] = np.clip(hi - volume[grid.keep] / area, lo, hi)   # rounding in the tables may step just outside
    grid.add(MEAN, "m", mean, source)


def _infiltration(grid, f):
    """Every variable with one value per cell of a NetCDF infiltration file."""
    known = {k[:-4]: v for k, v in CELL_FILES.items()}
    try:
        with open_nc(f) as nc:
            for name in nc.vars:
                if nc.shape(name) == [len(grid.keep)]:
                    label, unit = known.get(name, (name, str(nc.att(name, "units", "") or "")))
                    grid.add(label, unit, _numbers(nc, name), f.name)
    except UNREADABLE as e:
        grid.warnings.append(f"infiltration not read: {e}")


def _items(key, f):
    """[(label, vertices)] of a point or line file."""
    if f.suffix.lower() == ".nc":
        with open_nc(f) as nc:
            return [(str(i + 1), [xy]) for i, xy in enumerate(zip(nc.read("x"), nc.read("y")))]
    if key == "drnfile":
        return [(str(i + 1), [d["sink"], d["source"]]) for i, d in enumerate(read_drn(f))]
    if key in ("bndfile", "srcfile", "obsfile"):
        return [(p["name"], [(p["x"], p["y"])]) for p in read_xy(f)]
    return [(p["name"], [q[:2] for q in p["points"] if len(q) > 1]) for p in read_polylines(f)]


def _features(grid, files):
    for key, other, group, name, kind, color in ON_MAP:
        f = files(key) or (files(other) if other else None)
        if f is None:
            continue
        try:
            items = [(label, xy) for label, xy in _items(key, f) if len(xy) >= (2 if kind == "line" else 1)]
        except UNREADABLE as e:
            grid.warnings.append(f"{f.name} not read: {e}")
            continue
        if not items:
            grid.warnings.append(f"{f.name} holds no {name.lower()}")
            continue
        grid.on_map.append((key, name, kind, color, items))
        labels = [label for label, _ in items]
        what = name[:-1].lower()
        if kind == "point":
            pts = np.array([xy[0] for _, xy in items], float)
            grid.features.append(Feature(group, name, what, points=pts, labels=labels, color=color))
            if key != "bndfile":                                # boundary points may lie outside
                lost = [labels[k] for k in np.flatnonzero(grid.cells_at(pts) < 0)]
                if lost:
                    grid.warnings.append(f"{name.lower()} outside the active cells: {', '.join(lost[:5])}" + (" ..." if len(lost) > 5 else ""))
        else:
            seg, item = polylines([xy for _, xy in items])
            grid.features.append(Feature(group, name, what, segments=seg, labels=labels, item=item, color=color))


def read_mesh(path) -> Grid:
    """The grid of a sfincs.inp (or its folder) with everything on it, or of a quadtree file (.nc)."""
    path = Path(path)
    if path.is_dir():
        path = path / "sfincs.inp"
    if path.suffix.lower() == ".nc":
        grid, z = _quadtree(path, path, path.name)
        if z is not None and grid.add(BED, "m", z, path.name):
            grid.bed_source = path.name
        return grid
    if not looks_sfincs(path):
        raise MeshError(f"{path.name} is not a SFINCS input file")
    params = parse_inp(read_text(path))
    params = {k: v.split("#")[0].split("!")[0].strip() for k, v in params.items()}
    files = _Files(path.parent, params)
    title = path.resolve().parent.name if path.stem.lower() == "sfincs" else path.stem
    if _given(params, "qtrfile"):
        source = files("qtrfile", needed=True)
        grid, z = _quadtree(path, source, title, bool(grid_info(params)["crsgeo"]))
        grid.facts.insert(1, ("Grid file", source.name))
    else:
        (grid, values), z = _regular(path, title, params, files), None
    grid.label = title                                          # every model has a sfincs.inp: the folder tells them apart
    grid.epsg = _given(params, "epsg") or None
    grid.facts.append(("EPSG", grid.epsg))

    f = files("sbgfile")
    done = f is not None and _subgrid(grid, f)                  # SFINCS uses the subgrid levels when it has them
    if not done and z is not None and grid.add(BED, "m", z, source.name):
        grid.bed_source = source.name
    if not _given(params, "qtrfile"):
        for key, (label, unit) in CELL_FILES.items():
            if key == "depfile" and done:
                continue
            f = files(key)
            if f is None:
                continue
            try:
                v = values(f)
            except (MeshError, ValueError, OSError) as e:
                grid.warnings.append(f"{key} not read: {e}")
                continue
            if grid.add(label, unit, v, f.name) and key == "depfile":
                grid.bed_source = f.name
    f = files("inffile")
    if f is not None:
        _infiltration(grid, f)
    _features(grid, files)
    grid.warnings += files.warnings
    return grid


def _pick(files):
    """sfincs.inp where there is one, otherwise every SFINCS input file."""
    inp = [f for f in files if f.suffix.lower() == ".inp" and looks_sfincs(f)]
    return [f for f in inp if f.name.lower() == "sfincs.inp"] or inp


def render_map(mesh, bathymetry=None) -> str:
    """Self-contained page with a zoomable map of every cell; bathymetry: from _gridvue.bathymetry_image()."""
    from ._sfmap import render
    fields = [("Lowest bed level in cell" if name == BED and TOP in mesh.extra else name, mesh.units.get(name, "m"), mesh.metric(name))
              for name in mesh.metrics if name != SIZE]
    grid = {"x0": mesh.x0, "y0": mesh.y0, "dx": mesh.dx, "dy": mesh.dy, "rot": mesh.rotation, "nmax": mesh.nmax, "mmax": mesh.mmax,
            "levels": mesh.levels, "epsg": mesh.epsg or "", "geo": mesh.spherical, "cells": mesh.n_cells,
            "uv": int((mesh.edges[1][:, 1] >= 0).sum())}
    return render(mesh.title, grid, mesh.level, mesh.cell_n - 1, mesh.cell_m - 1, mesh.mask, fields, mesh.on_map, bathymetry)


viewer = Viewer("sfmsh", "SFINCS grid", read_mesh, _pick, (".inp", ".nc"),
                "Show the grid of a SFINCS model.",
                f"sfincs.inp, a quadtree grid (.nc), or a folder holding several models (default: the current folder); {BED.lower()} is positive up",
                "With subgrid tables the bed level of a cell is its lowest pixel; the mean level (from the volume table), the highest "
                "pixel and the difference are listed too.",
                values_title="Cell values", render_map=render_map, zoom=True)
build_config, show, render_html, write_html = viewer.build_config, viewer.show, viewer.render_html, viewer.write_html
open_scene, view, main = viewer.open_scene, viewer.view, viewer.main

if __name__ == "__main__":
    main()
