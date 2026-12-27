#!/usr/bin/env python
"""
D3D4MSH - show the grid of a Delft3D 4 (Delft3D-FLOW) model.

    d3d4msh                        window listing the models of this folder
    d3d4msh folder                 the same for another folder
    d3d4msh 001.mdf                window on one model
    d3d4msh 001.grd                a grid without its model
    d3d4msh --info [PATH]          print size, bed level, boundaries and grid quality, no window
    d3d4msh 001.mdf --html         HTML report with pictures of the grid, no window

Reads the .mdf and the files it names: curvilinear grid (.grd), depth (.dep), open boundaries (.bnd), dry points (.dry),
thin dams (.thd), observation points (.obs), cross sections (.crs) and discharges (.src). Delft3D is not needed and models
are never changed. Needs numpy; the window needs pyvista, pyvistaqt and PySide6.

Cells carry the (M,N) numbers of Delft3D-FLOW: cell (m,n) lies between the grid lines m-1 and m, and n-1 and n. Cells are
active where their four corners exist; the grid enclosure is not read.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from ._gridmesh import ASPECT, BED, ORTHO, SMOOTH_M, SMOOTH_N, Feature, GridMesh, MeshError, M_PER_DEG
from ._gridvue import Viewer
from ._report import find_ci, num, read_text

__all__ = ["build_config", "show", "render_html", "write_html", "main", "view", "read_mesh", "open_scene", "MeshError"]

BND_TYPE = {"Z": "water level", "C": "velocity", "Q": "discharge per cell", "T": "total discharge", "R": "Riemann", "N": "Neumann"}
BND_DATA = {"A": "astronomic", "H": "harmonic", "Q": "QH relation", "T": "time series"}
DPSOPT = {"MAX": "deepest corner", "MIN": "shallowest corner", "MEAN": "mean of the corners", "DP": "given at cell centres"}


# --------------------------------------------------------------------------- #
# Files
# --------------------------------------------------------------------------- #
def read_mdf(path) -> dict:
    """Keyword (lower case) -> value; text loses its # marks, continued lines are joined."""
    out, last = {}, None
    for line in read_text(Path(path)).splitlines():
        m = re.match(r"\s*([A-Za-z][\w-]*)\s*=(.*)$", line)
        if m:
            last, v = m[1].lower(), m[2].strip()
            if last == "commnt":
                last = None
                continue
        elif last and line.strip():
            v = f"{out[last]} {line.strip()}"
        else:
            continue
        t = re.match(r"#(.*?)#", v)
        out[last] = t[1].strip() if t else v
    return out


def read_grd(path):
    """-> (X, Y, valid, coordinate system); X[n, m] with n, m counted from 0."""
    text = read_text(Path(path))
    lines = text.splitlines()
    missing, system, k = 0.0, "Cartesian", 0
    while k < len(lines) and (not lines[k].strip() or lines[k].lstrip().startswith("*") or ("=" in lines[k] and "ETA" not in lines[k].upper())):
        key, _, v = lines[k].partition("=")
        if "missing value" in key.lower():
            missing = num(v, 0.0)
        elif "coordinate system" in key.lower():
            system = v.strip()
        k += 1
    try:
        if lines[k].split()[0].lower() in ("spherical", "cartesian"):       # older files give it on a line of its own
            system, k = lines[k].split()[0].capitalize(), k + 1
        mc, nc = (int(v) for v in lines[k].split()[:2])
        body = re.sub(r"ETA\s*=\s*\d+", " ", "\n".join(lines[k + 2:]), flags=re.I)
        v = np.array(body.replace("D", "E").replace("d", "e").split(), float)
        if min(mc, nc) < 2 or len(v) < 2 * mc * nc:
            raise ValueError(f"{len(v):,} coordinates for {mc} x {nc} points")
    except (IndexError, ValueError) as e:
        raise MeshError(f"{Path(path).name} is not a Delft3D grid file: {e}") from None
    x, y = v[:mc * nc].reshape(nc, mc), v[mc * nc:2 * mc * nc].reshape(nc, mc)
    gone = np.isclose(x, missing) & np.isclose(y, missing)
    return x, y, ~gone, system


def read_dep(path, nc, mc):
    """Depths (positive down) at [n, m] counted from 0; nan where missing.  The file has one row and column more than the grid."""
    try:
        v = np.array(read_text(Path(path)).replace("D", "E").split(), float)
    except ValueError as e:
        raise MeshError(f"{Path(path).name}: {e}") from None
    v[np.isclose(v, -999)] = np.nan
    if len(v) == (nc + 1) * (mc + 1):
        return v.reshape(nc + 1, mc + 1)
    if len(v) == nc * mc:
        out = np.full((nc + 1, mc + 1), np.nan)
        out[:nc, :mc] = v.reshape(nc, mc)
        return out
    raise MeshError(f"{Path(path).name} has {len(v):,} values, expected {(nc + 1) * (mc + 1):,}")


def _index_lines(path, names, n_int):
    """Rows of a file with a name in columns 1-20 (or without names) followed by whole numbers -> [(name, ints, rest)]."""
    out = []
    for line in read_text(path).splitlines():
        if not line.strip() or line.lstrip().startswith("*"):
            continue
        name, rest = (line[:20].strip(), line[20:]) if names else ("", line)
        words = rest.split()
        k = next((i for i, w in enumerate(words) if re.fullmatch(r"[+-]?\d+", w)), len(words))
        try:
            out.append((name, [int(w) for w in words[k:k + n_int]], words[:k] + words[k + n_int:]))
        except ValueError:
            continue
    return [r for r in out if len(r[1]) == n_int]


def _along(m1, n1, m2, n2):
    """Index pairs on a straight or diagonal line, ends included."""
    k = max(abs(m2 - m1), abs(n2 - n1))
    return [(round(m1 + (m2 - m1) * i / max(k, 1)), round(n1 + (n2 - n1) * i / max(k, 1))) for i in range(k + 1)]


# --------------------------------------------------------------------------- #
class Grid(GridMesh):
    """A curvilinear grid; ``number[n, m]`` is the row of cell (m, n), or -1."""

    def __init__(self, path, title, x, y, valid, system):
        self.nc, self.mc = x.shape
        ok = valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, 1:] & valid[1:, :-1]
        n, m = np.nonzero(ok)
        self.cell_n, self.cell_m = n + 2, m + 2                 # the numbers Delft3D-FLOW uses
        node = np.arange(x.size).reshape(x.shape)
        corners = np.column_stack([node[n, m], node[n, m + 1], node[n + 1, m + 1], node[n + 1, m]])
        super().__init__(path, title, "Delft3D 4", np.column_stack([x.ravel(), y.ravel()]), np.arange(len(n) + 1) * 4, corners.ravel())
        self.x, self.y = x, y
        self.n_points = int(valid.sum())
        self.number = np.full((self.nc + 2, self.mc + 2), -1)
        self.number[self.cell_n, self.cell_m] = np.arange(len(n))
        self.spherical = system.lower().startswith("sph")
        self.guide = {ORTHO: 0.02, SMOOTH_M: 1.2, SMOOTH_N: 1.2}
        self._curvilinear()
        self.facts += [("Grid points", f"{self.mc} x {self.nc} (M x N)"), ("MNKmax", None), ("Coordinates", system)]

    def cell_name(self, c):
        return f"cell ({self.cell_m[c]},{self.cell_n[c]})"

    def active(self, m, n):
        return 0 <= n < self.number.shape[0] and 0 <= m < self.number.shape[1] and self.number[n, m] >= 0

    def side(self, m, n, which):
        """Segment on one side of cell (m, n): E and N are its u- and v-velocity points."""
        a, b = {"E": ((m, n - 1), (m, n)), "W": ((m - 1, n - 1), (m - 1, n)),
                "N": ((m - 1, n), (m, n)), "S": ((m - 1, n - 1), (m, n - 1))}[which]
        for i, j in (a, b):
            if not (1 <= i <= self.mc and 1 <= j <= self.nc):
                return None
        return [[self.x[j - 1, i - 1], self.y[j - 1, i - 1]] for i, j in (a, b)]

    def _curvilinear(self):
        """Quality of a curvilinear grid as RGFGRID shows it: per direction, and angles at the cell centres."""
        x, y = self.x, self.y
        kx = M_PER_DEG * np.cos(np.radians(y)) if self.spherical else np.ones_like(x)
        ky = M_PER_DEG if self.spherical else 1.0
        n, m = self.cell_n - 2, self.cell_m - 2

        def vec(a, b):                      # corner offsets (dn, dm) of a cell
            k = kx[n, m]
            return np.column_stack([(x[n + b[0], m + b[1]] - x[n + a[0], m + a[1]]) * k, (y[n + b[0], m + b[1]] - y[n + a[0], m + a[1]]) * ky])
        south, north, west, east = vec((0, 0), (0, 1)), vec((1, 0), (1, 1)), vec((0, 0), (1, 0)), vec((0, 1), (1, 1))
        along_m, along_n = (south + north) / 2, (west + east) / 2           # through the middles of opposite sides
        dm, dn = np.linalg.norm(along_m, axis=1), np.linalg.norm(along_n, axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            self.extra[ORTHO] = np.abs((along_m * along_n).sum(1)) / (dm * dn)
            self.extra[ASPECT] = np.maximum(dm / dn, dn / dm)
        self.dm, self.dn = dm, dn
        for name, size, (sn, sm) in ((SMOOTH_M, dm, (0, 1)), (SMOOTH_N, dn, (1, 0))):
            best = np.ones(self.n_cells)
            for s in (-1, 1):
                other = self.number[self.cell_n + s * sn, self.cell_m + s * sm]
                has = other >= 0
                with np.errstate(divide="ignore", invalid="ignore"):
                    r = size[has] / size[other[has]]
                    best[has] = np.fmax(best[has], np.maximum(r, 1 / r))
            self.extra[name] = best


def _bed(grid, dep, how):
    n, m = grid.cell_n - 1, grid.cell_m - 1                 # position of the corner (m, n) in the depth array
    if how == "DP":
        return -dep[n, m]
    d = np.stack([dep[n, m], dep[n, m - 1], dep[n - 1, m], dep[n - 1, m - 1]])
    with np.errstate(invalid="ignore"):
        return -{"MIN": d.min(0), "MEAN": d.mean(0)}.get(how, d.max(0))


def _features(grid, mdf, folder):
    """Boundaries, dams, points ... named in the mdf."""
    out, warn = [], grid.warnings

    def load(key, names, n_int):
        name = mdf.get(key)
        if not name:
            return []
        f = find_ci(folder, name)
        if f is None:
            warn.append(f"{key.capitalize()} '{name}' not found")
            return []
        return _index_lines(f, names, n_int)

    for name, (m1, n1, m2, n2), rest in load("filbnd", True, 4):
        seg = []
        want = "EW" if m1 == m2 and n1 != n2 else "NS" if n1 == n2 and m1 != m2 else "EWNS"
        step = {"E": (1, 0), "W": (-1, 0), "N": (0, 1), "S": (0, -1)}
        for m, n in _along(m1, n1, m2, n2):                  # the boundary cell is just outside the active grid
            if not grid.active(m, n):
                side = next((s for s in want if grid.active(m + step[s][0], n + step[s][1])), None)
                s = side and grid.side(m, n, side)
                if s is None and side:                       # the side seen from the active neighbour
                    s = grid.side(m + step[side][0], n + step[side][1], {"E": "W", "W": "E", "N": "S", "S": "N"}[side])
                if s:
                    seg.append(s)
        kind = BND_TYPE.get((rest + [""])[0].upper(), (rest + [""])[0])
        data = BND_DATA.get(rest[1].upper(), "") if len(rest) > 1 else ""
        if not seg:
            warn.append(f"open boundary '{name}' ({m1},{n1}) - ({m2},{n2}) is not at the edge of the active grid")
            continue
        out.append(Feature("Open boundaries", name or f"({m1},{n1})", ", ".join(v for v in (kind, data) if v), segments=seg, labels=[name],
                           item=np.zeros(len(seg), np.int64), count=len(seg), tip=f"({m1},{n1}) to ({m2},{n2})"))

    dry = set()
    for _, (m1, n1, m2, n2), _ in load("fildry", False, 4):
        dry.update(_along(m1, n1, m2, n2))
    rows = [grid.number[n, m] for m, n in dry if grid.active(m, n)]
    if rows:
        grid.zones = [("Grid cells", "active"), ("Dry points", "dry")]
        grid.cell_zone[rows] = 1

    seg, labels = [], []
    for _, (m1, n1, m2, n2), rest in load("filtd", False, 4):
        d = (rest + ["U"])[0].upper()
        for m, n in _along(m1, n1, m2, n2):
            s = grid.side(m, n, "E" if d == "U" else "N")
            if s:
                seg.append(s)
                labels.append(f"({m},{n}) {d}")
    if seg:
        out.append(Feature("Dams and structures", "Thin dams", "thin dam", segments=seg, labels=labels))

    seg, labels, item = [], [], []
    for name, (m1, n1, m2, n2), _ in load("filcrs", True, 4):
        s = [grid.side(m, n, "E" if m1 == m2 else "N") for m, n in _along(m1, n1, m2, n2)]
        s = [v for v in s if v]
        item += [len(labels)] * len(s)
        seg += s
        labels.append(name)
    if seg:
        out.append(Feature("Observation", "Cross sections", "cross section", segments=seg, labels=labels, item=np.array(item)))

    for key, group, title in (("filsta", "Observation", "Observation points"), ("filsrc", "Sources", "Discharges")):
        pts, labels, lost = [], [], []
        for name, (m, n), _ in load(key, True, 2):
            if grid.active(m, n):
                pts.append(grid.centroids[grid.number[n, m]])
                labels.append(name or f"({m},{n})")
            else:
                lost.append(name or f"({m},{n})")
        if pts:
            out.append(Feature(group, title, title[:-1].lower(), points=pts, labels=labels))
        if lost:
            warn.append(f"{title.lower()} outside the active grid: {', '.join(lost[:5])}" + (" ..." if len(lost) > 5 else ""))
    return out


def read_mesh(path) -> Grid:
    """The grid of an .mdf (with everything on it) or of a .grd."""
    path = Path(path)
    if path.suffix.lower() == ".grd":
        return Grid(path, path.name, *read_grd(path))
    mdf = read_mdf(path)
    if not mdf.get("filcco"):
        raise MeshError(f"{path.name} names no grid file (Filcco)")
    grd = find_ci(path.parent, mdf["filcco"])
    if grd is None:
        raise MeshError(f"grid file '{mdf['filcco']}' not found beside {path.name}")
    grid = Grid(path, path.stem, *read_grd(grd))
    mnk = [int(num(v, 0)) for v in mdf.get("mnkmax", "").split()[:3]]
    if len(mnk) == 3 and (mnk[0], mnk[1]) != (grid.mc + 1, grid.nc + 1):
        grid.warnings.append(f"MNKmax is {mnk[0]} x {mnk[1]}, but {grd.name} needs {grid.mc + 1} x {grid.nc + 1}")
    grid.facts = [(k, " x ".join(map(str, mnk)) if k == "MNKmax" and mnk else v) for k, v in grid.facts]
    grid.facts.insert(0, ("Grid file", grd.name))

    how = mdf.get("dpsopt", "MAX").upper()
    if mdf.get("fildep"):
        dep = find_ci(path.parent, mdf["fildep"])
        if dep is None:
            grid.warnings.append(f"Fildep '{mdf['fildep']}' not found")
        else:
            try:
                grid.bed = _bed(grid, read_dep(dep, grid.nc, grid.mc), how)
                grid.bed_source = f"{dep.name}, {DPSOPT.get(how, how)} (Dpsopt = {how})"
            except MeshError as e:
                grid.warnings.append(str(e))
    elif num(mdf.get("depuni")) is not None:
        grid.bed = np.full(grid.n_cells, -num(mdf["depuni"]))
        grid.bed_source = "uniform depth (Depuni)"
    if grid.bed is not None and np.isnan(grid.bed).any():
        grid.warnings.append(f"{int(np.isnan(grid.bed).sum()):,} active cells have no depth")

    if len(mnk) == 3:
        thick = [num(v, 0) for v in mdf.get("thick", "").split()]
        z = mdf.get("zmodel", "N").upper().startswith("Y")
        grid.layers.append(("Layers", "1, depth-averaged" if mnk[2] == 1 else f"{mnk[2]} {'z' if z else 'sigma'} layers"))
        if mnk[2] > 1 and thick:
            grid.layers.append(("Thickness, surface to bed (%)" if not z else "Thickness, bed to surface (%)", ", ".join(f"{t:g}" for t in thick)))
    grid.features = _features(grid, mdf, path.parent)
    return grid


def is_mdf(path) -> bool:
    try:
        with open(path, "rb") as f:
            return re.search(rb"^\s*(mnkmax|filcco)\s*=", f.read(20_000), re.I | re.M) is not None
    except OSError:
        return False


def is_grd(path) -> bool:
    """RGFGRID files; XBeach and others use .grd too."""
    try:
        with open(path, "rb") as f:
            return re.search(rb"^\s*ETA\s*=\s*1\b", f.read(20_000), re.I | re.M) is not None
    except OSError:
        return False


def _pick(files):
    """Models of one folder; grids only where no model uses them."""
    mdf = [f for f in files if f.suffix.lower() == ".mdf" and is_mdf(f)]
    used = {read_mdf(f).get("filcco", "").lower() for f in mdf}
    return mdf + [f for f in files if f.suffix.lower() == ".grd" and f.name.lower() not in used and is_grd(f)]


viewer = Viewer("d3d4msh", "Delft3D 4 grid", read_mesh, _pick, (".mdf", ".grd"),
                "Show the grid of a Delft3D 4 (Delft3D-FLOW) model.",
                f"model (.mdf), grid (.grd), or a folder holding several (default: the current folder); {BED.lower()} is positive up",
                "Orthogonality is the cosine of the angle between the two grid directions at the cell centre; smoothness is the ratio of the "
                "lengths of adjacent cells. Advised values are those of the RGFGRID manual for the area of interest.")
build_config, show, render_html, write_html = viewer.build_config, viewer.show, viewer.render_html, viewer.write_html
open_scene, view, main = viewer.open_scene, viewer.view, viewer.main

if __name__ == "__main__":
    main()
