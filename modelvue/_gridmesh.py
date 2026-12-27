"""Horizontal model grids (Delft3D 4, Delft3D FM and SFINCS): cells, bed level, lines and points on the map, grid quality.

Shared by d3d4msh, dfm12msh, dfm23msh and sfmsh. Needs numpy; no GUI code.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

ORTHO, BED, AREA, SIZE, ASPECT = "Orthogonality", "Bed level", "Cell area", "Cell size", "Aspect ratio"
SMOOTH, SMOOTH_M, SMOOTH_N = "Smoothness", "M-smoothness", "N-smoothness"
SHAPE = {3: "triangle", 4: "quadrilateral", 5: "pentagon", 6: "hexagon"}
M_PER_DEG = 6378137.0 * np.pi / 180


class MeshError(Exception):
    """The file is not a grid these readers understand."""


@dataclass
class Feature:
    """Lines or points on the map that make one row in the part list."""
    group: str
    name: str
    type: str = ""
    points: np.ndarray | None = None            # (n, 2)
    segments: np.ndarray | None = None          # (n, 2, 2): separate straight pieces
    labels: list = field(default_factory=list)  # one per item
    item: np.ndarray | None = None              # item of each segment; default: one item per segment
    count: int = 0                              # items; default from labels, points or segments
    on: bool = True
    tip: str = ""
    color: str = ""                             # default: the next one of the palette

    def __post_init__(self):
        for k, shape in (("points", (-1, 2)), ("segments", (-1, 2, 2))):
            v = getattr(self, k)
            if v is not None:
                setattr(self, k, np.asarray(v, float).reshape(shape))
        if not self.count:
            self.count = len(self.labels) or len(self.points if self.points is not None else self.segments)

    def label(self, k):
        """Name of the item behind point or segment ``k``."""
        k = int(self.item[k]) if self.item is not None else k
        return str(self.labels[k]) if k < len(self.labels) else ""


def polyline(xy):
    """Vertices (n, 2) -> segments (n - 1, 2, 2)."""
    xy = np.asarray(xy, float).reshape(-1, 2)
    return np.stack([xy[:-1], xy[1:]], axis=1)


def polylines(lines):
    """Several polylines -> (segments, line number of each segment)."""
    parts = [polyline(xy) for xy in lines]
    if not parts:
        return np.empty((0, 2, 2)), np.empty(0, np.int64)
    return np.concatenate(parts), np.repeat(np.arange(len(parts)), [len(p) for p in parts])


class GridMesh:
    """Polygon cells in CSR form: cell ``i`` has the nodes ``nodes[offsets[i]:offsets[i + 1]]``."""

    pictures = (BED, ORTHO)             # metrics that the report draws
    label = ""                          # heading of a report on this grid alone; default: the file name

    def __init__(self, path, title, program, xy, offsets, nodes):
        self.path, self.title, self.program = Path(path), title, program
        self.xy = np.asarray(xy, float).reshape(-1, 2)
        self.offsets, self.nodes = np.asarray(offsets, np.int64), np.asarray(nodes, np.int64)
        self.n_points, self.n_cells = len(self.xy), len(self.offsets) - 1
        self.zones = [("Grid cells", "2D")]                    # (name, type)
        self.zone_colors = []           # one per zone; default: pale colours
        self.cell_zone = np.zeros(self.n_cells, np.int64)
        self.features: list[Feature] = []
        self.bed = None                 # one value per cell, positive up
        self.bed_source = ""
        self.spherical = False
        self.guide = {}                 # metric -> largest advised value
        self.extra = {}                 # metric -> values that a reader brings along
        self.units = {}                 # metric -> unit, for those of the reader
        self.facts = []                 # (label, value) for the summary
        self.layers = []                # (label, value) about the vertical
        self.warnings = []
        self._cache = {}

    # ---- basics --------------------------------------------------------
    unit = property(lambda s: "°" if s.spherical else "m")

    def cell_name(self, c):
        return f"cell {c + 1}"

    def shape_counts(self):
        n, count = np.unique(np.diff(self.offsets), return_counts=True)
        return {SHAPE.get(int(k), f"{k}-sided cell"): int(c) for k, c in zip(n, count)}

    def _once(self, key, make):
        if key not in self._cache:
            self._cache[key] = make()
        return self._cache[key]

    # ---- geometry, in metres also for spherical grids --------------------
    @property
    def _local(self):
        """(cell of each corner, start of each cell, corners relative to the first one, metres per unit of each cell)"""
        def make():
            size = np.diff(self.offsets)
            row, first = np.repeat(np.arange(self.n_cells), size), self.offsets[:-1]
            p = self.xy[self.nodes]
            origin = p[first] if self.n_cells else np.empty((0, 2))
            scale = np.ones((self.n_cells, 2))
            if self.spherical:
                scale = M_PER_DEG * np.column_stack([np.cos(np.radians(origin[:, 1])), np.ones(self.n_cells)])
            return row, first, (p - origin[row]) * scale[row], scale
        return self._once("local", make)

    def _next(self):
        """Position of the next corner of the same cell, for each corner."""
        nxt = np.arange(len(self.nodes)) + 1
        nxt[self.offsets[1:] - 1] = self.offsets[:-1]
        return nxt

    @property
    def _area(self):
        """(area, centroid relative to the first corner)"""
        def make():
            row, first, p, _ = self._local
            q = p[self._next()]
            cross = p[:, 0] * q[:, 1] - q[:, 0] * p[:, 1]
            a = np.bincount(row, cross, self.n_cells) / 2
            size = np.diff(self.offsets)
            mean = np.column_stack([np.bincount(row, p[:, k], self.n_cells) / size for k in (0, 1)])
            with np.errstate(divide="ignore", invalid="ignore"):
                c = np.column_stack([np.bincount(row, (p[:, k] + q[:, k]) * cross, self.n_cells) / (6 * a) for k in (0, 1)])
            return np.abs(a), np.where(np.abs(a)[:, None] > 1e-12 * np.maximum(1, np.abs(mean).max(initial=0)) ** 2, c, mean)
        return self._once("area", make)

    def _to_map(self, local):
        return self.xy[self.nodes[self.offsets[:-1]]] + local / self._local[3] if self.n_cells else np.empty((0, 2))

    @property
    def centroids(self):
        return self._once("centroids", lambda: self._to_map(self._area[1]))

    @property
    def circumcentres(self):
        """Point at equal distance of the corners: on the perpendicular bisector of every edge, in the least-squares
        sense for cells whose corners are not on one circle; pulled back to the edge when it lies outside the cell."""
        def make():
            row, _, p, _ = self._local
            q = p[self._next()]
            t = q - p
            length = np.linalg.norm(t, axis=1)
            t = t / np.where(length > 0, length, 1)[:, None]
            b = ((p + q) / 2 * t).sum(1)

            def add(v):
                return np.bincount(row, v, self.n_cells)
            xx, xy, yy = add(t[:, 0] ** 2), add(t[:, 0] * t[:, 1]), add(t[:, 1] ** 2)
            bx, by = add(b * t[:, 0]), add(b * t[:, 1])
            det = xx * yy - xy ** 2
            ok = det > 1e-12
            det = np.where(ok, det, 1)
            c = np.column_stack([(yy * bx - xy * by) / det, (xx * by - xy * bx) / det])
            g = self._area[1]
            c = np.where(ok[:, None], c, g)
            n = np.column_stack([t[:, 1], -t[:, 0]])                # walk from the centroid towards c until an edge is met
            side = np.sign(((p - g[row]) * n).sum(1))
            gap, step = ((p - g[row]) * n).sum(1) * side, ((c - g)[row] * n).sum(1) * side
            with np.errstate(divide="ignore", invalid="ignore"):
                f = np.where(step > gap, gap / step, 1.0)
            reach = np.ones(self.n_cells)
            np.minimum.at(reach, row, f)
            return self._to_map(g + (c - g) * reach[:, None])
        return self._once("circumcentres", make)

    @property
    def edges(self):
        """(end nodes, cells on both sides; -1 = none, edge of each corner)"""
        def make():
            a, b = self.nodes, self.nodes[self._next()] if len(self.nodes) else self.nodes
            base = max(len(self.xy), 1)
            key = np.minimum(a, b) * base + np.maximum(a, b)
            key, edge = np.unique(key, return_inverse=True)
            row = self._local[0]
            cells = np.full((len(key), 2), -1)
            order = np.argsort(edge, kind="stable")
            e = edge[order]
            second = np.r_[False, e[1:] == e[:-1]] if len(e) else np.empty(0, bool)
            cells[e[~second], 0] = row[order][~second]
            cells[e[second], 1] = row[order][second]
            return np.column_stack([key // base, key % base]), cells, edge
        return self._once("edges", make)

    # ---- quality -------------------------------------------------------
    @property
    def metrics(self):
        out = []
        if self.bed is not None and np.isfinite(self.bed).any():
            out.append(BED)
        if self.n_cells:
            out += [ORTHO, *([SMOOTH_M, SMOOTH_N] if SMOOTH_M in self.extra else [SMOOTH]), ASPECT, SIZE, AREA]
        return tuple(out)

    def metric(self, name):
        """One value per cell; not a number where it does not apply."""
        if name == BED:
            return self.bed
        if name in self.extra:
            return self.extra[name]
        return self._once(name, {AREA: lambda: self._area[0], SIZE: lambda: np.sqrt(self._area[0]), ASPECT: self._aspect,
                                 ORTHO: self._orthogonality, SMOOTH: self._smoothness}[name])

    def _per_cell(self, per_edge):
        """Largest edge value of each cell."""
        out = np.full(self.n_cells, -np.inf)
        np.maximum.at(out, self._local[0], per_edge[self.edges[2]])
        return np.where(np.isfinite(out), out, np.nan)

    def _aspect(self):
        row, _, p, _ = self._local
        length = np.linalg.norm(p[self._next()] - p, axis=1)
        lo, hi = np.full(self.n_cells, np.inf), np.zeros(self.n_cells)
        np.minimum.at(lo, row, length)
        np.maximum.at(hi, row, length)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(lo > 0, hi / lo, np.nan)

    def _orthogonality(self):
        """|cos| of the angle between an edge and the line through the circumcentres beside it (0 is best)."""
        ends, cells, _ = self.edges
        inner = cells[:, 1] >= 0
        t = self.xy[ends[inner, 1]] - self.xy[ends[inner, 0]]
        d = self.circumcentres[cells[inner, 1]] - self.circumcentres[cells[inner, 0]]
        if self.spherical:
            k = np.cos(np.radians(self.xy[ends[inner, 0], 1]))
            t[:, 0] *= k
            d[:, 0] *= k
        size = np.linalg.norm(t, axis=1) * np.linalg.norm(d, axis=1)
        out = np.full(len(ends), -np.inf)
        with np.errstate(divide="ignore", invalid="ignore"):
            out[inner] = np.where(size > 0, np.abs((t * d).sum(1)) / size, 1.0)       # coinciding centres
        return self._per_cell(out)

    def _smoothness(self):
        """Ratio of the areas of two cells that share an edge, the larger over the smaller (1 is best)."""
        cells = self.edges[1]
        inner = cells[:, 1] >= 0
        a = self._area[0][cells[inner]]
        out = np.full(len(cells), -np.inf)
        with np.errstate(divide="ignore", invalid="ignore"):
            out[inner] = a.max(1) / a.min(1)
        return self._per_cell(out)


def faces_from_edges(xy, ends, most=6):
    """(offsets, nodes) of the cells enclosed by at most ``most`` edges, for net files that hold only nodes and edges."""
    xy, ends = np.asarray(xy, float), np.asarray(ends, np.int64).reshape(-1, 2)
    ends = np.unique(np.sort(ends[ends[:, 0] != ends[:, 1]], axis=1), axis=0)
    a = np.concatenate([ends[:, 0], ends[:, 1]])                # every edge in both directions; its twin is n further
    b = np.concatenate([ends[:, 1], ends[:, 0]])
    n = len(ends)
    if not n:
        return np.zeros(1, np.int64), np.empty(0, np.int64)
    d = xy[b] - xy[a]
    order = np.lexsort((np.arctan2(d[:, 1], d[:, 0]), a))       # around each node, counterclockwise
    start = np.searchsorted(a[order], np.arange(len(xy) + 1))
    place = np.empty(2 * n, np.int64)
    place[order] = np.arange(2 * n)
    # at the end of an edge turn left as sharply as possible: the one before its twin
    twin = np.r_[np.arange(n, 2 * n), np.arange(n)]
    p = place[twin] - 1
    p = np.where(p < start[b], start[b + 1] - 1, p)
    nxt = order[p]
    walk, at, found = [np.arange(2 * n)], nxt, []
    for size in range(1, most + 1):
        if size >= 3:
            loops = np.column_stack(walk)
            hit = (at == loops[:, 0]) & (loops[:, 0] == loops.min(1))       # each cell once
            v = a[loops[hit]]
            q = xy[v]
            r = np.roll(q, -1, axis=1)
            area = (q[:, :, 0] * r[:, :, 1] - r[:, :, 0] * q[:, :, 1]).sum(1)
            distinct = (np.diff(np.sort(v, axis=1), axis=1) > 0).all(1)
            found.append(v[(area > 0) & distinct])
        walk.append(at)
        at = nxt[at]
    size = np.concatenate([np.full(len(v), v.shape[1]) for v in found])
    return np.r_[0, np.cumsum(size)].astype(np.int64), np.concatenate([v.ravel() for v in found])
