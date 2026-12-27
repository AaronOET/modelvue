"""What to draw for each kind of mesh.  No GUI code, so it can be tested on its own.

FluentScene and WorkbenchScene offer the window the same things: parts to tick,
layers to draw, quality values, and the text for a clicked element.  To support
another mesh format, write a reader and one more class like these.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import fluent_mesh, wb_mesh
from .projects import is_fluent

FACE_COLORS = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#76b7b2", "#edc948", "#b07aa1",
               "#ff9da7", "#9c755f", "#86bcb6", "#d37295", "#8cd17d", "#b6992d", "#499894",
               "#a0cbe8", "#ffbe7d"]
# 2D cells are the background, so keep them pale under the coloured boundaries
CELL_COLORS = ["#dfe5ec", "#efe3d3", "#dcebd9", "#eadcea", "#f3ecc8", "#d6ecec"]
BODY_COLORS = ["#b9c6d3", "#d9c7a8", "#b5cfb0", "#cdbbd6", "#e0d392", "#a9d0cf", "#dcb7b0",
               "#c3c3c3"]
REGION_COLORS = ["#e15759", "#2f6fb0", "#f28e2b", "#3f9b46", "#8e5ea8", "#c9a227", "#1f9e9e",
                 "#d3619a", "#8c6046"]


@dataclass
class Part:
    """One row in the part list."""
    key: tuple
    name: str
    type: str
    count: int
    color: str
    tip: str = ""


@dataclass
class Layer:
    """Things to draw in one colour.  shape is faces, lines or points."""
    key: tuple                      # the part it belongs to
    shape: str
    ids: np.ndarray
    owners: np.ndarray | None       # element behind each id; None = cannot be coloured by value
    source: str = ""


class Scene:
    """Cuts and filters keep whole elements, whatever their shape."""

    word = "element"
    metrics: tuple = ()
    zero_to_one: tuple = ()         # metrics on a fixed 0..1 scale
    best_high: tuple = ()           # metrics where a large value is good
    has_midside = False
    pick_points = False             # points answer to a click
    unit = ""

    def __init__(self, mesh, groups):
        self.mesh = mesh
        self.groups = [(title, parts) for title, parts in groups if parts]
        self.parts = {p.key: p for _, parts in self.groups for p in parts}
        self.on = {k: True for k in self.parts}
        self.cut = None             # (axis 0..2, position, keep_above)
        self.range = None           # (metric name, low, high)
        self.curved = False
        lo, hi = self.bounds
        self.size = float(np.linalg.norm(hi - lo))

    def metric(self, name):
        return self.mesh.metric(name)

    def prepare(self):
        """Slow work to do while the file loads."""

    def warning(self):
        return ""

    def kept(self):
        """Mask of visible elements, or None for all."""
        shown = np.array([self.on[(self.solid_kind, i)] for i in range(self.n_solid)], bool)
        if shown.all() and self.cut is None and self.range is None:
            return None
        keep = shown[self.element_part]
        if self.cut:
            axis, pos, above = self.cut
            x = self.centroids[:, axis]
            keep &= (x >= pos) if above else (x <= pos)
        if self.range:
            name, lo, hi = self.range
            v = self.metric(name)
            with np.errstate(invalid="ignore"):
                keep &= (v >= lo) & (v <= hi)
        return keep

    def worst_range(self, name):
        """Starting values for 'show only': the worst elements."""
        v = self.metric(name)
        v = v[~np.isnan(v)]
        if not len(v):
            return None
        lo, hi = float(v.min()), float(v.max())
        if name in self.zero_to_one:
            if name in self.best_high:
                hi = max(self.poor, float(np.nextafter(lo, 2)))
            else:
                lo = min(0.8, hi)
        return lo, hi

    def limits(self, name):
        """Colour scale for a metric, or None if there is nothing to colour."""
        if name in self.zero_to_one:
            return 0.0, 1.0
        v = self.metric(name)
        v = v[~np.isnan(v)]
        if not len(v):
            return None
        lo, hi = (float(x) for x in np.percentile(v, [1, 99]))
        if hi - lo <= 1e-6 * abs(hi):               # all elements alike
            lo, hi = lo - 0.5 * abs(lo or 1), lo + 0.5 * abs(lo or 1)
        return lo, hi

    def metric_title(self, name):
        return name

    def cmap(self, name):
        return "viridis" if name in self.best_high else "viridis_r"

    def arrays(self, shape, source=""):
        """(points, offsets, nodes) that the ids of a layer refer to."""
        raise NotImplementedError

    def polygons(self, shape, ids, source=""):
        """(node count, nodes) of the faces or lines with these ids."""
        _, offsets, nodes = self.arrays(shape, source)
        size = offsets[ids + 1] - offsets[ids]
        at = wb_mesh.gather(offsets, ids, size)
        if self.has_midside and not self.curved and shape != "lines":
            corner = self.mesh.corner[at]
            row = np.repeat(np.arange(len(ids)), size)
            size = np.bincount(row[corner], minlength=len(ids))
            at = at[corner]
        return size, nodes[at]

    def polydata(self, shape, ids, source="", lift=0.0):
        import pyvista as pv
        points = self.arrays(shape, source)[0]
        if shape == "points":
            pts = points[ids]
            pts[:, 2] += lift
            return pv.PolyData(pts)
        size, flat = self.polygons(shape, ids, source)
        used = np.zeros(len(points), bool)
        used[flat] = True
        renum = np.cumsum(used) - 1
        pts = points[used]
        if lift:
            pts[:, 2] += lift
        head = np.cumsum(size) - size + np.arange(len(ids))
        conn = np.empty(len(flat) + len(ids), np.int64)
        body = np.ones(len(conn), bool)
        body[head] = False
        conn[head], conn[body] = size, renum[flat]
        return pv.PolyData(pts, **{"lines" if shape == "lines" else "faces": conn})


# ======================================================================
class FluentScene(Scene):
    """Faces are shared: each knows the cell on both sides.  A cut shows the
    faces where a kept cell meets a removed one, plus kept boundaries."""

    program = "Fluent"
    word = "cell"
    metrics = fluent_mesh.METRICS
    zero_to_one = fluent_mesh.METRICS[:2]
    best_high = fluent_mesh.METRICS[:1]
    poor = 0.2
    solid_kind = "cells"

    def __init__(self, mesh):
        def part(kind, i, z, colors):
            return Part((kind, i), z.name, z.type, z.count, colors[i % len(colors)],
                        f"{z.name}  (zone {z.id})")
        faces = [part("faces", i, z, FACE_COLORS) for i, z in enumerate(mesh.face_zones)]
        inner = [z.type == "interior" for z in mesh.face_zones]
        self.flat = mesh.dim == 2
        used = np.zeros(mesh.n_points, bool)        # some files hold nodes that no face uses
        used[mesh.nodes] = True
        used = mesh.points[used]
        self.bounds = used.min(0), used.max(0)
        super().__init__(mesh, [
            ("Cell zones", [part("cells", i, z, CELL_COLORS)
                            for i, z in enumerate(mesh.cell_zones)]),
            ("Boundaries", [p for p, x in zip(faces, inner) if not x]),
            ("Interior faces", [p for p, x in zip(faces, inner) if x])])
        self.n_solid = len(mesh.cell_zones)
        self.is_interior = np.zeros(mesh.n_faces, bool)
        for i, z in enumerate(mesh.face_zones):
            if inner[i]:
                self.is_interior[z.start:z.stop] = True
                self.on[("faces", i)] = False
        self.title = mesh.path.name
        self.counts = (f"{mesh.n_cells:,} cells, {mesh.n_faces:,} faces, "
                       f"{mesh.n_points:,} nodes")

    element_part = property(lambda s: s.mesh.cell_zone_index)
    centroids = property(lambda s: s.mesh.cell_geometry[1])

    def prepare(self):
        self.mesh.cell_geometry
        if self.flat:
            self.mesh.cell_polygons

    def warning(self):
        bad = int((self.mesh.cell_geometry[0] <= 0).sum())
        return f"Warning: {bad:,} cells have zero or negative volume" if bad else ""

    def layers(self, first=None):
        m = self.mesh
        keep = self.kept()
        if self.flat:
            ids = np.arange(m.n_cells) if keep is None else np.flatnonzero(keep)
            zone = m.cell_zone_index[ids]
            for i in range(self.n_solid):
                sel = ids[zone == i]
                if len(sel):
                    yield Layer(("cells", i), "faces", sel, sel, "cells")
        elif keep is not None:
            k0 = (m.c0 >= 0) & keep[m.c0]
            k1 = (m.c1 >= 0) & keep[m.c1]
            ids = np.flatnonzero((k0 != k1) & self.is_interior)
            owner = np.where(k0[ids], m.c0[ids], m.c1[ids])
            if self.range:              # show the outer faces of the selected cells too
                outer = np.flatnonzero((k0 | k1) & ~self.is_interior)
                ids = np.concatenate([ids, outer])
                owner = np.concatenate([owner, np.where(k0[outer], m.c0[outer], m.c1[outer])])
            zone = m.cell_zone_index[owner]
            for i in range(self.n_solid):
                s = zone == i
                if s.any():
                    yield Layer(("cells", i), "faces", ids[s], owner[s])
            if self.range:
                return
        for i, z in enumerate(m.face_zones):
            if not self.on[("faces", i)]:
                continue
            ids = np.arange(z.start, z.stop)
            a, b = m.c0[ids], m.c1[ids]
            if keep is not None:
                ka, kb = (a >= 0) & keep[a], (b >= 0) & keep[b]
                s = ka | kb
                ids, owner = ids[s], np.where(ka, a, b)[s]
            else:
                owner = np.where(a >= 0, a, b)
            if len(ids):
                yield Layer(("faces", i), "lines", ids, None) if self.flat else \
                    Layer(("faces", i), "faces", ids, owner)

    def arrays(self, shape, source=""):
        m = self.mesh
        return (m.points, *m.cell_polygons) if source == "cells" else (m.points, m.offsets, m.nodes)

    def outline(self):
        ids = [np.arange(z.start, z.stop) for i, z in enumerate(self.mesh.face_zones)
               if self.on[("faces", i)] and z.type != "interior"]
        if ids:
            yield Layer((), "lines" if self.flat else "faces", np.concatenate(ids), None)

    def element(self, e):
        if self.flat:
            yield Layer((), "faces", np.array([e]), None, "cells")
        else:
            yield Layer((), "faces", np.flatnonzero((self.mesh.c0 == e) | (self.mesh.c1 == e)), None)

    def describe(self, layer, k, at):
        """(element, text) for a click on item k of a layer."""
        m = self.mesh
        kind, i = layer.key
        face = int(layer.ids[k])
        if layer.owners is not None:
            c = int(layer.owners[k])
        else:
            c = int(m.c0[face] if m.c0[face] >= 0 else m.c1[face])
        z = (m.cell_zones if kind == "cells" else m.face_zones)[i]
        text = f"{z.name} ({z.type}, zone {z.id})   cell {c + 1}"
        if layer.source != "cells":
            text += f"   face {face + 1}"
        text += "   at (" + ", ".join(f"{v:.5g}" for v in at[:m.dim]) + ")"
        for name in self.metrics:           # only what is already known: these can be slow
            if name in m._cache:
                text += f"   {name.lower()} {m.metric(name)[c]:.4g}"
        return c, text


# ======================================================================
class WorkbenchScene(Scene):
    """Each element owns its faces.  A face is visible if its element is kept
    and the element behind it is not; supports and loads recolour such faces."""

    program = "Mechanical"
    metrics = wb_mesh.METRICS
    zero_to_one = wb_mesh.METRICS[:2]
    best_high = wb_mesh.METRICS[:1]
    poor = 0.3
    solid_kind = "body"

    def __init__(self, mesh):
        rows = {"load": [], "contact": [], "named": []}
        for i, r in enumerate(mesh.regions):
            label = mesh.region_label(r)
            where = "contact" if r.etype in wb_mesh.CONTACTS else "load" if r.shown else "named"
            rows[where].append(Part(
                ("region", i), label, r.kind, r.n_nodes, REGION_COLORS[i % len(REGION_COLORS)],
                f"{label}\n{len(r.faces):,} faces, {r.n_nodes:,} nodes"))
        self.flat = mesh.flat
        self.bounds = mesh.bounds
        super().__init__(mesh, [
            ("Bodies", [Part(("body", i), b.name, wb_mesh.type_name(b.etype), b.count,
                             BODY_COLORS[i % len(BODY_COLORS)],
                             f"{b.name}\n{b.count:,} elements, material {b.material}")
                        for i, b in enumerate(mesh.bodies)]),
            ("Supports and loads", rows["load"]), ("Contacts", rows["contact"]),
            ("Named selections", rows["named"])])
        for p in rows["contact"] + rows["named"]:
            self.on[p.key] = False
        self.n_solid = len(mesh.bodies)
        self.has_midside = not mesh.corner.all()
        self.unit = mesh.length_unit
        self.title = mesh.title.replace("--", " - ") or mesh.path.name
        self.counts = f"{mesh.n_elems:,} elements, {mesh.n_nodes:,} nodes"

    element_part = property(lambda s: s.mesh.elem_body)
    centroids = property(lambda s: s.mesh.centroids)

    def prepare(self):
        self.mesh.centroids

    def metric_title(self, name):
        if name == wb_mesh.METRICS[2] and self.unit:
            return "Volume (mm³)" if (self.mesh.elem_shape <= wb_mesh.HEX).any() else "Area (mm²)"
        return name

    def _nodes_kept(self, keep):
        m = self.mesh
        ok = np.ones(len(m.points), bool)
        if not keep.all():
            ok[m.used] = False
            for owner, off, nodes in ((m.face_elem, m.offsets, m.nodes),
                                      (m.line_elem, m.line_offsets, m.line_nodes)):
                f = np.flatnonzero(keep[owner])
                ok[nodes[wb_mesh.gather(off, f, np.diff(off)[f])]] = True
        return ok

    def layers(self, first=None):
        m = self.mesh
        keep = self.kept()
        if keep is None:
            keep = np.ones(m.n_elems, bool)
        other = m.face_other
        free = keep[m.face_elem] & ~((other >= 0) & keep[other])
        order = [i for i in range(len(m.regions)) if self.on[("region", i)]]
        if first and first[0] == "region":      # the highlighted one wins where two overlap
            order = [first[1]] + [i for i in order if i != first[1]]
        node_ok = None
        for i in order:
            r = m.regions[i]
            ids = r.faces[free[r.faces]]
            free[ids] = False
            if len(ids):
                yield Layer(("region", i), "faces", ids, m.face_elem[ids])
            if len(r.nodes):
                node_ok = self._nodes_kept(keep) if node_ok is None else node_ok
                pts = r.nodes[node_ok[r.nodes]]
                if len(pts):
                    yield Layer(("region", i), "points", pts, None)
        ids = np.flatnonzero(free)
        body = m.elem_body[m.face_elem[ids]]
        lines = np.flatnonzero(keep[m.line_elem])
        line_body = m.elem_body[m.line_elem[lines]]
        for i in range(len(m.bodies)):
            s = body == i
            if s.any():
                yield Layer(("body", i), "faces", ids[s], m.face_elem[ids[s]])
            s = line_body == i
            if s.any():
                yield Layer(("body", i), "lines", lines[s], None)

    def arrays(self, shape, source=""):
        m = self.mesh
        return (m.points, m.line_offsets, m.line_nodes) if shape == "lines" else \
            (m.points, m.offsets, m.nodes)

    def outline(self):
        m = self.mesh
        if len(m.face_elem):
            shown = np.array([self.on[("body", i)] for i in range(self.n_solid)], bool)
            ids = np.flatnonzero((m.face_other < 0) & shown[m.elem_body[m.face_elem]])
            if len(ids):
                yield Layer((), "faces", ids, None)

    def element(self, e):
        for shape, owner in (("faces", self.mesh.face_elem), ("lines", self.mesh.line_elem)):
            ids = np.flatnonzero(owner == e)
            if len(ids):
                yield Layer((), shape, ids, None)

    def describe(self, layer, k, at):
        m = self.mesh
        one = layer.ids[k]
        line = layer.shape == "lines"
        off, nodes = (m.line_offsets, m.line_nodes) if line else (m.offsets, m.nodes)
        e = int((m.line_elem if line else m.face_elem)[one])
        near = nodes[off[one]:off[one + 1]]
        n = near[np.argmin(np.linalg.norm(m.points[near] - at, axis=1))]
        pos = ", ".join(f"{v:.5g}" for v in m.points[n])
        text = (f"Element {m.elem_id[e]}  {wb_mesh.type_name(m.elem_type[e])} "
                f"{wb_mesh.SHAPES[m.elem_shape[e]]}, {m.bodies[m.elem_body[e]].name}")
        if layer.key[0] == "region":
            text += f"   on {self.parts[layer.key].name}"
        text += f"   nearest node {m.node_id[n]} at ({pos}) {self.unit}"
        if not line:
            text += (f"   quality {m.metric(self.metrics[0])[e]:.3f}, "
                     f"skewness {m.metric(self.metrics[1])[e]:.3f}")
        return e, text


MeshError = (fluent_mesh.MeshError, wb_mesh.MeshError)


def read_mesh(path):
    return (fluent_mesh if is_fluent(path) else wb_mesh).read_mesh(path)


def open_scene(path) -> Scene:
    return scene_of(read_mesh(path))


def scene_of(mesh) -> Scene:
    scene = (FluentScene if isinstance(mesh, fluent_mesh.FluentMesh) else WorkbenchScene)(mesh)
    scene.prepare()
    return scene
