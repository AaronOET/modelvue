"""Reader for ANSYS Fluent meshes (.msh / .cas, optionally .gz or .h5).

Fluent stores a mesh as faces: every face knows its nodes and the cell on each
side.  This module keeps that layout (it works for any cell shape, including
polyhedra) and derives geometry and quality metrics from it.  Needs only numpy;
h5py is imported only for .h5 files.

    from modelvue.ansmsh.fluent_mesh import read_mesh
    m = read_mesh("FFF.msh")
    print(m.summary())
    q = m.metric("Orthogonal quality")
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

BC_NAMES = {
    2: "interior", 3: "wall", 4: "pressure-inlet", 5: "pressure-outlet", 7: "symmetry",
    8: "periodic-shadow", 9: "pressure-far-field", 10: "velocity-inlet", 12: "periodic",
    14: "fan / porous-jump", 20: "mass-flow-inlet", 24: "interface", 31: "parent",
    36: "outflow", 37: "axis",
}
CELL_SHAPES = {1: "triangle", 2: "tetrahedron", 3: "quadrilateral", 4: "hexahedron",
               5: "pyramid", 6: "wedge", 7: "polyhedron"}
METRICS = ("Orthogonal quality", "Equiangle skewness", "Cell volume", "Face area ratio")


class MeshError(Exception):
    """The file is not a readable Fluent mesh."""


@dataclass
class Zone:
    id: int
    name: str
    type: str
    start: int          # 0-based, half-open range into the face or cell arrays
    stop: int
    bc: int = 0

    @property
    def count(self) -> int:
        return self.stop - self.start


class FluentMesh:
    """points (N,3); faces as CSR (offsets, nodes); c0/c1 = cell each side, -1 = none."""

    def __init__(self, path, dim, points, offsets, nodes, c0, c1, cell_types,
                 face_zones, cell_zones):
        self.path, self.dim = Path(path), dim
        self.points = points
        self.offsets, self.nodes = offsets, nodes
        self.c0, self.c1 = c0, c1
        self.cell_types = cell_types
        self.face_zones: list[Zone] = face_zones
        self.cell_zones: list[Zone] = cell_zones
        self._cache: dict = {}

    n_points = property(lambda s: len(s.points))
    n_faces = property(lambda s: len(s.c0))
    n_cells = property(lambda s: len(s.cell_types))

    def _memo(self, key, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    # ---- geometry -------------------------------------------------------
    @property
    def cell_zone_index(self):
        def f():
            z = np.zeros(self.n_cells, np.int32)
            for i, zone in enumerate(self.cell_zones):
                z[zone.start:zone.stop] = i
            return z
        return self._memo("cz", f)

    @property
    def face_geometry(self):
        """(area vectors, centroids) of every face; edges in 2D."""
        def f():
            if self.dim == 2:
                a = self.points[self.nodes[0::2]]
                b = self.points[self.nodes[1::2]]
                d = b - a
                return np.column_stack([d[:, 1], -d[:, 0], np.zeros(len(d))]), (a + b) / 2
            return _polygon_geometry(self.points, self.offsets, self.nodes)
        return self._memo("fg", f)

    @property
    def cell_geometry(self):
        """(volume, centroid) of every cell; area in 2D.

        Volumes are signed: a negative one is an inverted cell.
        """
        def f():
            area, fc = self.face_geometry
            n = self.n_cells
            c0, c1 = self.c0, self.c1
            h0, h1 = np.flatnonzero(c0 >= 0), np.flatnonzero(c1 >= 0)
            faces = np.concatenate([h0, h1])
            cells = np.concatenate([c0[h0], c1[h1]])
            sign = np.concatenate([np.ones(len(h0)), -np.ones(len(h1))])
            count = np.maximum(np.bincount(cells, minlength=n), 1)
            mid = np.column_stack([np.bincount(cells, fc[faces, k], n) / count for k in range(3)])
            # split each cell into pyramids (triangles in 2D) from its face-average point
            v = sign * np.einsum("ij,ij->i", fc[faces] - mid[cells], area[faces]) / self.dim
            if v.sum() < 0:
                v = -v
            vol = np.bincount(cells, v, n)
            w = self.dim / (self.dim + 1.0)
            safe = np.where(vol == 0, 1, vol)
            cen = np.column_stack([
                mid[:, k] + w * np.bincount(cells, v * (fc[faces, k] - mid[cells, k]), n) / safe
                for k in range(3)])
            bad = vol <= 0
            cen[bad] = mid[bad]
            return vol, cen
        return self._memo("cg", f)

    @property
    def cell_polygons(self):
        """2D only: cells as ordered polygons (offsets, nodes)."""
        return self._memo("cp", self._build_polygons)

    def _build_polygons(self):
        if self.dim != 2:
            raise ValueError("cell_polygons is only defined for 2D meshes")
        a, b = self.nodes[0::2].astype(np.int64), self.nodes[1::2].astype(np.int64)
        h0, h1 = self.c0 >= 0, self.c1 >= 0
        cell = np.concatenate([self.c0[h0], self.c1[h1]]).astype(np.int64)
        start = np.concatenate([a[h0], b[h1]])
        end = np.concatenate([b[h0], a[h1]])
        order = np.lexsort((start, cell))
        cell, start, end = cell[order], start[order], end[order]
        key = cell * self.n_points + start
        n = np.bincount(cell, minlength=self.n_cells)
        off = np.concatenate([[0], np.cumsum(n)])
        out = np.empty(len(cell), np.int64)
        live = np.flatnonzero(n)
        pos = off[live]                       # half-edge currently visited, per cell
        for step in range(int(n.max(initial=0))):
            out[off[live] + step] = start[pos]
            keep = n[live] > step + 1
            live, pos = live[keep], pos[keep]
            if not len(live):
                break
            want = live * self.n_points + end[pos]
            pos = np.searchsorted(key, want)
            if (pos >= len(key)).any() or (key[pos] != want).any():
                raise MeshError("2D cells do not form closed loops; the file may be damaged")
        return off, out

    # ---- quality --------------------------------------------------------
    def metric(self, name):
        """One value per cell.  Names are listed in METRICS."""
        return self._memo(name, lambda: {
            "Orthogonal quality": self._orthogonal_quality,
            "Equiangle skewness": self._equiangle_skewness,
            "Cell volume": lambda: self.cell_geometry[0],
            "Face area ratio": self._area_ratio,
        }[name]())

    def _sides(self):
        for cell, other in ((self.c0, self.c1), (self.c1, self.c0)):
            f = np.flatnonzero(cell >= 0)
            yield f, cell[f], other[f]

    def _orthogonal_quality(self):
        """Minimum over faces of cos(face normal, centroid->face) and, for
        interior faces, cos(face normal, centroid->neighbour centroid)."""
        area, fc = self.face_geometry
        vol, cen = self.cell_geometry
        q = np.ones(self.n_cells)
        unit = area / np.maximum(np.linalg.norm(area, axis=1), 1e-300)[:, None]

        def cosine(f, d):
            return np.abs(np.einsum("ij,ij->i", unit[f], d)) / np.maximum(
                np.linalg.norm(d, axis=1), 1e-300)

        for f, c, o in self._sides():
            np.minimum.at(q, c, cosine(f, fc[f] - cen[c]))
            i = o >= 0
            np.minimum.at(q, c[i], cosine(f[i], cen[o[i]] - cen[c[i]]))
        q[vol <= 0] = 0
        return q

    def _equiangle_skewness(self):
        """max((max angle - ideal)/(180 - ideal), (ideal - min angle)/ideal)."""
        if self.dim == 2:
            return _polygon_skewness(self.points, *self.cell_polygons)
        s = _polygon_skewness(self.points, self.offsets, self.nodes)
        out = np.zeros(self.n_cells)
        for f, c, _ in self._sides():
            np.maximum.at(out, c, s[f])
        return out

    def _area_ratio(self):
        """Largest / smallest face of the cell (edge length in 2D)."""
        a = np.linalg.norm(self.face_geometry[0], axis=1)
        big, small = np.zeros(self.n_cells), np.full(self.n_cells, np.inf)
        for f, c, _ in self._sides():
            np.maximum.at(big, c, a[f])
            np.minimum.at(small, c, a[f])
        return big / np.maximum(small, 1e-300)

    # ---- text -----------------------------------------------------------
    def shape_counts(self):
        t, n = np.unique(self.cell_types, return_counts=True)
        return {CELL_SHAPES.get(int(k), f"type {k}"): int(v) for k, v in zip(t, n)}

    def summary(self):
        lo, hi = self.points.min(0), self.points.max(0)
        out = [f"{self.path.name}  ({self.dim}D)",
               f"  nodes {self.n_points:,}   faces {self.n_faces:,}   cells {self.n_cells:,}",
               "  " + ", ".join(f"{k} {v:,}" for k, v in self.shape_counts().items())]
        out += [f"  {ax}: {lo[k]:.6g} .. {hi[k]:.6g}" for k, ax in enumerate("xyz"[:self.dim])]
        out += ["  cell zones"] + [f"    {z.id:>6}  {z.type:<18} {z.name}  ({z.count:,})"
                                   for z in self.cell_zones]
        out += ["  face zones"] + [f"    {z.id:>6}  {z.type:<18} {z.name}  ({z.count:,})"
                                   for z in self.face_zones]
        return "\n".join(out)


# ======================================================================
# polygon helpers (CSR polygons)
# ======================================================================
def _neighbours(offsets, nodes):
    """Next and previous node of each polygon corner."""
    nxt, prv = np.empty_like(nodes), np.empty_like(nodes)
    nxt[:-1] = nodes[1:]
    nxt[offsets[1:] - 1] = nodes[offsets[:-1]]
    prv[1:] = nodes[:-1]
    prv[offsets[:-1]] = nodes[offsets[1:] - 1]
    return nxt, prv


def _polygon_geometry(points, offsets, nodes):
    nxt, _ = _neighbours(offsets, nodes)
    n = np.diff(offsets)
    start = offsets[:-1]
    p, q = points[nodes], points[nxt]
    mid = np.add.reduceat(p, start, axis=0) / n[:, None]
    m = np.repeat(mid, n, axis=0)
    tri = np.cross(p - m, q - m) / 2
    area = np.add.reduceat(tri, start, axis=0)
    w = np.linalg.norm(tri, axis=1)
    total = np.add.reduceat(w, start)
    cen = np.add.reduceat(w[:, None] * (p + q + m) / 3, start, axis=0)
    ok = total > 0
    cen[ok] /= total[ok, None]
    cen[~ok] = mid[~ok]
    return area, cen


def _polygon_skewness(points, offsets, nodes):
    nxt, prv = _neighbours(offsets, nodes)
    p = points[nodes]
    u, v = points[nxt] - p, points[prv] - p
    d = np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1)
    cos = np.einsum("ij,ij->i", u, v) / np.where(d == 0, 1, d)
    ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
    n = np.diff(offsets)
    ideal = 180.0 * (n - 2) / n
    hi = np.maximum.reduceat(ang, offsets[:-1])
    lo = np.minimum.reduceat(ang, offsets[:-1])
    return np.clip(np.maximum((hi - ideal) / (180 - ideal), (ideal - lo) / ideal), 0, 1)


# ======================================================================
# readers
# ======================================================================
def read_mesh(path) -> FluentMesh:
    path = Path(path)
    with open(path, "rb") as fh:
        magic = fh.read(8)
    if magic == b"\x89HDF\r\n\x1a\n":
        return _read_h5(path)
    if magic[:2] == b"\x1f\x8b":
        with gzip.open(path, "rb") as fh:
            data = fh.read()
    else:
        data = path.read_bytes()
    return _read_sections(path, data)


_HEAD = re.compile(rb"\s*\(\s*(\d+)\s*")
_TOKEN = re.compile(rb'"(?:[^"\\]|\\.)*"|[()]', re.S)
_RESYNC = re.compile(rb"\n\(\d+ ")
_ZONE = re.compile(rb"\s*\(\s*(\d+)\s+(\S+)\s+([^\s()]+)")


def _skip_balanced(data, pos):
    """Position just after the parenthesised group that opens at pos."""
    depth = 0
    for m in _TOKEN.finditer(data, pos):
        t = m.group()
        if t == b"(":
            depth += 1
        elif t == b")":
            depth -= 1
            if depth == 0:
                return m.end()
    return len(data)


def _hex_tokens(body):
    return np.array([int(t, 16) for t in body.split()], np.int64)


def _split_mixed(raw, count):
    """Mixed faces: each is n, node*n, c0, c1.  Returns sizes, nodes, cells."""
    lst = raw.tolist()
    pos = np.empty(count, np.int64)
    p = 0
    try:
        for i in range(count):
            pos[i] = p
            p += lst[p] + 3
    except IndexError:
        p = -1
    if p != len(lst):
        raise MeshError("face section has an unexpected length")
    n = raw[pos].astype(np.int64)
    drop = np.zeros(len(raw), bool)
    drop[pos] = drop[pos + n + 1] = drop[pos + n + 2] = True
    return n, raw[~drop], np.column_stack([raw[pos + n + 1], raw[pos + n + 2]])


def _read_sections(path, data):
    dim = 0
    total = {}
    pts, faces, cells, names, overlap = [], [], [], {}, set()
    pos, end = 0, len(data)
    while pos < end:
        m = _HEAD.match(data, pos)
        if not m:
            if not data[pos:pos + 4096].strip():
                break
            r = _RESYNC.search(data, pos)     # unknown text: go to the next section
            if not r:
                break
            pos = r.start()
            continue
        code, p = int(m[1]), m.end()
        binary = code >= 2000
        kind = code % 1000 if binary else code

        if kind == 2 and not binary:
            dim = int(data[p:data.index(b")", p)])
        elif kind in (39, 45) and not binary:
            z = _ZONE.match(data, p)
            if z:
                names[int(z[1])] = (z[2].decode("latin1"), z[3].decode("utf-8", "replace"))

        elif kind == 61:                      # faces made by a non-conformal interface
            overlap.add(int(data[p:data.index(b")", p)].strip(b"( \r\n").split()[0], 16))

        if kind not in (10, 12, 13):
            if binary:
                q = re.compile(rb"End of Binary Section\s+%d\)" % code).search(data, p)
                pos = q.end() if q else end
            else:
                pos = _skip_balanced(data, m.start() + data[m.start():m.end()].index(b"("))
            continue

        # (idx (zone first last type extra)( body ))
        close = data.index(b")", p)
        head = [int(t, 16) for t in data[p:close].strip(b"( \r\n").split()]
        zone, first, last = head[:3]
        a, b = (head[3:] + [0, 0])[:2]
        if zone == 0:
            total[kind] = last
            pos = _skip_balanced(data, m.start() + data[m.start():m.end()].index(b"("))
            continue
        count = last - first + 1
        body = None
        p = close + 1
        while data[p:p + 1].isspace():
            p += 1
        if binary:
            has_body = data[p:p + 1] == b"("
            q = re.compile(rb"\)?\s*\)?\s*End of Binary Section\s+%d\)" % code).search(
                data, p + (_body_bytes(kind, code, count, a, b, dim) if has_body else 0))
            if not q:
                raise MeshError(f"binary section {code} is truncated")
            if has_body:
                stop = data.index(b"End of Binary", q.start())
                body = data[p + 1:data.rindex(b")", p, stop)]
            pos = q.end()
        elif data[p:p + 1] == b"(":
            stop = data.index(b")", p)
            body = data[p + 1:stop]
            pos = data.index(b")", stop + 1) + 1
        else:
            pos = data.index(b")", p) + 1

        if kind == 10 and body is not None:
            nd = b or dim or 3
            if binary:
                x = np.frombuffer(body, "<f4" if code < 3000 else "<f8", count * nd)
            else:
                x = np.array(body.split(), dtype=float)
            if len(x) != count * nd:
                raise MeshError(f"node zone {zone}: expected {count * nd} values, got {len(x)}")
            pts.append((first, x.reshape(count, nd)))
        elif kind == 12:
            if a == 0 and body is None:
                continue
            if b:
                t = np.full(count, b, np.int8)
            elif body is None:
                t = np.zeros(count, np.int8)
            elif binary:
                t = np.frombuffer(body, "<i4", count).astype(np.int8)
            else:
                t = _hex_tokens(body).astype(np.int8)
            cells.append((first, zone, a, t))
        elif kind == 13 and body is not None:
            faces.append((first, zone, a) + _parse_faces(body, binary, count, b, zone))
    return _assemble(path, dim, pts, faces, cells, names, overlap)


def _body_bytes(kind, code, count, a, b, dim):
    """Smallest possible size of a binary body, so data is never scanned as text."""
    if kind == 10:
        return count * (b or dim or 2) * (4 if code < 3000 else 8)
    if kind == 12:
        return 0 if b else count * 4
    return count * 4 * (b + 2 if b in (2, 3, 4) else 3)


def _parse_faces(body, binary, count, b, zone):
    fixed = b in (2, 3, 4)
    raw = None
    if not binary:
        raw = _hex_tokens(body)
    elif fixed:
        for t in ("<i4", "<i8"):
            if len(body) == count * (b + 2) * int(t[2]):
                raw = np.frombuffer(body, t)
    else:
        raw = np.frombuffer(body, "<i4", len(body) // 4)
    if raw is None or (fixed and len(raw) != count * (b + 2)):
        raise MeshError(f"face zone {zone} has an unexpected length")
    if fixed:
        r = raw.reshape(count, b + 2)
        return np.full(count, b, np.int64), r[:, :b].ravel(), r[:, b:]
    return _split_mixed(raw, count)


def _assemble(path, dim, pts, faces, cells, names, overlap=()):
    # The overlap faces of a non-conformal interface repeat the area of the two interface
    # zones, and often have no nodes: leave them out.  overlap = their first face numbers.
    faces = [f for f in faces if f[0] not in overlap and f[3].all()]
    if not pts or not faces:
        raise MeshError("no nodes and faces found: this is not a Fluent mesh or case file")
    pts.sort(key=lambda s: s[0])
    faces.sort(key=lambda s: s[0])
    cells.sort(key=lambda s: s[0])
    dim = dim or pts[0][1].shape[1]
    points = np.zeros((max(f - 1 + len(x) for f, x in pts), 3))
    for f, x in pts:
        points[f - 1:f - 1 + len(x), :x.shape[1]] = x

    def label(zid, default):
        return names.get(zid, (default, f"zone-{zid}"))

    face_zones, n0 = [], 0
    for _, zid, bc, n, _, _ in faces:
        kind, name = label(zid, BC_NAMES.get(bc, f"type-{bc}"))
        face_zones.append(Zone(zid, name, "interior" if kind == "internal" else kind,
                               n0, n0 + len(n), bc))
        n0 += len(n)
    sizes = np.concatenate([f[3] for f in faces])
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    nodes = np.concatenate([f[4] for f in faces]).astype(np.int64) - 1
    adj = np.concatenate([f[5] for f in faces]).astype(np.int64)

    # Renumber cells so they are contiguous, dropping inactive parents (type 32).
    active = [c for c in cells if c[2] != 32]
    if not active:
        active = [(1, 0, 1, np.zeros(int(adj.max()), np.int8))]
    remap = np.full(max(int(adj.max()), max(f - 1 + len(t) for f, _, _, t in cells or active)) + 1,
                    -1, np.int64)
    cell_zones, n0 = [], 0
    for f, zid, _, t in active:
        kind, name = label(zid, "fluid")
        remap[f:f + len(t)] = np.arange(n0, n0 + len(t))
        cell_zones.append(Zone(zid, name, kind, n0, n0 + len(t)))
        n0 += len(t)
    c0, c1 = remap[adj[:, 0]], remap[adj[:, 1]]
    if nodes.min() < 0 or nodes.max() >= len(points):
        raise MeshError("faces refer to nodes that are not in the file")
    if dim == 2 and (sizes != 2).any():
        raise MeshError("2D mesh with faces that are not edges")
    return FluentMesh(path, dim, points, offsets, nodes, c0, c1,
                      np.concatenate([c[3] for c in active]), face_zones, cell_zones)


def _read_h5(path):
    try:
        import h5py
    except ImportError as e:
        raise MeshError("reading .h5 files needs h5py:  pip install h5py") from e
    with h5py.File(path, "r") as h:
        if "meshes" not in h:
            raise MeshError("this HDF5 file holds no Fluent mesh")
        g = h["meshes"][sorted(h["meshes"], key=int)[0]]
        dim = int(g.attrs["dimension"][0])
        nf = int(g.attrs["faceCount"][0])

        def topology(grp):
            t = grp["zoneTopology"]
            raw = t["name"][0]
            nm = (raw.decode("utf-8", "replace") if isinstance(raw, bytes) else str(raw)).split(";")
            n = len(t["id"])
            kinds = t["zoneType"][:] if "zoneType" in t else np.zeros(n, int)
            return [(int(t["minId"][i]), int(t["maxId"][i]), int(t["id"][i]),
                     nm[i] if i < len(nm) else f"zone-{t['id'][i]}", int(kinds[i]))
                    for i in range(n)]

        pts = [(int(d.attrs["minId"][0]), d[:]) for d in g["nodes/coords"].values()]
        adj = np.zeros((nf, 2), np.int64)
        for k in (0, 1):
            for d in g[f"faces/c{k}"].values():
                s = int(d.attrs["minId"][0]) - 1
                adj[s:s + len(d), k] = d[:]
        secs = sorted(g["faces/nodes"].values(), key=lambda s: int(s.attrs["minId"][0]))
        sizes = np.concatenate([s["nnodes"][:] for s in secs]).astype(np.int64)
        flat = np.concatenate([s["nodes"][:] for s in secs]).astype(np.int64)
        off = np.concatenate([[0], np.cumsum(sizes)])

        names, faces, cells, overlap = {}, [], [], set()
        helper = g["faces/interface"].keys() if "faces/interface" in g else ()
        for lo, hi, zid, name, bc in topology(g["faces"]):
            names[zid] = (BC_NAMES.get(bc, f"type-{bc}"), name)
            if str(zid) in helper:
                overlap.add(lo)
            faces.append((lo, zid, bc, sizes[lo - 1:hi], flat[off[lo - 1]:off[hi]], adj[lo - 1:hi]))
        types = np.zeros(int(g.attrs["cellCount"][0]), np.int8)
        for s in g["cells/ctype"].values():
            lo, hi = int(s.attrs["minId"][0]), int(s.attrs["maxId"][0])
            types[lo - 1:hi] = s["cell-types"][:] if "cell-types" in s else s.attrs["elementType"][0]
        for lo, hi, zid, name, kind in topology(g["cells"]):
            names[zid] = ("solid" if kind == 17 else "fluid", name)
            cells.append((lo, zid, 32 if kind == 32 else 1, types[lo - 1:hi]))
    return _assemble(path, dim, pts, faces, cells, names, overlap)
