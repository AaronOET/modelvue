r"""Reader for the meshes inside ANSYS Workbench (Mechanical) projects.

When Mechanical solves, it writes the whole model as text to
    <project>_files/dp0/SYS/MECH/ds.dat
This module reads nodes, elements, bodies, supports,
loads, contacts and named selections from them.  It needs only numpy, not ANSYS.

    from modelvue.ansmsh.wb_mesh import read_mesh
    m = read_mesh(r"...\MECH\ds.dat")
    print(m.summary())
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

METRICS = ("Element quality", "Skewness (angles)", "Volume or area", "Longest / shortest edge")
SHAPES = ("tetrahedron", "pyramid", "wedge", "hexahedron", "triangle", "quadrilateral", "line",
          "point")
TET, PYR, WED, HEX, TRI, QUAD, LINE, POINT = range(8)

# ANSYS element type numbers.  Anything not listed is taken to be a 3D brick.
TETS = {87, 92, 98, 123, 187, 227, 232, 237, 285, 291}
PLANES = {13, 25, 29, 35, 42, 53, 55, 75, 77, 78, 82, 83, 121, 182, 183, 212, 213, 222, 223,
          230, 233, 238, 272, 273, 292, 293}
SHELLS = {28, 41, 43, 63, 93, 99, 131, 132, 157, 163, 181, 281}
LINES = {1, 3, 4, 8, 10, 11, 14, 16, 23, 31, 32, 33, 34, 37, 38, 39, 40, 44, 54, 68, 116, 151,
         153, 160, 161, 169, 171, 172, 175, 178, 180, 184, 188, 189, 208, 209, 214, 288, 289, 290}
SURFACES = {152, 154, 156, 170, 173, 174}
CONTACTS = {169, 170, 171, 172, 173, 174, 175, 176, 177}
FAMILY_NAMES = {14: "COMBIN", 21: "MASS", 169: "TARGE", 170: "TARGE", 184: "MPC", 188: "BEAM",
                189: "BEAM", 180: "LINK"}
# "/units" keyword -> (millimetres per length unit, pressure unit)
UNITS = {"SI": (1000.0, "Pa"), "MKS": (1000.0, "Pa"), "CGS": (10.0, "dyne/cm²"),
         "MPA": (1.0, "MPa"), "UMKS": (0.001, "MPa"), "BFT": (304.8, "psf"), "BIN": (25.4, "psi")}

# corner positions of each face, and for each face edge the position of its midside node
BRICK = (((0, 3, 2, 1), (11, 10, 9, 8)), ((4, 5, 6, 7), (12, 13, 14, 15)),
         ((0, 1, 5, 4), (8, 17, 12, 16)), ((1, 2, 6, 5), (9, 18, 13, 17)),
         ((2, 3, 7, 6), (10, 19, 14, 18)), ((3, 0, 4, 7), (11, 16, 15, 19)))
TETRA = (((0, 2, 1), (6, 5, 4)), ((0, 1, 3), (4, 8, 7)), ((1, 2, 3), (5, 9, 8)),
         ((2, 0, 3), (6, 7, 9)))
FLAT4 = (((0, 1, 2, 3), (4, 5, 6, 7)),)
FLAT3 = (((0, 1, 2), (3, 4, 5)),)


class MeshError(Exception):
    """The file holds no mesh this module can read."""


# ======================================================================
# the mesh
# ======================================================================
@dataclass
class Body:
    name: str
    etype: int
    material: int
    count: int


@dataclass
class Region:
    """A support, load, contact side or named selection: element faces plus loose nodes."""
    name: str
    kind: str
    faces: np.ndarray
    nodes: np.ndarray
    n_nodes: int
    shown: bool = True
    etype: int = 0
    values: list = field(default_factory=list)


class Mesh:
    """points in mm (mm = False if the file does not say its unit).

    Elements: elem_id, elem_type (186, 187 ...), elem_body, elem_shape.
    Faces are polygons in CSR form (offsets, nodes) that include midside nodes.
    Every solid element owns all its faces, so an inner face is stored twice;
    face_elem is the owner and face_other the element behind it, or -1.
    """

    def __init__(self, path):
        self.path = Path(path)
        self.title = ""
        self.unit, self.pressure_unit, self.mm = "", "", False
        self.bodies: list[Body] = []
        self.regions: list[Region] = []
        self._cache = {}

    n_elems = property(lambda s: len(s.elem_id))
    n_nodes = property(lambda s: len(s.used))
    length_unit = property(lambda s: "mm" if s.mm else "")

    @property
    def flat(self):
        """True for a 2D model in the XY plane."""
        return bool((self.elem_shape > HEX).all() and np.ptp(self.points[self.used, 2]) == 0)

    @property
    def bounds(self):
        p = self.points[self.used]
        return p.min(0), p.max(0)

    def metric(self, name):
        """One value per element (NaN for line and point elements)."""
        if "metrics" not in self._cache:
            self._cache["metrics"] = self._metrics()
        return self._cache["metrics"][name]

    @property
    def centroids(self):
        if "cen" not in self._cache:
            off, nod, own = self.offsets, self.nodes, self.face_elem
            e = np.concatenate([np.repeat(own, np.diff(off)),
                                np.repeat(self.line_elem, np.diff(self.line_offsets))])
            v = np.concatenate([nod, self.line_nodes])
            n = np.maximum(np.bincount(e, minlength=self.n_elems), 1)
            self._cache["cen"] = np.column_stack(
                [np.bincount(e, self.points[v, k], self.n_elems) / n for k in range(3)])
        return self._cache["cen"]

    def _metrics(self):
        """Quality from the corner nodes only (straight edges); volume from the curved shape."""
        n = self.n_elems
        nod = self.nodes[self.corner]
        size = np.add.reduceat(self.corner.astype(np.int64), self.offsets[:-1]) \
            if len(self.face_elem) else np.zeros(0, np.int64)
        off = np.concatenate([[0], np.cumsum(size)])
        face = np.repeat(np.arange(len(size)), size)
        nxt, prv = np.arange(len(nod)) + 1, np.arange(len(nod)) - 1
        nxt[off[1:] - 1], prv[off[:-1]] = off[:-1], off[1:] - 1
        p = self.points[nod]
        a, b = p[nxt] - p, p[prv] - p
        la, lb = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
        own = self.face_elem[face]

        def per_face(v):
            return np.bincount(face, v, len(size))

        mid = np.column_stack([per_face(p[:, k]) for k in range(3)]) / np.maximum(size, 1)[:, None]
        tri = np.cross(p - mid[face], p[nxt] - mid[face]) / 2
        area = np.column_stack([per_face(tri[:, k]) for k in range(3)])
        solid = self.elem_shape <= HEX
        ref = self.centroids[own]
        vol = np.bincount(own, np.einsum("ij,ij->i", (p + p[nxt] + mid[face]) / 3 - ref, tri) / 3, n)
        measure = np.where(solid, vol, np.bincount(self.face_elem, np.linalg.norm(area, axis=1), n))

        # element quality as Mechanical defines it: C V / sqrt((sum L^2)^3), or C A / sum L^2
        sq = np.bincount(own, la * la, n) / np.where(solid, 2, 1)   # solids: edge is in 2 faces
        const = np.array([124.70765802, 96.0, 62.35382905, 41.56921938, 6.92820323, 4.0, 0, 0])
        with np.errstate(all="ignore"):
            quality = const[self.elem_shape] * measure / np.where(solid, sq ** 1.5, sq)
            ang = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", a, b) / (la * lb), -1, 1)))
            ideal = np.where(size[face] == 3, 60.0, 90.0)
            sk = np.maximum((ang - ideal) / (180 - ideal), (ideal - ang) / ideal)
        skew, big, small = np.zeros(n), np.zeros(n), np.full(n, np.inf)
        np.maximum.at(skew, own, np.nan_to_num(sk, nan=1.0))
        np.maximum.at(big, own, la)
        np.minimum.at(small, own, la)
        with np.errstate(all="ignore"):
            out = dict(zip(METRICS, (quality, skew, self._true_measure(measure), big / small)))
        none = self.elem_shape >= LINE
        for v in out.values():
            v[none] = np.nan
        return out

    def _true_measure(self, straight):
        """Volume (area for 2D and shells) including the curvature given by midside nodes."""
        size = np.diff(self.offsets)
        full = np.zeros(self.n_elems, np.int64)
        total = np.zeros(self.n_elems)
        cen = self.centroids
        for k in (6, 8):
            f = np.flatnonzero(size == k)
            if not len(f):
                continue
            at = self.offsets[f][:, None] + np.arange(k)
            f = f[(self.corner[at] == (np.arange(k) % 2 == 0)).all(1)]
            at = self.offsets[f][:, None] + np.arange(k)
            own = self.face_elem[f]
            x = self.points[self.nodes[at]] - cen[own][:, None]
            solid = self.elem_shape[own] <= HEX
            part = np.zeros(len(f))
            for w, n, dr, ds in _face_rule(k):
                normal = np.cross(np.einsum("j,ijk->ik", dr, x), np.einsum("j,ijk->ik", ds, x))
                here = np.einsum("j,ijk->ik", n, x)
                part += w * np.where(solid, np.einsum("ij,ij->i", here, normal) / 3,
                                     np.linalg.norm(normal, axis=1))
            total += np.bincount(own, part, self.n_elems)
            full += np.bincount(own, minlength=self.n_elems)
        # elements without midside nodes on every face keep the straight-edged value
        curved = (full > 0) & (full == np.bincount(self.face_elem, minlength=self.n_elems))
        return np.where(curved, total, straight)

    def region_label(self, r):
        if not r.values:
            return r.name
        v = sorted(set(r.values))
        text = f"{v[0]:g} {self.pressure_unit}".strip() if len(v) == 1 else \
            f"{v[0]:g} to {v[-1]:g} {self.pressure_unit}".strip()
        return f"{r.name}: {text}"

    def shape_counts(self):
        k, n = np.unique(self.elem_shape, return_counts=True)
        return {SHAPES[i]: int(c) for i, c in zip(k, n)}

    def summary(self):
        lo, hi = self.bounds
        out = [self.title or self.path.name, f"  file      {self.path}",
               f"  nodes     {self.n_nodes:,}", f"  elements  {self.n_elems:,}  ("
               + ", ".join(f"{v:,} {k}" for k, v in self.shape_counts().items()) + ")",
               "  size      " + " x ".join(f"{v:.5g}" for v in hi - lo) + f" {self.length_unit}"]
        q = self.metric(METRICS[0])
        q = q[~np.isnan(q)]
        if len(q):
            out.append(f"  quality   min {q.min():.3f}, mean {q.mean():.3f}")
        out += ["  bodies"] + [f"    {b.name}  ({type_name(b.etype)}, material {b.material}, "
                               f"{b.count:,} elements)" for b in self.bodies]
        if self.regions:
            out += ["  supports, loads and selections"]
            out += [f"    {self.region_label(r)}  ({r.kind}, {len(r.faces):,} faces, "
                    f"{r.n_nodes:,} nodes)" for r in self.regions]
        return "\n".join(out)


def _face_rule(k):
    """Gauss points of a 6-node triangle or 8-node quadrilateral, nodes in polygon order:
    (weight, shape functions, d/dr, d/ds).  Exact for these faces."""
    if k == 6:
        r15 = 15 ** 0.5
        a, b = (6 - r15) / 21, (6 + r15) / 21
        rule = [(9 / 80, 1 / 3, 1 / 3)]
        for g, w in ((a, (155 - r15) / 2400), (b, (155 + r15) / 2400)):
            rule += [(w, g, g), (w, 1 - 2 * g, g), (w, g, 1 - 2 * g)]
        for w, r, s in rule:
            t = 1 - r - s
            yield (w, np.array([t * (2 * t - 1), 4 * r * t, r * (2 * r - 1), 4 * r * s,
                                s * (2 * s - 1), 4 * s * t]),
                   np.array([1 - 4 * t, 4 * (t - r), 4 * r - 1, 4 * s, 0, -4 * s]),
                   np.array([1 - 4 * t, -4 * r, 0, 4 * r, 4 * s - 1, 4 * (t - s)]))
        return
    g = 0.6 ** 0.5
    for r, wr in ((-g, 5 / 9), (0, 8 / 9), (g, 5 / 9)):
        for s, ws in ((-g, 5 / 9), (0, 8 / 9), (g, 5 / 9)):
            n, dr, ds = np.zeros(8), np.zeros(8), np.zeros(8)
            for i, (a, b) in zip((0, 2, 4, 6), ((-1, -1), (1, -1), (1, 1), (-1, 1))):
                n[i] = (1 + a * r) * (1 + b * s) * (a * r + b * s - 1) / 4
                dr[i] = a * (1 + b * s) * (2 * a * r + b * s) / 4
                ds[i] = b * (1 + a * r) * (a * r + 2 * b * s) / 4
            for i, b in ((1, -1), (5, 1)):
                n[i], dr[i], ds[i] = (1 - r * r) * (1 + b * s) / 2, -r * (1 + b * s), b * (1 - r * r) / 2
            for i, a in ((3, 1), (7, -1)):
                n[i], dr[i], ds[i] = (1 + a * r) * (1 - s * s) / 2, a * (1 - s * s) / 2, -s * (1 + a * r)
            yield wr * ws, n, dr, ds


def type_name(t):
    fam = FAMILY_NAMES.get(t) or ("CONTA" if t in CONTACTS else "SURF" if 151 <= t <= 156 else
                                  "PLANE" if t in PLANES else "SHELL" if t in SHELLS else
                                  "LINE" if t in LINES else "SOLID")
    return f"{fam}{t}"


# ======================================================================
# reading
# ======================================================================
BLOCK_END = re.compile(rb"^(?: *-1 *\r?$|[nN],)", re.M)
FIELD = re.compile(r"(\d*)([iIeEaA])(\d+)")


def _format(line):
    """'(1i9,3e20.9e3)' -> [(1, 'i', 9), (3, 'e', 20)]"""
    text = re.sub(r"\.\d+([eE]\d+)?", "", line)
    return [(int(n or 1), c.lower(), int(w)) for n, c, w in FIELD.findall(text)]


def _numbers(raw, dtype):
    """Array of fixed-width byte strings -> numbers; blank fields become 0."""
    raw = np.char.strip(raw)
    raw[raw == b""] = b"0"
    return raw.astype(np.float64).astype(dtype)


def _char_table(body):
    """Text block -> (lines, longest line) byte table, padded with blanks."""
    body = body.replace(b"\r", b"").strip(b"\n")
    if not body:
        return np.zeros((0, 0), np.uint8), np.zeros(0, int)
    raw = np.frombuffer(body + b"\n", np.uint8)
    end = np.flatnonzero(raw == 10)
    start = np.concatenate([[0], end[:-1] + 1])
    size = end - start
    if (size == size[0]).all():
        return raw.reshape(len(end), size[0] + 1)[:, :-1], size
    table = np.full((len(end), size.max()), 32, np.uint8)
    keep = raw != 10
    line = np.repeat(np.arange(len(end)), size)
    table[line, np.flatnonzero(keep) - start[line]] = raw[keep]
    return table, size


def _columns(table, first, count, width, dtype):
    need = first + count * width
    if table.shape[1] < need:
        table = np.pad(table, ((0, 0), (0, need - table.shape[1])), constant_values=32)
    part = np.ascontiguousarray(table[:, first:need])
    return _numbers(part.reshape(-1, width).view(f"S{width}").ravel(), dtype).reshape(-1, count)


def _read_nodes(fmt, body):
    table, _ = _char_table(body)
    (ni, _, wi), (_, _, wf) = fmt[0], fmt[1]
    ids = _columns(table, 0, 1, wi, np.int64)[:, 0]
    return ids, _columns(table, ni * wi, 3, wf, float)


def _read_elements(fmt, body, solid):
    """-> list of (element ids, types, materials, node table) with equal node counts"""
    per_line, _, w = fmt[0]
    table, size = _char_table(body)
    if not len(table):
        return []
    n_field = np.ceil(size / w).astype(int)
    v = _columns(table, 0, int(n_field.max()), w, np.int64)
    out = []
    if not solid:                               # id, type, real, material, section, nodes...
        for k in np.unique(n_field):
            if k > 5:
                r = v[n_field == k]
                out.append((r[:, 0], r[:, 1], r[:, 3], r[:, 5:k]))
        return out
    # material, type, real, section, csys, death, model, shape, node count, -, id, nodes...
    flat = v[np.arange(v.shape[1]) < n_field[:, None]]
    line_at = np.concatenate([[0], np.cumsum(n_field)])
    count = v[:, 8] if v.shape[1] > 8 else np.zeros(len(v), int)
    starts, i = [], 0
    count, lines = count.tolist(), len(v)
    while i < lines:                            # elements with many nodes continue on more lines
        starts.append(i)
        i += max(1, -(-(11 + count[i]) // per_line))
    head = line_at[np.array(starts)]
    n = flat[head + 8]
    for k in np.unique(n):
        h = head[n == k]
        if k > 0:
            if h[-1] + 11 + k > len(flat):
                raise MeshError("An element list ends early; the file may be incomplete.")
            r = flat[h[:, None] + np.arange(11 + k)]
            out.append((r[:, 10], r[:, 1], r[:, 0], r[:, 11:]))
    return out


def read_mesh(path) -> Mesh:
    """Read a ds.dat, or any .dat / .inp / .cdb with NBLOCK and EBLOCK sections."""
    data = Path(path).read_bytes()
    mesh = Mesh(path)
    etypes, variables, pressures = {}, {}, {}
    ids, xyz, blocks, comps = [], [], [], []
    caption, selected = "", None

    def number(text):
        text = text.strip().lower()
        try:
            return int(float(variables.get(text, text)))
        except (ValueError, OverflowError):
            return None

    pos, end = 0, len(data)

    def next_line():
        nonlocal pos
        stop = data.find(b"\n", pos)
        stop = end if stop < 0 else stop
        text = data[pos:stop].decode("utf-8", "replace").rstrip("\r")
        pos = stop + 1
        return text

    def block():
        nonlocal pos
        m = BLOCK_END.search(data, min(pos, end))
        if not m:
            raise MeshError("A node or element list has no end; the file may be incomplete.")
        body = data[pos:m.start()]
        pos = data.find(b"\n", m.start()) + 1 or end
        return body

    while pos < end:
        line = next_line()
        low = line.strip().lower()
        if low.startswith("/com"):
            text = line.split(",", 1)[-1]
            if "***" in text and text.strip(" *"):
                caption = text.strip(" *")
            continue
        args = low.split(",")
        cmd = args[0].strip()
        if cmd == "nblock":
            fmt = _format(next_line())
            i, x = _read_nodes(fmt, block())
            ids.append(i)
            xyz.append(x)
        elif cmd == "eblock":
            fmt = _format(next_line())
            solid = len(args) > 2 and args[2].strip().startswith("solid")
            for part in _read_elements(fmt, block(), solid):
                blocks.append((caption, solid, *part))
        elif cmd == "cmblock":
            name, kind, n = line.split(",")[1].strip(), args[2].strip(), number(args[3].split("!")[0])
            (per, _, w), = _format(next_line())[:1]
            rows = [next_line() for _ in range(-(-n // per))]
            table, _ = _char_table("\n".join(rows).encode())
            v = _columns(table, 0, per, w, np.int64).ravel()[:n] if n else np.zeros(0, np.int64)
            comps.append((caption, name, kind, _expand(v)))
        elif cmd == "etblock":
            next_line()
            table, _ = _char_table(block())
            for t, e in _columns(table, 0, 2, 9, np.int64):
                etypes[int(t)] = int(e)
        elif cmd == "et" and len(args) > 2:
            t, e = number(args[1]), re.sub(r"\D", "", args[2])
            if t is not None and e:
                etypes[t] = int(e)
        elif cmd == "*set" and len(args) > 2:
            variables[args[1].strip()] = args[2].split("!")[0].strip()
        elif re.fullmatch(r"[a-z_]\w*\s*=\s*\d+", low):
            k, v = low.split("=")
            variables[k.strip()] = v.strip()
        elif cmd == "/units" and len(args) > 1:
            mesh.unit = args[1].strip().upper()
        elif cmd == "/title":
            mesh.title = line.split(",", 1)[1].strip()
        elif cmd == "esel":
            by_type = len(args) > 4 and args[1].strip() == "s" and args[2].strip() == "type"
            selected = number(args[4]) if by_type else None
        elif cmd == "sf" and selected is not None and len(args) > 3 and args[2].strip() == "pres":
            try:
                pressures.setdefault(selected, []).append(float(args[3]))
            except ValueError:
                pass                            # a table, not one number

    if not ids or not blocks:
        raise MeshError(f"{Path(path).name} has no mesh in it (no NBLOCK / EBLOCK section).")
    _assemble(mesh, np.concatenate(ids), np.concatenate(xyz), blocks, comps, etypes, pressures)
    return mesh


def _expand(v):
    """Component lists write a run 5..9 as 5, -9."""
    if not (v < 0).any():
        return v
    out = []
    for x in v.tolist():
        if x < 0:
            out.extend(range(out[-1] + 1, -x + 1))
        else:
            out.append(x)
    return np.array(out, np.int64)


def _faces_of(conn, table):
    """Element node table -> [(row, polygon with midside nodes, corner flags), ...]"""
    for corners, mids in table:
        c = conn[:, list(corners)]
        k = len(corners)
        poly = np.zeros((len(conn), 2 * k), np.int64)
        poly[:, 0::2] = c
        if max(mids) < conn.shape[1]:
            m = conn[:, list(mids)]
            poly[:, 1::2] = np.where(m >= 0, m, c)
        else:
            poly[:, 1::2] = c
        # collapsed bricks repeat nodes: keep each run of equal nodes once
        live = poly != np.roll(poly, 1, axis=1)
        edge = c != np.roll(c, 1, axis=1)
        ok = edge.sum(1) >= 3
        is_corner = np.zeros(poly.shape, bool)
        is_corner[:, 0::2] = edge
        # the first of a run may sit on a midside position: compare with the corner set instead
        is_corner |= live & (poly[:, :, None] == c[:, None, :]).any(2)
        yield np.flatnonzero(ok), poly[ok], live[ok], (is_corner & live)[ok]


def _keys(offsets, nodes, corner):
    """Sorted corner nodes of each face, 4 columns padded with -1."""
    n = len(offsets) - 1
    face = np.repeat(np.arange(n), np.diff(offsets))[corner]
    v = nodes[corner]
    v = v[np.lexsort((v, face))]
    size = np.bincount(face, minlength=n)
    key = np.full((n, 4), -1, np.int64)
    at = np.arange(len(v)) - np.repeat(np.cumsum(size) - size, size)
    key[np.repeat(np.arange(n), size), np.minimum(at, 3)] = v
    return key


def _group(key):
    """Equal rows get equal numbers."""
    if not len(key):
        return np.zeros(0, np.int64)
    order = np.lexsort(key.T[::-1])
    s = key[order]
    new = np.concatenate([[0], (s[1:] != s[:-1]).any(1).cumsum()])
    out = np.empty(len(key), np.int64)
    out[order] = new
    return out


class _Csr:
    def __init__(self):
        self.size, self.nodes, self.corner, self.owner = [], [], [], []

    def add(self, owner, poly, live, corner):
        self.size.append(live.sum(1))
        self.nodes.append(poly[live])
        self.corner.append(corner[live])
        self.owner.append(owner)

    def arrays(self):
        def cat(x, t):
            return np.concatenate(x).astype(t) if x else np.zeros(0, t)
        off = np.concatenate([[0], np.cumsum(cat(self.size, np.int64))]).astype(np.int64)
        return off, cat(self.nodes, np.int64), cat(self.corner, bool), cat(self.owner, np.int64)


def _shape_table(etype, n):
    """Face table for an element type written with n nodes."""
    if etype in TETS:
        return TETRA if n >= 4 else None
    if etype in PLANES or etype in SHELLS or etype in SURFACES:
        return FLAT3 if n in (3, 6) else FLAT4 if n >= 4 else None
    if etype in LINES or etype == 21 or n < 8:
        return None
    return BRICK


def _assemble(mesh, ids, xyz, blocks, comps, etypes, pressures):
    ids, first = np.unique(ids, return_index=True)
    scale, mesh.pressure_unit = UNITS.get(mesh.unit, (1.0, ""))
    mesh.mm = mesh.unit in UNITS
    mesh.node_id, mesh.points = ids, xyz[first] * scale
    lookup = np.full(int(ids.max()) + 2, -1, np.int64)
    lookup[ids] = np.arange(len(ids))

    def index(v):
        """Node numbers -> rows of points; 0 (no midside node) becomes -1."""
        v = np.asarray(v)
        ok = (v > 0) & (v < len(lookup) - 1)
        out = np.where(ok, lookup[np.where(ok, v, 0)], -1)
        if ((out < 0) & (v > 0)).any():
            raise MeshError("An element uses a node that is not in the file.")
        return out

    eid, ety, ebody, eshape = [], [], [], []
    faces, lines, loads = _Csr(), _Csr(), []
    bodies, total = {}, 0
    for caption, solid, e, t, mat, nod in blocks:
        for tt in np.unique(t):
            sel = t == tt
            number = etypes.get(int(tt), 0)
            conn = index(nod[sel])
            quoted = re.search(r'"(.*)"', caption)
            name = quoted.group(1) if quoted else caption
            if number in CONTACTS or 151 <= number <= 156:
                loads.append((name or type_name(number), int(tt), number, conn))
                continue
            m = int(mat[sel][0])
            key = (caption, int(tt), m)
            if key not in bodies:
                bodies[key] = len(mesh.bodies)
                mesh.bodies.append(Body(name if quoted else f"{type_name(number)} (type {tt})",
                                        number, m, 0))
            b = bodies[key]
            n = len(conn)
            mesh.bodies[b].count += n
            table = _shape_table(number, conn.shape[1])
            own = np.arange(total, total + n)
            if table is None:
                k = 1 if conn.shape[1] == 1 or number == 21 else 2
                if k == 2:
                    # end nodes only; the third node of a beam is a midside or direction node
                    pair = conn[:, :2]
                    lines.add(own, pair, np.ones(pair.shape, bool), np.ones(pair.shape, bool))
                shape = np.full(n, LINE if k == 2 else POINT)
            else:
                for row, poly, live, corner in _faces_of(conn, table):
                    faces.add(own[row], poly, live, corner)
                corners = np.sort(conn[:, :8 if table is BRICK else 4 if table is not FLAT3 else 3])
                uniq = 1 + (np.diff(corners, axis=1) != 0).sum(1)
                if table in (BRICK, TETRA):
                    shape = np.select([uniq <= 4, uniq == 5, uniq <= 7], [TET, PYR, WED], HEX)
                else:
                    shape = np.where(uniq == 3, TRI, QUAD)
            eid.append(e[sel])
            ety.append(np.full(n, number))
            ebody.append(np.full(n, b))
            eshape.append(shape)
            total += n
    if not total:
        raise MeshError("The file has nodes but no structural elements.")
    names = [b.name for b in mesh.bodies]
    for i, b in enumerate(mesh.bodies):
        if names.count(b.name) > 1:
            b.name = f"{b.name} [{i + 1}]"
    mesh.elem_id, mesh.elem_type = np.concatenate(eid), np.concatenate(ety)
    mesh.elem_body, mesh.elem_shape = np.concatenate(ebody), np.concatenate(eshape)
    mesh.offsets, mesh.nodes, mesh.corner, mesh.face_elem = faces.arrays()
    mesh.line_offsets, mesh.line_nodes, _, mesh.line_elem = lines.arrays()
    mesh.used = np.unique(np.concatenate([mesh.nodes, mesh.line_nodes]))
    if not len(mesh.used):
        raise MeshError("The file has only point elements, so there is nothing to draw.")

    # pair up the two copies of each inner face
    nf = len(mesh.face_elem)
    key = _keys(mesh.offsets, mesh.nodes, mesh.corner)
    group = _group(key)
    solid = mesh.elem_shape[mesh.face_elem] <= HEX
    other = np.full(nf, -1, np.int64)
    order = np.flatnonzero(solid)
    order = order[np.argsort(group[order], kind="stable")]
    same = np.flatnonzero(group[order][1:] == group[order][:-1])
    a, b = order[same], order[same + 1]
    other[a], other[b] = mesh.face_elem[b], mesh.face_elem[a]
    mesh.face_other = other
    skin = np.flatnonzero(other < 0)

    # loads and contacts are given as extra surface elements: find the faces under them
    for name, tt, number, conn in loads:
        table = _shape_table(number, conn.shape[1])
        hit, missing = np.zeros(0, np.int64), np.unique(conn[conn >= 0])
        n_nodes = len(missing)
        if table is not None:
            csr = _Csr()
            for row, poly, live, corner in _faces_of(conn, table):
                csr.add(row, poly, live, corner)
            off, nod, cor, _ = csr.arrays()
            g = _group(np.vstack([key[skin], _keys(off, nod, cor)]))
            hit = skin[np.isin(g[:len(skin)], g[len(skin):])]
            missing = np.setdiff1d(missing, _nodes_of(mesh, hit))
        contact = number in CONTACTS
        same = [r for r in mesh.regions if (r.name, r.etype) == (name, number) and not contact]
        if same:                                # one load written as several blocks
            r = same[0]
            r.faces = np.union1d(r.faces, hit)
            r.nodes = np.union1d(r.nodes, missing)
            r.n_nodes = len(np.union1d(_nodes_of(mesh, r.faces), r.nodes))
        else:
            r = Region(name, type_name(number), hit, missing, n_nodes, not contact, number)
            mesh.regions.append(r)
        r.values += pressures.get(tt, [])
    is_skin = np.zeros(nf, bool)
    is_skin[skin] = True
    for caption, name, kind, v in comps:
        internal = name.startswith("_")
        if kind.startswith("elem"):
            f = np.flatnonzero(np.isin(mesh.elem_id[mesh.face_elem], v) & is_skin) \
                if nf else np.zeros(0, np.int64)
            loose, n_nodes = np.zeros(0, np.int64), len(_nodes_of(mesh, f))
        else:
            v = v[(v > 0) & (v < len(lookup) - 1)]
            v = lookup[v]
            v = np.unique(v[v >= 0])
            inside = np.zeros(len(ids), np.int64)
            inside[v] = 1
            f = np.zeros(0, np.int64)
            if nf:
                full = np.add.reduceat(inside[mesh.nodes], mesh.offsets[:-1]) == np.diff(mesh.offsets)
                f = np.flatnonzero(full & is_skin)
            loose, n_nodes = np.setdiff1d(v, _nodes_of(mesh, f)), len(v)
        quoted = re.search(r'"(.*)"', caption)
        label = (quoted.group(1) if quoted else caption or name) if internal else name
        if len(f) or len(loose):
            mesh.regions.append(Region(label, "nodes" if not kind.startswith("elem") else "elements",
                                       f, loose, n_nodes, internal))


def _nodes_of(mesh, faces):
    size = np.diff(mesh.offsets)[faces]
    return np.unique(mesh.nodes[gather(mesh.offsets, faces, size)])


def gather(offsets, rows, size):
    """Positions of all entries of the given CSR rows."""
    new = np.cumsum(size) - size
    return np.arange(int(size.sum())) + np.repeat(offsets[rows] - new, size)
