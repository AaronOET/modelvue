"""Grid of a Delft3D FM model: UGRID and older net files, and the lines and points of the MDU. Shared by dfm12msh and dfm23msh."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ._dflowfm import LINK_TYPE, MDU, bget, decode, find_ci, parse_ext_old, parse_ini, parse_pli, read_text, sections, to_float
from ._gridmesh import ORTHO, Feature, GridMesh, MeshError, faces_from_edges, polyline, polylines
from ._netcdf import NC3, open_nc
from .dfmvue23 import read_crs, read_obs, read_polyline_files, read_structures, split_files, vertical_info

BND = {"waterlevelbnd": "water level", "velocitybnd": "velocity", "dischargebnd": "discharge", "riemannbnd": "Riemann",
       "neumannbnd": "water level gradient", "qhbnd": "QH relation", "outflowbnd": "outflow",
       "normalvelocitybnd": "normal velocity", "tangentialvelocitybnd": "tangential velocity"}
BED_HOW = {1: "values at cell centres", 2: "lowest edge of the cell", 3: "lowest edge, edges mean of their nodes",
           4: "lowest edge, edges lowest of their nodes", 5: "lowest edge, edges highest of their nodes", 6: "mean of the nodes"}
QUALITY_NOTE = ("Orthogonality is the cosine of the angle between a cell edge and the line through the circumcentres beside it; smoothness is "
                "the ratio of the areas of two adjacent cells. The worst edge of each cell counts. The D-Flow FM manual advises an "
                "orthogonality of 0.01 or lower.")


# --------------------------------------------------------------------------- #
# NetCDF
# --------------------------------------------------------------------------- #
def values(nc, name, rec=None):
    """A variable as a numpy array, without the detour over lists of modelvue._netcdf; ``rec`` picks one record."""
    if not isinstance(nc, NC3):
        v = nc.ds.variables[name]
        return np.asarray(v[:] if rec is None else v[rec])
    v = nc.vars[name]
    if v["record"] and rec is None:
        return np.array(nc.read(name)).reshape(nc.shape(name))
    begin = v["begin"] + ((rec % max(nc.numrecs, 1)) * nc.recsize if v["record"] else 0)
    nc.f.seek(begin)
    raw = nc.f.read(v["count"] * v["size"])
    return np.frombuffer(raw, f">{v['code']}", v["count"]).astype(float if v["code"] in "fd" else np.int64).reshape(v["shape"][1 if v["record"] else 0:])


def _index(nc, name):
    """Connectivity counted from 0; -1 where empty."""
    v = values(nc, name).astype(np.int64)
    fill = nc.att(name, "_FillValue")
    start = int(nc.att(name, "start_index", 0) or 0)
    out = v - start
    out[(v < start) | (v == (fill if fill is not None else -999))] = -1
    return out


def _real(nc, name):
    v = values(nc, name).astype(float)
    fill = nc.att(name, "_FillValue")
    v[(v == -999) | (np.abs(v) > 1e30) | (v == (fill if fill is not None else np.nan))] = np.nan
    return v


def _csr(table):
    """Node table padded with -1 -> (offsets, nodes, rows with at least three nodes)."""
    ok = table >= 0
    size = ok.sum(1)
    rows = np.flatnonzero(size >= 3)
    ok[size < 3] = False
    return np.r_[0, np.cumsum(size[rows])].astype(np.int64), table[ok], rows


# --------------------------------------------------------------------------- #
# 1D network
# --------------------------------------------------------------------------- #
class Network:
    """Branches with their geometry; finds the place of (branch, chainage)."""

    def __init__(self, nc, net):
        V = nc.vars

        def strings(name):
            return nc.strings(name) if name in V else []
        self.node_xy = np.column_stack([values(nc, f"{net}_node_x"), values(nc, f"{net}_node_y")]).astype(float)
        self.node_id = strings(f"{net}_node_id")
        ends = _index(nc, f"{net}_edge_nodes").reshape(-1, 2)
        n = len(ends)
        self.id = strings(f"{net}_branch_id") or [str(k + 1) for k in range(n)]
        gx, gy, cnt = (f"{net}_geom_{k}" for k in ("x", "y", "node_count"))
        if gx in V and gy in V and cnt in V:
            xy = np.column_stack([values(nc, gx), values(nc, gy)]).astype(float)
            self.lines = np.split(xy, np.cumsum(values(nc, cnt).astype(np.int64))[:-1])
        else:
            self.lines = [self.node_xy[e] for e in ends]
        self.along = [np.r_[0, np.cumsum(np.linalg.norm(np.diff(xy, axis=0), axis=1))] for xy in self.lines]
        drawn = np.array([a[-1] for a in self.along])
        self.length = values(nc, f"{net}_edge_length").astype(float) if f"{net}_edge_length" in V else drawn
        self.row = {b.lower(): k for k, b in enumerate(self.id)}
        self.node_row = {b.lower(): k for k, b in enumerate(self.node_id)}

    def at(self, branch, chainage):
        """Coordinates; ``branch`` is a row and ``chainage`` one or more distances. A branch may have a length of its own."""
        a, xy = self.along[branch], self.lines[branch]
        s = np.asarray(chainage, float) * (a[-1] / self.length[branch] if self.length[branch] > 0 else 1)
        return np.column_stack([np.interp(s, a, xy[:, k]) for k in (0, 1)])

    def find(self, branch_id, chainage):
        k, s = self.row.get(str(branch_id).lower()), to_float(chainage)
        return None if k is None or s is None else self.at(k, [s])[0]


def _mesh1d(nc, m1, net):
    """(node coordinates, node ids, edges) of the computational 1D grid."""
    V = nc.vars
    coords = str(V[m1]["attrs"].get("node_coordinates", "")).split()
    bvar = next((c for c in coords if "branch" in c.lower() and c in V), None)
    ovar = next((c for c in coords if "offset" in c.lower() and c in V), None)
    x, y = f"{m1}_node_x", f"{m1}_node_y"
    branch = _index(nc, bvar).ravel() if bvar else None
    if x in V and y in V and np.isfinite(_real(nc, x)).all():
        xy = np.column_stack([values(nc, x), values(nc, y)]).astype(float)
    elif net and bvar and ovar:
        off, xy = values(nc, ovar).astype(float), np.empty((len(branch), 2))
        for b in np.unique(branch):
            xy[branch == b] = net.at(b, off[branch == b])
    else:
        return None
    ids = nc.strings(f"{m1}_node_id") if f"{m1}_node_id" in V else []
    edges = _index(nc, f"{m1}_edge_nodes").reshape(-1, 2) if f"{m1}_edge_nodes" in V else None
    if edges is None and branch is not None:
        k = np.flatnonzero(branch[1:] == branch[:-1])
        edges = np.column_stack([k, k + 1])
    return xy, ids, edges if edges is not None else np.empty((0, 2), np.int64)


# --------------------------------------------------------------------------- #
class Grid(GridMesh):
    network: Network | None = None
    zk = None                       # bed level at the nodes
    zc = None                       # bed level at the cells, as stored in the file


def _topology(nc):
    """Names of (1D network, 1D mesh, 2D mesh, links)."""
    net = m1 = m2 = link = None
    for k, v in nc.vars.items():
        role, a = v["attrs"].get("cf_role"), v["attrs"]
        nodes = str(a.get("node_coordinates", ""))
        if role == "mesh_topology_contact":
            link = link or k
        elif role == "mesh_topology" and a.get("topology_dimension") == 2:
            m2 = m2 or k
        elif role == "mesh_topology" and a.get("topology_dimension") == 1:
            if "branch" in nodes or "offset" in nodes or a.get("coordinate_space"):
                m1 = m1 or k
            else:
                net = net or k
    return net, m1, m2, link


def read_net(path, title=None, oned=True) -> Grid:
    """A net, map or geometry file. ``oned=False`` leaves the 1D network out."""
    path = Path(path)
    try:
        nc = open_nc(path)
    except (ValueError, OSError) as e:
        raise MeshError(str(e)) from None
    with nc:
        V = nc.vars
        net, m1, m2, link = _topology(nc)
        zk = zc = None
        source = ""
        if m2:
            a = V[m2]["attrs"]
            xn, yn = str(a.get("node_coordinates", f"{m2}_node_x {m2}_node_y")).split()[:2]
            xy = np.column_stack([values(nc, xn), values(nc, yn)]).astype(float)
            fn = a.get("face_node_connectivity") or f"{m2}_face_nodes"
            en = a.get("edge_node_connectivity") or f"{m2}_edge_nodes"
            if fn in V:
                table = _index(nc, fn)
                face_dim = a.get("face_dimension")
                if face_dim and V[fn]["dims"][0] != face_dim and V[fn]["dims"][-1] == face_dim:
                    table = table.T
                offsets, nodes, rows = _csr(table)
            elif en in V:
                offsets, nodes = faces_from_edges(xy, _index(nc, en).reshape(-1, 2))
                rows = None
            else:
                raise MeshError(f"{path.name}: the 2D mesh has neither faces nor edges")
            if f"{m2}_node_z" in V:
                zk = _real(nc, f"{m2}_node_z")
            for name in (f"{m2}_flowelem_bl", f"{m2}_face_z", f"{m2}_bldepth"):
                if name in V and rows is not None and zc is None:
                    z = _real(nc, name) if not V[name]["record"] else values(nc, name, -1).astype(float)
                    zc, source = (z[rows], name) if np.isfinite(z).any() else (None, "")
        elif "NetNode_x" in V:                                  # written before UGRID
            xy = np.column_stack([values(nc, "NetNode_x"), values(nc, "NetNode_y")]).astype(float)
            if "NetElemNode" in V:
                table = values(nc, "NetElemNode").astype(np.int64) - 1
                offsets, nodes, rows = _csr(np.where((table < 0) | (table >= len(xy)), -1, table))
            elif "NetLink" in V:
                ends = values(nc, "NetLink").astype(np.int64).reshape(-1, 2) - 1
                if "NetLinkType" in V:                          # 2 = 2D; the others are 1D or 1D2D
                    ends = ends[values(nc, "NetLinkType") == 2]
                offsets, nodes = faces_from_edges(xy, ends)
            else:
                raise MeshError(f"{path.name} has nodes but no links")
            zk = _real(nc, "NetNode_z") if "NetNode_z" in V else None
        elif net or m1:
            xy, offsets, nodes = np.empty((0, 2)), np.zeros(1, np.int64), np.empty(0, np.int64)
        else:
            raise MeshError(f"{path.name} holds no grid" if V.keys() - {"projected_coordinate_system", "wgs84"} else f"{path.name} is an empty grid")

        grid = Grid(path, title or path.name, "Delft3D FM", xy, offsets, nodes)
        grid.guide = {ORTHO: 0.01}
        grid.zk = zk if zk is not None and np.isfinite(zk).any() else None
        grid.zc = zc
        grid.bed_source = source
        grid.facts.append(("Net file", path.name))
        for name in ("projected_coordinate_system", "wgs84", "crs"):
            if name in V:
                a = V[name]["attrs"]
                epsg = str(a.get("epsg") or a.get("EPSG_code") or "").split(":")[-1]
                grid.facts.append(("Coordinates", " ".join(str(v) for v in (a.get("name"), f"(EPSG {epsg})" if epsg not in ("", "0") else "") if v)))
                grid.spherical = name == "wgs84" or epsg == "4326" or "latitude" in str(a.get("grid_mapping_name", ""))
                break
        if (net or m1) and oned:
            _add_1d(grid, nc, net, m1, link)
        elif net or m1:
            grid.warnings.append("this net also has a 1D network, which is not shown here: use dfm12msh")
    if not grid.n_cells and not grid.features:
        raise MeshError(f"{path.name} holds no cells")
    return grid


def _add_1d(grid, nc, net, m1, link):
    n = grid.network = Network(nc, net) if net else None
    one = _mesh1d(nc, m1, n) if m1 else None
    if n:
        seg, item = polylines(n.lines)
        grid.features.append(Feature("1D network", "Branches", "branch", segments=seg, item=item, labels=n.id))
        grid.facts.append(("Branches", f"{len(n.id):,}, {n.length.sum():,.0f} m in total"))
    if one:
        xy, ids, edges = one
        length = np.linalg.norm(xy[edges[:, 1]] - xy[edges[:, 0]], axis=1) if len(edges) else np.empty(0)
        if len(length) and not grid.spherical:
            grid.facts.append(("1D grid", f"{len(xy):,} nodes, spacing {length.min():.4g} to {length.max():.4g} m, mean {length.mean():.4g} m"))
        if not n:
            grid.features.append(Feature("1D network", "1D mesh", "edge", segments=xy[edges]))
        grid.features.append(Feature("1D network", "1D mesh nodes", "calculation point", points=xy, labels=ids))
    if n:
        grid.features.append(Feature("1D network", "Network nodes", "connection node", points=n.node_xy, labels=n.node_id, on=False))
    if link and one and grid.n_cells:
        pair = _index(nc, link).reshape(-1, 2)
        words = str(nc.vars[link]["attrs"].get("contact", "")).lower().replace(":", " ").split()
        if m1 and m1.lower() in words and words.index(m1.lower()) > 0:       # the 2D mesh comes first
            pair = pair[:, ::-1]
        kind = values(nc, f"{link}_contact_type").astype(np.int64) if f"{link}_contact_type" in nc.vars else np.zeros(len(pair), np.int64)
        ok = (pair >= 0).all(1) & (pair[:, 0] < len(one[0])) & (pair[:, 1] < grid.n_cells)
        if not ok.all():
            grid.warnings.append(f"{int((~ok).sum()):,} 1D2D links point outside the grid")
        for t in np.unique(kind[ok]):
            p = pair[ok & (kind == t)]
            grid.features.append(Feature("1D2D links", LINK_TYPE.get(int(t), f"type {t}").capitalize(), "1D2D link",
                                         segments=np.stack([one[0][p[:, 0]], grid.circumcentres[p[:, 1]]], axis=1)))


# --------------------------------------------------------------------------- #
# MDU
# --------------------------------------------------------------------------- #
def _cell_bed(grid, kind):
    """Bed level per cell the way D-Flow FM takes it from the net file (BedlevType, Conveyance2D < 1)."""
    if kind in (1, 2) or grid.zk is None:
        if grid.zc is not None:
            grid.bed, grid.bed_source = grid.zc, f"{grid.bed_source} in the net file"
        return
    z, row = grid.zk[grid.nodes], grid._local[0]
    if kind == 6:
        grid.bed = np.bincount(row, z, grid.n_cells) / np.diff(grid.offsets)
    else:
        a, b = z, z[grid._next()]
        edge = {4: np.minimum(a, b), 5: np.maximum(a, b)}.get(kind, (a + b) / 2)
        low = np.full(grid.n_cells, np.inf)
        np.minimum.at(low, row, edge)
        grid.bed = np.where(np.isnan(low) | np.isinf(low), np.nan, low)
    grid.bed_source = f"nodes of the net file, {BED_HOW.get(kind, BED_HOW[3])}"


def _text_points(path):
    """x y [name] rows of an .xyn / .xyz file."""
    rows = [ln.split() for ln in read_text(path).splitlines()]
    return [(to_float(r[0]), to_float(r[1])) for r in rows if len(r) >= 2 and to_float(r[0]) is not None and to_float(r[1]) is not None]


def _pli_feature(group, title, kind, lines, closed=False, on=True):
    good = [([(a, b) for a, b, *_ in p["_xy"] if a is not None and b is not None], p.get("name") or "") for p in lines]
    good = [(xy + xy[:1] if closed and xy and xy[0] != xy[-1] else xy, name) for xy, name in good if len(xy) >= 2]
    if not good:
        return None
    seg, item = polylines([xy for xy, _ in good])
    return Feature(group, title, kind, segments=seg, item=item, labels=[name for _, name in good], on=on)


def _boundaries(grid, mdu):
    out = []

    def add(quantity, name, folder):
        q = (quantity or "").lower()
        f = find_ci(mdu.dir, name) or find_ci(folder, name)
        if f is None:
            grid.warnings.append(f"boundary location file '{name}' not found")
            return
        kind = BND.get(q, quantity)
        for p in parse_pli(f):
            xy = [(a, b) for a, b, *_ in p["_xy"] if a is not None and b is not None]
            same = next((o for o in out if o.tip == f"{f.name}: {p['name']}"), None)
            if same:                                            # salinity, temperature ... on the same line
                same.type += f", {kind}"
            elif len(xy) >= 2:
                s = polyline(xy)
                out.append(Feature("Open boundaries", p["name"], kind, segments=s, labels=[p["name"]],
                                   item=np.zeros(len(s), np.int64), count=1, tip=f"{f.name}: {p['name']}"))
            elif xy:
                out.append(Feature("Open boundaries", p["name"], kind, points=xy, labels=[p["name"]], tip=f"{f.name}: {p['name']}"))

    old, new = mdu("external forcing", "ExtForceFile"), mdu("external forcing", "ExtForceFileNew")
    for name in filter(None, (old, new)):
        f = find_ci(mdu.dir, name)
        if f is None:
            grid.warnings.append(f"external forcing file '{name}' not found")
            continue
        if name == old:
            for e in parse_ext_old(f, f.parent):
                if e["QUANTITY"].lower().endswith("bnd") and e.get("FILENAME"):
                    add(e["QUANTITY"], e["FILENAME"], f.parent)
            continue
        blocks = parse_ini(f)
        nodes = {}
        for b in sections(blocks, "Boundary"):
            node = bget(b, "nodeId")
            if bget(b, "locationFile"):
                add(bget(b, "quantity"), bget(b, "locationFile"), f.parent)
            elif node and grid.network:
                k = grid.network.node_row.get(node.lower())
                if k is None:
                    grid.warnings.append(f"boundary node '{node}' is not in the network")
                else:
                    kind = BND.get((bget(b, "quantity") or "").lower(), bget(b, "quantity"))
                    nodes.setdefault(kind, []).append((grid.network.node_xy[k], node))
        for kind, rows in nodes.items():
            out.append(Feature("Open boundaries", f"1D nodes, {kind}", kind, points=[r[0] for r in rows], labels=[r[1] for r in rows]))
        if grid.network:
            _places(grid, "Sources", "Laterals", "lateral", [
                (bget(b, "id"), bget(b, "branchId"), bget(b, "chainage"), bget(b, "nodeId")) for b in sections(blocks, "Lateral")], out)
    return out


def _places(grid, group, title, kind, rows, out, on=True):
    """Points given as (label, branch, chainage[, node])."""
    pts, labels, lost = [], [], 0
    for label, branch, chainage, *node in rows:
        p = grid.network.find(branch, chainage) if branch else None
        if p is None and node and node[0]:
            k = grid.network.node_row.get(str(node[0]).lower())
            p = None if k is None else grid.network.node_xy[k]
        if p is not None:
            pts.append(p)
            labels.append(label or "")
        elif branch or (node and node[0]):
            lost += 1
    if pts:
        out.append(Feature(group, title, kind, points=pts, labels=labels, on=on))
    if lost:
        grid.warnings.append(f"{lost} {title.lower()} name a branch or node that is not in the network")


def _mdu_features(grid, mdu):
    out, warn, net = _boundaries(grid, mdu), grid.warnings, grid.network
    if net:
        for key, section, title, kind in (("CrossLocFile", "CrossSection", "Cross section locations", "cross section"),
                                          ("StorageNodeFile", "StorageNode", "Storage nodes", "storage node")):
            rows = []
            for name in split_files(mdu("geometry", key)):
                f = find_ci(mdu.dir, name)
                if f is None:
                    warn.append(f"{key} '{name}' not found")
                    continue
                rows += [(bget(b, "id"), bget(b, "branchId"), bget(b, "chainage"), bget(b, "nodeId")) for b in sections(parse_ini(f), section)]
            _places(grid, "1D network", title, kind, rows, out, on=False)
    by_type = {}
    for s in read_structures(mdu, warn):
        by_type.setdefault(s["type"] or "structure", []).append(s)
    for kind, rows in by_type.items():
        name = kind.capitalize() + ("s" if kind[-1:].isalpha() and not kind.endswith("s") else "")
        lines = [{"name": s["id"], "_xy": s["_xy"]} for s in rows if s.get("_xy")]
        f = _pli_feature("Dams and structures", name if lines else "", kind, lines)
        if f:
            out.append(f)
        if net:
            on_branch = [(s["id"], *s["location"].rsplit(" @ ", 1)) for s in rows if not s.get("_xy") and " @ " in s["location"]]
            _places(grid, "Dams and structures", f"{name} on branches", kind, on_branch, out)
    for key, section, group, title, kind, closed, on in (
            ("ThinDamFile", "geometry", "Dams and structures", "Thin dams", "thin dam", False, True),
            ("FixedWeirFile", "geometry", "Dams and structures", "Fixed weirs", "fixed weir", False, True),
            ("DryPointsFile", "geometry", "Outlines", "Dry areas", "polygon", True, True),
            ("GridEnclosureFile", "geometry", "Outlines", "Grid enclosure", "polygon", True, False),
            ("LandBoundaryFile", "geometry", "Outlines", "Land boundary", "line", False, False)):
        files = split_files(mdu(section, key))
        points = [f for f in files if f.lower().endswith(".xyz")]
        for name in points:
            f = find_ci(mdu.dir, name)
            pts = _text_points(f) if f else []
            if pts:
                out.append(Feature(group, "Dry points", "point", points=pts))
        if len(points) < len(files):
            r = read_polyline_files(mdu, key, section, [] if points else warn)
            f = _pli_feature(group, title, kind, r["polylines"], closed, on) if r else None
            if f:
                out.append(f)
    pts, labels = [], []
    for o in read_obs(mdu, warn):
        p = (o["x"], o["y"]) if o.get("x") is not None and o.get("y") is not None else \
            net.find(o.get("branch"), o.get("chainage")) if net and o.get("branch") else None
        if p is not None:
            pts.append(p)
            labels.append(o["name"] or "")
    if pts:
        out.append(Feature("Observation", "Observation points", "observation point", points=pts, labels=labels))
    f = _pli_feature("Observation", "Cross sections", "observation cross section", read_crs(mdu, warn))
    if f:
        out.append(f)
    return out


def read_model(path, oned=True) -> Grid:
    """The grid of an .mdu, with everything on it, or of a net / map file."""
    path = Path(path)
    if path.suffix.lower() == ".nc":
        grid = read_net(path, oned=oned)
        if grid.zc is not None:
            grid.bed = grid.zc
        else:
            _cell_bed(grid, 3)
        return grid
    mdu = MDU(path)
    name = mdu("geometry", "NetFile")
    if not name:
        raise MeshError(f"{path.name} names no NetFile")
    f = find_ci(path.parent, name)
    if f is None:
        raise MeshError(f"net file '{name}' not found beside {path.name}")
    grid = read_net(f, path.stem, oned)
    grid.path = path
    kind = int(to_float(mdu("geometry", "BedlevType"), 3) or 3)
    _cell_bed(grid, kind)
    if grid.bed is None and grid.n_cells:
        uni = to_float(mdu("geometry", "Bedlevuni"), -5.0)
        fields = mdu("geometry", "IniFieldFile") or mdu("external forcing", "ExtForceFile")
        grid.facts.append(("Bed level", f"not in the net file; {'see the initial fields' if fields else f'uniform {uni:g} m (Bedlevuni)'}"))
    grid.facts.append(("Bed level type", decode(mdu, "geometry", "BedlevType", "3")))
    grid.layers = [(k, v) for k, v in vertical_info(mdu).items()
                   if k in ("mode", "Layertype", "SigmaGrowthFactor", "relative_thickness", "note", "DzTop", "FloorLevTopLay", "DzTopUniAboveZ",
                            "NumTopSig", "NumTopSigUniform", "ZlayBot", "ZlayTop", "StretchType", "StretchCoef")]
    grid.layers = [({"mode": "Layers", "relative_thickness": "Layer thickness"}.get(k, k), v) for k, v in grid.layers]
    grid.features += _mdu_features(grid, mdu)
    return grid


def pick(files):
    """Models of one folder; net files only where no model uses them. Output and partitions are left out."""
    mdus = [f for f in files if f.suffix.lower() == ".mdu" and "_interpreted" not in f.name.lower()]
    used = {str(MDU(f)("geometry", "NetFile") or "").replace("\\", "/").rsplit("/", 1)[-1].lower() for f in mdus}
    return mdus + [f for f in files if f.name.lower().endswith("_net.nc") and f.name.lower() not in used]
