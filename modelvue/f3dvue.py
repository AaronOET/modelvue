"""
modelvue.f3dvue - Read a FLOW-3D simulation and show its configuration.

Parses the solver input file (prepin.<name>, Fortran namelists): title and notes,
physics (gravity, viscosity, turbulence), fluid properties, mesh blocks, mesh
boundary conditions, geometry components (STL files, primitives), fluid regions
(initial conditions), baffles / flux planes, output requests and numerical options.
STL files are read for their triangle count and extent, and drawn in a side
view of the domain together with the mesh, the initial water and the boundaries.

If the simulation has run, it also reads the text output the solver leaves next to
prepin: report.<name> (cell counts, boundaries, completion), hd3msg.<name> or
<name>.simHist (time step, fluid volume, volume error per short print),
hd3out.<name> (solver timing), hd3opt.<name> (solver options in effect) and
g_flsgrf*.<name> (the catalogue of the result file flsgrf: output times and the
spatial / history variables it holds). The binary flsgrf file itself is not read.
Standard library only.

Usage
-----
    f3dvue  path/to/prepin.Ogee_Weir_001
    f3dvue  path/to/simulation_folder       # every prepin.* in the folder (and below)
    f3dvue  workspace --sim Ogee_Weir_001   # one simulation of many
    f3dvue  prepin.Ogee_Weir_001 --all      # terminal: every namelist parameter
    f3dvue  prepin.Ogee_Weir_001 --json config.json
    f3dvue  prepin.Ogee_Weir_001 --html     # webpage only, opens in the browser
    f3dvue  prepin.Ogee_Weir_001 --html report.html --no-browser
"""
from __future__ import annotations

import argparse
import json
import math
import re
import struct
import sys
from pathlib import Path

from ._common import _blk, _e, _kv, _table, _two, h1, h2, row, strip_private
from ._report import PALETTE, MapFrame, g, legend, page, read_text, svg_lines, text_table, write_page

FACES = ["Xmin", "Xmax", "Ymin", "Ymax", "Zmin", "Zmax"]
# ibct codes of the mesh boundaries; report.<name> states the type in words when the simulation has run
BC_TYPES = {0: "symmetry", 1: "symmetry", 2: "wall", 3: "continuative", 4: "periodic", 5: "specified pressure",
            6: "specified velocity", 7: "grid overlay", 8: "outflow", 9: "wave", 10: "volume flow rate"}
TURBULENCE = {0: "none", 1: "Prandtl mixing length", 2: "one-equation (k)", 3: "two-equation k-epsilon",
              4: "RNG k-epsilon", 5: "large eddy simulation", 6: "k-omega"}
APPLICATION = {1: "general", 2: "hydraulics", 3: "coastal", 4: "casting", 5: "microfluidics"}
# per-face boundary arrays that only matter for models this reader does not describe
BC_SKIP = {"cncbct", "rsatbct", "ctlsgbct", "ctlssbct", "c0spngbc", "c1spngbc", "uspngbc", "vspngbc", "wspngbc",
           "rwall", "gam", "hnwave", "iwavebc"}
BC_LABELS = {"flhtbct": "fluid elevation", "pbct": "pressure", "ubct": "x-velocity", "vbct": "y-velocity",
             "wbct": "z-velocity", "fbct": "fluid fraction", "tbct": "temperature", "flbct": "flow rate",
             "tkebct": "turbulent energy", "dtkebct": "turbulent dissipation", "ihpbct": "pressure option"}
STL_MAX_BYTES = 400 * 1024 * 1024


# --------------------------------------------------------------------------- #
# Fortran namelists
# --------------------------------------------------------------------------- #
_NL_KEY = re.compile(r"'(?:[^']|'')*'|\"[^\"]*\"|(?P<key>[A-Za-z_]\w*)\s*(?:\((?P<idx>[^)=]*)\))?\s*=")
_NL_VAL = re.compile(r"'((?:[^']|'')*)'|\"([^\"]*)\"|([^,\s]+)")


def _conv(t: str):
    s = t.strip()
    low = s.lower()
    if low in (".true.", "t", ".t."):
        return True
    if low in (".false.", "f", ".f."):
        return False
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(low.replace("d", "e"))
    except ValueError:
        return s


def _nl_value(text: str):
    vals = []
    for m in _NL_VAL.finditer(text):
        if m.group(1) is not None:
            vals.append(m.group(1).replace("''", "'").strip())
        elif m.group(2) is not None:
            vals.append(m.group(2).strip())
        else:
            rep = re.fullmatch(r"(\d+)\*(.+)", m.group(3))
            if rep:
                vals += [_conv(rep.group(2))] * min(int(rep.group(1)), 1000)
            else:
                vals.append(_conv(m.group(3)))
    if not vals:
        return ""
    return vals[0] if len(vals) == 1 else vals


class Namelist:
    """One namelist group: ``items`` is a list of (key, index tuple or None, value); keys are lower case."""

    def __init__(self, name: str, body: str):
        self.name = name
        self.items = []
        ms = [m for m in _NL_KEY.finditer(body) if m.group("key")]
        for i, m in enumerate(ms):
            end = ms[i + 1].start() if i + 1 < len(ms) else len(body)
            idx = None
            if m.group("idx") is not None:
                try:
                    idx = tuple(int(x) for x in m.group("idx").split(",") if x.strip())
                except ValueError:
                    idx = (m.group("idx").strip(),)
            self.items.append((m.group("key").lower(), idx, _nl_value(body[m.end():end].rstrip().rstrip(","))))

    def get(self, key, default=None):
        for k, idx, v in self.items:
            if k == key and idx is None:
                return v
        return default

    def arr(self, key) -> dict:
        return {idx: v for k, idx, v in self.items if k == key and idx is not None}

    def at(self, key, *idx, default=None):
        return self.arr(key).get(tuple(idx), default)

    def keys_with_index(self, pos: int, value: int) -> dict:
        """Every indexed entry whose index number ``pos`` (0-based, counted from the end with -1) is ``value``."""
        return {(k, idx): v for k, idx, v in self.items if idx and len(idx) > abs(pos) - (pos < 0) and idx[pos] == value}

    def as_rows(self):
        return [(k + (f"({', '.join(map(str, idx))})" if idx else ""), v) for k, idx, v in self.items if k != "remark"]


def parse_namelists(text: str) -> tuple[str, list[Namelist], str]:
    """Return (text before the first group, groups, text after the last group)."""
    lines = text.splitlines()
    head, groups, tail = [], [], []
    i, seen = 0, False
    while i < len(lines):
        m = re.match(r"^\s*&(\w+)\s*(.*)$", lines[i])
        if not m:
            (tail if seen else head).append(lines[i])
            i += 1
            continue
        seen = True
        tail = []
        name, body = m.group(1), [m.group(2)]
        i += 1
        while i < len(lines) and not re.match(r"^\s*(/|&end)\s*$", lines[i], re.I):
            body.append(lines[i])
            i += 1
        i += 1
        groups.append(Namelist(name, "\n".join(body)))
    return "\n".join(head), groups, "\n".join(tail)


def _group(groups, name) -> Namelist | None:
    return next((gr for gr in groups if gr.name.lower() == name.lower()), None)


def _groups(groups, name) -> list[Namelist]:
    return [gr for gr in groups if gr.name.lower() == name.lower()]


def _num(v, default=None):
    if isinstance(v, bool):
        return default
    if isinstance(v, (int, float)):
        return float(v)
    try:
        return float(str(v).strip().lower().replace("d", "e"))
    except (TypeError, ValueError):
        return default


def _f(v, nd=4):
    return g(v, nd) if isinstance(v, (int, float)) and not isinstance(v, bool) else ("" if v is None else str(v))


# --------------------------------------------------------------------------- #
# prepin components
# --------------------------------------------------------------------------- #
def read_meshes(groups) -> list[dict]:
    out = []
    for k, m in enumerate(_groups(groups, "MESH"), 1):
        b = {"block": k, "name": m.get("meshname") or f"Mesh block {k}", "size": _num(m.get("size"))}
        for ax in "xyz":
            pts = [(_num(v), idx[0]) for idx, v in sorted(m.arr("p" + ax).items())]
            pts = [p for p, _ in pts if p is not None]
            b[ax + "planes"] = pts
            b[ax + "min"], b[ax + "max"] = (min(pts), max(pts)) if pts else (None, None)
            n = m.get(f"n{ax}celt")
            seg = m.arr(f"n{ax}cell")
            if n is None and seg:
                n = sum(int(_num(v, 0)) for v in seg.values())
            if n is None and b["size"] and pts:
                n = max(1, round((max(pts) - min(pts)) / b["size"]))
            b["n" + ax] = int(n) if isinstance(n, (int, float)) else None
        b["cells"] = (b["nx"] * b["ny"] * b["nz"]) if None not in (b["nx"], b["ny"], b["nz"]) else None
        b["rank"] = m.get("mesh_rank")
        out.append(b)
    return out


def read_boundaries(bc: Namelist | None, nblocks: int) -> list[dict]:
    if bc is None:
        return []
    out = []
    times = [(_num(v), idx[0]) for idx, v in sorted(bc.arr("timbct").items())]
    for blk in range(1, max(nblocks, 1) + 1):
        for fi, face in enumerate(FACES):
            n = (blk - 1) * 6 + fi + 1
            code = bc.at("ibct", n)
            d = {"block": blk, "face": face, "index": n, "code": code,
                 "type": BC_TYPES.get(code if isinstance(code, int) else 1, f"code {code}"), "values": {}}
            for k, idx, v in bc.items:
                if not idx or k in BC_SKIP or k == "ibct":
                    continue
                if len(idx) == 1 and idx[0] == n and k.endswith(("bct", "bc")):
                    d["values"][k] = v
                elif len(idx) == 2 and idx[1] == n:  # (time, boundary)
                    d["values"].setdefault(k, {})[idx[0]] = v
            series = {}
            for k, v in list(d["values"].items()):
                if isinstance(v, dict):
                    pts = sorted(v.items())
                    if len(pts) == 1:
                        d["values"][k] = pts[0][1]
                    else:
                        series[k] = [(next((t for t, i in times if i == ti), None), val) for ti, val in pts]
                        d["values"][k] = f"{len(pts)} values in time"
            d["series"] = series
            out.append(d)
    return out


def _bc_text(d) -> str:
    v = d["values"]
    parts = []
    for k in ("flhtbct", "pbct", "ubct", "vbct", "wbct", "flbct", "tbct"):
        if k in v and v[k] not in ("", None):
            parts.append(f"{BC_LABELS.get(k, k)} {_f(v[k])}")
    if "fbct" in v and d["code"] in (5, 6) and "flhtbct" not in v:
        parts.append(f"fluid fraction {_f(v['fbct'])}")
    return ", ".join(parts)


def read_stl(path: Path, nbins=300) -> dict:
    """Triangle count, extent and an x-z / x-y envelope (per x bin: min / max z and y) of an STL file."""
    info = {"file": path.name, "size_kb": round(path.stat().st_size / 1024, 1)}
    if path.stat().st_size > STL_MAX_BYTES:
        info["note"] = "too large to read"
        return info
    data = path.read_bytes()
    pts = []
    if len(data) >= 84 and len(data) == 84 + 50 * struct.unpack("<I", data[80:84])[0]:
        info["format"] = "binary"
        info["header"] = data[:80].decode("latin-1", "replace").strip(" \x00\r\n")
        n = struct.unpack("<I", data[80:84])[0]
        info["triangles"] = n
        for t in struct.iter_unpack("<12fH", data[84:84 + 50 * n]):
            pts.append((t[3], t[4], t[5]))
            pts.append((t[6], t[7], t[8]))
            pts.append((t[9], t[10], t[11]))
    else:
        info["format"] = "ASCII"
        text = data.decode("latin-1", "replace")
        m = re.match(r"\s*solid\s*(.*)", text)
        info["header"] = m.group(1).strip()[:80] if m else ""
        for m in re.finditer(r"vertex\s+(\S+)\s+(\S+)\s+(\S+)", text):
            try:
                pts.append((float(m.group(1)), float(m.group(2)), float(m.group(3))))
            except ValueError:
                pass
        info["triangles"] = len(pts) // 3
    if not pts:
        return info
    xs, ys, zs = zip(*pts)
    info["bbox"] = [min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)]
    x0, x1 = info["bbox"][0], info["bbox"][1]
    w = (x1 - x0) / nbins or 1.0
    zlo, zhi, ylo, yhi = [math.inf] * nbins, [-math.inf] * nbins, [math.inf] * nbins, [-math.inf] * nbins
    for x, y, z in pts:
        i = min(nbins - 1, int((x - x0) / w))
        if z < zlo[i]:
            zlo[i] = z
        if z > zhi[i]:
            zhi[i] = z
        if y < ylo[i]:
            ylo[i] = y
        if y > yhi[i]:
            yhi[i] = y
    info["_env"] = {"x": [x0 + (i + 0.5) * w for i in range(nbins)], "zlo": _fill(zlo), "zhi": _fill(zhi),
                    "ylo": _fill(ylo), "yhi": _fill(yhi), "x0": x0, "x1": x1}
    return info


def _fill(v):
    """Interpolate the empty (inf) bins of an envelope."""
    known = [i for i, a in enumerate(v) if math.isfinite(a)]
    if not known:
        return v
    out = list(v)
    for i in range(len(v)):
        if math.isfinite(out[i]):
            continue
        lo = max((k for k in known if k < i), default=None)
        hi = min((k for k in known if k > i), default=None)
        if lo is None:
            out[i] = v[hi]
        elif hi is None:
            out[i] = v[lo]
        else:
            out[i] = v[lo] + (v[hi] - v[lo]) * (i - lo) / (hi - lo)
    return out


def _transform(o: Namelist, k: int) -> dict:
    t = {}
    for key in ("magn", "magnx", "magny", "magnz"):
        v = _num(o.at(key, k))
        if v is not None and v != 1:
            t[key] = v
    for key in ("rotx", "roty", "rotz", "trnx", "trny", "trnz"):
        v = _num(o.at(key, k))
        if v:
            t[key] = v
    return t


def read_components(o: Namelist | None, folder: Path, warnings: list) -> list[dict]:
    if o is None:
        return []
    comps = {}
    for (idx,), name in sorted(o.arr("obsid").items()):
        props = {}
        for key, lab in (("rough", "roughness"), ("rcman", "Manning n"), ("opor", "porosity"), ("imo", "moving (imo)"),
                         ("ifob", "type (ifob)"), ("tobs", "time-dependent (tobs)")):
            v = o.at(key, idx)
            if v not in (None, "", 0, 0.0) or key in ("rough",):
                props[lab] = v
        comps[idx] = {"index": idx, "name": name, "props": props, "subs": []}
    for (k,), c in sorted(o.arr("iob").items()):
        comp = comps.setdefault(c, {"index": c, "name": f"Component {c}", "props": {}, "subs": []})
        s = {"index": k, "name": o.at("subcmpid", k) or f"Subcomponent {k}", "transform": _transform(o, k)}
        stl = o.at("fstl", k)
        box = [_num(o.at(key, k)) for key in ("xl", "xh", "yl", "yh", "zl", "zh")]
        if stl:
            s["kind"] = "STL"
            s["file"] = stl
            p = Path(stl) if Path(stl).is_absolute() else folder / stl
            if not p.exists():
                p = folder / Path(str(stl).replace("\\", "/")).name
            if p.exists():
                try:
                    s["stl"] = read_stl(p)
                except (OSError, struct.error) as e:
                    warnings.append(f"STL file {stl}: {e}")
            else:
                warnings.append(f"subcomponent '{s['name']}': STL file {stl} not found")
        elif any(v is not None for v in box):
            s["kind"] = "box"
            s["box"] = box
        else:
            s["kind"] = "primitive / function"
        if o.at("ioh", k) == 1:
            s["hole"] = True
        comp["subs"].append(s)
    return [comps[k] for k in sorted(comps)]


def read_fluid_regions(fl: Namelist | None) -> dict:
    if fl is None:
        return {}
    regions = []
    for (k,), _ in sorted(fl.arr("freg").items()):
        r = {"index": k, "name": fl.at("fluidregionname", k) or f"Region {k}", "fraction": fl.at("freg", k)}
        r["bounds"] = {key: _num(fl.at(key, k)) for key in ("fxl", "fxh", "fyl", "fyh", "fzl", "fzh") if fl.at(key, k) is not None}
        quad = {key: _num(fl.at(key, k)) for key in ("fcx2", "fcx", "fcxy", "fcxz", "fcy2", "fcy", "fcyz", "fcz2", "fcz", "fcrxy")}
        r["box_only"] = not any(quad.values()) and (_num(fl.at("fcc", k), 0) or 0) <= 0
        r["function"] = {k2: v for k2, v in quad.items() if v}
        if _num(fl.at("fcc", k)):
            r["function"]["fcc"] = _num(fl.at("fcc", k))
        for key in ("ureg", "vreg", "wreg", "preg", "treg"):
            v = fl.at(key, k)
            if v is not None and _num(v, -1e30) > -1e29:
                r[key] = v
        regions.append(r)
    return {"global_level": _num(fl.get("flht")), "init_type": fl.get("iflinittyp"),
            "velocity": [fl.get("ui", 0), fl.get("vi", 0), fl.get("wi", 0)], "regions": regions,
            "droplet_sources": fl.get("ndrop", 0)}


def read_baffles(bf: Namelist | None) -> list[dict]:
    if bf is None:
        return []
    out = []
    n = int(_num(bf.get("nbafs"), 0) or 0)
    idxs = sorted({idx[-1] for k, idx, v in bf.items if idx} | set(range(1, n + 1)))
    for i in idxs[:max(n, 0)] if n else idxs:
        vals = {k: v for (k, idx), v in bf.keys_with_index(-1, i).items()}
        name = vals.pop("bafid", None) or vals.pop("bafname", None) or f"Baffle {i}"
        flux = vals.get("ibaffl") or vals.get("ifbaf")
        out.append({"index": i, "name": name, "flux_plane": bool(flux), "values": vals})
    return out


def read_tables(tail: str) -> list[dict]:
    out = []
    for m in re.finditer(r"^#(\w+\(\d+\))\s*$(.*?)^#end \1", tail, re.M | re.S):
        rows = [ln.split() for ln in m.group(2).splitlines() if ln.strip()]
        rows = [[_num(c) for c in r] for r in rows]
        rows = [r for r in rows if r and None not in r]
        if rows:
            out.append({"name": m.group(1), "points": len(rows), "x": [r[0] for r in rows], "y": [r[1] for r in rows if len(r) > 1]})
    return out


# --------------------------------------------------------------------------- #
# Run output
# --------------------------------------------------------------------------- #
_PROG = re.compile(r"^\s*(?:2\d\d)?\s*([-+]?\d\.\d+E[-+]\d+)\s+(\d+)\s+(\S+)\s+(\S+)/(\w+)\s+(\d+)\s+(\S+)\s+(.*)$")


def read_progress(path: Path) -> dict:
    """The short-print table of hd3msg.<name> or <name>.simHist."""
    rows, msgs, seen = [], [], set()
    text = read_text(path)
    for ln in text.splitlines():
        m = _PROG.match(ln)
        if m:
            rest = m.group(8).split()
            fluid = []
            for t in rest:
                if ":" in t:
                    break
                fluid.append(_num(t))
            el = next((t for t in rest if ":" in t), "")
            r = {"t": _num(m.group(1)), "cycle": int(m.group(2)), "dt": _num(m.group(3)), "dt_stbl": _num(m.group(4)),
                 "code": m.group(5), "iter": int(m.group(6)), "res": _num(m.group(7)), "elapsed": el}
            if len(fluid) >= 3:
                r["volume"], r["loss_pct"], r["fill"] = fluid[0], fluid[1], fluid[2]
            rows.append(r)
            continue
        s = re.sub(r"^\d{3}", "", ln).strip()
        if re.search(r"\b(warning|error|caution|abort|terminated|stopped)\b", s, re.I) and s not in seen:
            seen.add(s)
            msgs.append(s)
    return {"file": path.name, "rows": rows, "messages": msgs, **_completion(re.sub(r"(?m)^2\d\d", "", text))}


def _section(text, start_pat, stop_pat=None, max_lines=60):
    m = re.search(start_pat, text, re.M)
    if not m:
        return []
    lines = text[m.end():].splitlines()[1:]
    out = []
    for ln in lines[:max_lines]:
        if stop_pat and re.search(stop_pat, ln):
            break
        out.append(ln)
    return out


def read_report(path: Path) -> dict:
    text = read_text(path)
    r = {"file": path.name}
    m = re.search(r"hydr3d\s+version\s+(.+)", text)
    if m:
        r["solver"] = " ".join(m.group(1).split())
    m = re.search(r"Simulated application\s*:\s*(\S+)", text)
    if m:
        r["application"] = m.group(1)
    blocks = []
    for m in re.finditer(r"mesh block\s+(\d+) summary:(.*?)(?=mesh block\s+\d+ summary:|\*{5})", text, re.S):
        b = {"block": int(m.group(1))}
        for d in re.finditer(r"([xyz]) direction: # of real cells =\s*(\d+)\s+smallest cell\s*=\s*(\S+)\s+largest cell\s*=\s*(\S+)",
                             m.group(2)):
            b["n" + d.group(1)] = int(d.group(2))
            b["d" + d.group(1)] = (_num(d.group(3)), _num(d.group(4)))
        blocks.append(b)
    r["mesh_blocks"] = blocks
    m = re.search(r"total requested number of cells in all blocks:\s*(\d+)", text)
    r["requested_cells"] = int(m.group(1)) if m else None
    cells = {}
    for ln in _section(text, r"^\s*cell summary:", r"summary of mesh boundaries|^\s*\*{5}", 30):
        m = re.match(r"^\s*(.+?)\s*=\s*(\d+)\s*$", ln)
        if m:
            cells[m.group(1).strip()] = int(m.group(2))
    r["cells"] = cells
    cad = {}
    for m in re.finditer(r"^\s*transformed cad data min/max ([xyz]) coordinates =\s*(\S+),\s*(\S+)", text, re.M):
        cad.setdefault(m.group(1), []).append((_num(m.group(2)), _num(m.group(3))))
    r["cad_extent"] = cad
    bnd = {}
    for m in re.finditer(r"summary of mesh boundaries for mesh block\s+(\d+)\s*\*+\s*\*+(.*?)(?=\n\s*\n\s*\n|\Z)", text, re.S):
        faces, cur = {}, None
        for ln in m.group(2).splitlines():
            fm = re.match(r"^\s*(Xmin|Xmax|Ymin|Ymax|Zmin|Zmax):\s*(.*)$", ln)
            if fm:
                cur = faces.setdefault(fm.group(1), {"type": re.sub(r"^type\s+", "", fm.group(2).strip()), "details": {}})
                continue
            if ln.strip() and len(ln) - len(ln.lstrip()) < 16:  # face details are indented deeper than what follows
                break
            km = re.match(r"^\s*(.+?)\s*[:=]\s*(.+?)\s*$", ln)
            if cur is not None and km:
                cur["details"][km.group(1)] = km.group(2)
        bnd[int(m.group(1))] = faces
    r["boundaries"] = bnd
    m = re.search(r"number of open regions in mesh is =\s*(\d+)", text)
    if m:
        r["open_regions"] = int(m.group(1))
    init = {}
    for ln in _section(text, r"\*\*\* initial data print", r"end of initial data print", 40):
        km = re.match(r"^\s*([a-z#0-9 \-]+?)\s*=\s*(\S+)\s*$", ln)
        if km:
            init[km.group(1).strip()] = _num(km.group(2))
    r["initial"] = init
    r["output_times"] = [_num(x) for x in re.findall(r"restart and spatial data available at t=\s*(\S+)", text)]
    r.update(_completion(text))
    m = re.search(r"date of calculation\s+job id\s*=\s*(\S+)", text)
    if m:
        r["job_id"] = m.group(1)
    m = re.search(r"(\d\d/\d\d/\d{4}):\s*date of calculation", text)
    if m:
        r["date"] = m.group(1)
    return r


def _completion(text: str) -> dict:
    r = {}
    m = re.search(r"end of calculation at\s+t\s*=\s*(\S+),\s*cycle\s*=\s*(\d+)\s*\n\s*(.+)", text)
    if m:
        r["end_time"], r["end_cycle"], r["completion"] = _num(m.group(1)), int(m.group(2)), m.group(3).strip()
    m = re.search(r"elapsed time =\s*(\S+) seconds", text)
    if m:
        r["elapsed_s"] = _num(m.group(1))
    m = re.search(r"cpu time =\s*(\S+) seconds", text)
    if m:
        r["cpu_s"] = _num(m.group(1))
    return r


def read_hd3out(path: Path) -> dict:
    text = read_text(path)
    r = {"file": path.name}
    m = re.search(r"running solver on (\d+) rank\S* and\s+(\d+) cores", text)
    if m:
        r["ranks"], r["cores"] = int(m.group(1)), int(m.group(2))
    r.update(_completion(text))
    blocks = re.findall(r"### solver timing information ###(.*?)### end of timing information ###", text, re.S)
    rows = []
    if blocks:
        for ln in blocks[-1].splitlines():
            m = re.match(r"^\s*(\d+)\s+(.+?)\s{2,}(\d+)\s+(\S+)\s+(\S+)\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+(\d+)\s*$", ln)
            if m:
                rows.append({"timer": m.group(2).strip(), "called": int(m.group(3)), "wall_s": _num(m.group(4)),
                             "pct": _num(m.group(5)), "cpu_s": _num(m.group(6)), "efficiency": int(m.group(8))})
    r["timing"] = rows
    geo = {}
    for m in re.finditer(r"geometry component\s+(\d+):\s*\n\s*volume\s*=\s*(\S+)\s*\n\s*surface area\s*=\s*(\S+)", text):
        geo[int(m.group(1))] = {"volume": _num(m.group(2)), "surface_area": _num(m.group(3))}
    r["components"] = geo
    return r


def read_catalog(path: Path) -> dict:
    """g_flsgrf*.<name>: the text catalogue of the binary result file."""
    text = read_text(path)
    c = {"file": path.name, "variables": {}, "times": {}}
    m = re.search(r"^\s*(\d+)\s+\(length of data file in words\)", text, re.M)
    if m:
        c["words"] = int(m.group(1))
    for kind in ("spat_var", "hist_var", "anim_var", "soli_var"):
        vs = []
        for ln in _section(text, rf"^\s*{kind}\s+\d+", r"^\s*$", 2000):
            if ln.strip().startswith("name"):
                continue
            vm = re.match(r"^\s*(\S+)\s+((?:-?\d+\s+){9})(.*)$", ln)
            if vm:
                nums = vm.group(2).split()
                vs.append({"name": vm.group(1), "component": int(nums[0]), "description": vm.group(3).strip()})
        c["variables"][kind] = vs
    for kind in ("spat_times", "anim_times"):
        c["times"][kind] = [_num(x) for x in re.findall(rf"^\s*{kind}\s+(\S+)", text, re.M)]
    m = re.search(r"global spatial limits:(.*?)\n\s*\n", text, re.S)
    if m:
        c["limits"] = {k: _num(v) for k, v in re.findall(r"(g[xyz]m(?:in|ax))\s+(\S+)", m.group(1))}
    return c


def read_keyvals(path: Path) -> dict:
    out = {}
    for ln in read_text(path).splitlines():
        k, sep, v = ln.partition(":")
        if sep and k.strip() and v.strip():
            out[k.strip()] = v.strip()
    return out


# --------------------------------------------------------------------------- #
# Simulation
# --------------------------------------------------------------------------- #
def _is_prepin(p: Path) -> bool:
    return p.is_file() and p.name.lower().startswith("prepin.") and p.suffix.lower() != ".tmp"


def find_sims(arg: str) -> list[Path]:
    p = Path(arg).expanduser().resolve()
    if not p.exists():
        sys.exit(f"Path not found: {p}")
    if p.is_file():
        if _is_prepin(p):
            return [p]
        name = p.name.split(".", 1)[1] if "." in p.name else ""
        cand = [q for q in (p.parent / f"prepin.{name}", p.parent / f"prepin.{p.stem}") if q.exists()]
        found = cand or sorted(q for q in p.parent.glob("prepin.*") if _is_prepin(q))
        if not found:
            sys.exit(f"No prepin.* file next to {p}")
        return found[:1]
    fs = sorted(q for q in p.rglob("prepin.*") if _is_prepin(q))
    if not fs:
        sys.exit(f"No FLOW-3D input file (prepin.*) found under {p}")
    return fs


def build_sim(path: Path) -> dict:
    folder = path.parent
    name = path.name.split(".", 1)[1]
    warnings = []
    head, groups, tail = parse_namelists(read_text(path))
    head_lines = [ln.rstrip() for ln in head.splitlines()]
    while head_lines and not head_lines[0].strip():
        head_lines.pop(0)
    title = head_lines[0].strip() if head_lines else ""
    notes = "\n".join(head_lines[1:]).strip()
    xput, props = _group(groups, "xput"), _group(groups, "props")
    if xput is None:
        warnings.append("no &xput namelist - not a complete FLOW-3D input file")
        xput = Namelist("xput", "")
    props = props or Namelist("props", "")
    header, details = _group(groups, "HEADER"), _group(groups, "DETAILS")
    scalar, parts = _group(groups, "scalar"), _group(groups, "parts")

    meshes = read_meshes(groups)
    bcs = read_boundaries(_group(groups, "BCDATA"), len(meshes))
    comps = read_components(_group(groups, "obs"), folder, warnings)
    fluid = read_fluid_regions(_group(groups, "fl"))
    baffles = read_baffles(_group(groups, "bf"))
    grafic = _group(groups, "grafic")
    anim_vars = list(grafic.arr("anmtyp").values()) if grafic else []

    twfin = _num(xput.get("twfin"))
    gravity = [_num(xput.get(k), 0.0) for k in ("gx", "gy", "gz")]
    ifvis = xput.get("ifvis", 0)
    units = {"system": props.get("units"), "length": props.get("lunits"), "mass": props.get("munits"),
             "time": props.get("timunits"), "temperature": {"c": "deg C", "k": "K", "f": "deg F", "r": "deg R"}.get(
                 str(props.get("tunits", "")).lower(), props.get("tunits"))}
    L, T = units["length"] or "", units["time"] or ""
    nfl = 2 if (xput.get("itb") == 0 and props.get("fluid2")) else 1
    fluids = [{"name": props.get("fluid1"), "density": _num(props.get("rhof")), "viscosity": _num(props.get("mu1")),
               "surface_tension": _num(props.get("sigma")), "contact_angle": _num(props.get("cangle"))}]
    if nfl == 2 or props.get("fluid2"):
        fluids.append({"name": props.get("fluid2"), "density": _num(props.get("rhof2")), "viscosity": _num(props.get("mu2")),
                       "role": "fluid #2" if nfl == 2 else "void / air (not solved with itb=1)"})

    out_req = {"finish time": twfin, "restart & spatial data interval": (twfin * _num(xput.get("pltfrc"), 0) or None) if twfin else None,
               "selected data interval": (twfin * _num(xput.get("pltafrc"), 0) or None) if twfin else None,
               "spatial data fraction (pltfrc)": xput.get("pltfrc"), "selected data fraction (pltafrc)": xput.get("pltafrc"),
               "short print fraction (prtfrc)": xput.get("prtfrc"), "selected data": ", ".join(map(str, anim_vars))}
    for k in ("pltdt", "hpltdt", "sprtdt", "prtdt", "tpltdt"):
        if xput.get(k) is not None:
            out_req[k] = xput.get(k)

    physics = {
        "Application": APPLICATION.get(xput.get("application"), xput.get("application")),
        "Gravity (gx, gy, gz)": ", ".join(g(v) for v in gravity),
        "Viscous flow": {0: "no (inviscid)", 1: "yes, Newtonian"}.get(xput.get("ifvisc"), xput.get("ifvisc")),
        "Turbulence model": TURBULENCE.get(ifvis, ifvis) if xput.get("ifvisc", 0) else "none",
        "Free surface / interface": {0: "no sharp interface (two fluids)", 1: "one fluid with a free surface"}.get(
            xput.get("itb"), xput.get("itb")),
        "Fluids": nfl,
        "Scalars": (scalar.get("nsc") if scalar else None) or None,
        "Sediment species": (scalar.get("nsspc") if scalar else None) or None,
        "Mass / momentum sources": (parts.get("nvnts") if parts else None) or None,
        "Particle blocks / sources": ", ".join(str(x) for x in ((parts.get("npxyz"), parts.get("ippkt")) if parts else ()) if x) or None,
        "Wall shear (btmshr)": xput.get("btmshr"),
    }
    numerics = {k: xput.get(k) for k in ("itrst", "impmob", "dtimpx", "epsadj", "frcfin", "dltstdy", "ncyc", "itwfin")
                if xput.get(k) is not None}
    lim = _group(groups, "limits")
    if lim:
        numerics.update({f"limits: {k}": v for k, idx, v in lim.items if idx is None})

    # ---- run output
    def first(*names):
        for n in names:
            p = folder / n
            if p.exists():
                return p
        return None

    run = {}
    rp = first(f"report.{name}")
    if rp:
        run["report"] = read_report(rp)
    pg = first(f"hd3msg.{name}", f"{name}.simHist")
    if pg:
        run["progress"] = read_progress(pg)
    ho = first(f"hd3out.{name}")
    if ho:
        run["hd3out"] = read_hd3out(ho)
    op = first(f"hd3opt.{name}")
    if op:
        _, og, _ = parse_namelists(read_text(op))
        run["solver_options"] = {gr.name: {k + (f"({','.join(map(str, i))})" if i else ""): v for k, i, v in gr.items} for gr in og}
    cats = sorted(folder.glob(f"g_flsgrf*.{name}"))
    if cats:
        run["catalog"] = read_catalog(cats[0])
    inf = first(f"info_f3d.{name}")
    if inf:
        run["info"] = read_keyvals(inf)
    pp = first(f"prpout.{name}")
    if pp:
        txt = read_text(pp)
        run["prep_messages"] = sorted({ln.strip() for ln in txt.splitlines()
                                       if re.search(r"\b(warning|error|caution)\b", ln, re.I)})[:50]
    res = []
    for q in sorted(folder.glob(f"flsgrf*.{name}")):
        res.append({"file": q.name, "size_mb": round(q.stat().st_size / 2 ** 20, 3)})
    run["result_files"] = res

    comp = {}
    for src in (run.get("hd3out", {}), run.get("report", {}), run.get("progress", {})):
        for k in ("end_time", "end_cycle", "completion", "elapsed_s", "cpu_s"):
            if src.get(k) is not None and k not in comp:
                comp[k] = src[k]
    run.update(comp)
    if comp.get("completion"):
        run["status"] = "finished" if "normal completion" in comp["completion"].lower() else "stopped"
        if run["status"] == "stopped":
            warnings.append(f"solver stopped: {comp['completion']}")
    elif run.get("progress", {}).get("rows"):
        run["status"] = "incomplete"
        warnings.append("the solver output has no 'end of calculation' - the run is incomplete or still running")
    else:
        run["status"] = "not run"
    rows = run.get("progress", {}).get("rows", [])
    if rows and rows[-1].get("loss_pct") is not None:
        worst = max(rows, key=lambda r: abs(r.get("loss_pct") or 0))
        run["max_volume_error_pct"] = worst["loss_pct"]
        if abs(worst["loss_pct"]) > 1:
            warnings.append(f"cumulative volume error reaches {g(worst['loss_pct'])} % at t = {g(worst['t'])}")
    for msg in run.get("progress", {}).get("messages", []):
        warnings.append(f"solver: {msg}")

    # ---- consistency checks
    rep = run.get("report", {})
    for b in meshes:
        rb = next((x for x in rep.get("mesh_blocks", []) if x["block"] == b["block"]), None)
        if rb:
            for ax in "xyz":
                if rb.get("n" + ax) is not None:
                    b["n" + ax] = rb["n" + ax]
            b["cells"] = b["nx"] * b["ny"] * b["nz"] if None not in (b["nx"], b["ny"], b["nz"]) else b["cells"]
    for d in bcs:
        rb = rep.get("boundaries", {}).get(d["block"], {}).get(d["face"])
        if rb:
            d["report_type"] = rb["type"]
            d["report_details"] = rb["details"]
    if meshes:
        lo = [min(b[a + "min"] for b in meshes if b[a + "min"] is not None) for a in "xyz"]
        hi = [max(b[a + "max"] for b in meshes if b[a + "max"] is not None) for a in "xyz"]
        for c in comps:
            for s in c["subs"]:
                bb = s.get("stl", {}).get("bbox")
                if bb and not s["transform"] and (bb[1] < lo[0] or bb[0] > hi[0] or bb[5] < lo[2] or bb[4] > hi[2]):
                    warnings.append(f"subcomponent '{s['name']}' ({s.get('file')}) lies outside the mesh")
        for d in bcs:
            lvl = _num(d["values"].get("flhtbct")) if not isinstance(d["values"].get("flhtbct"), str) else None
            if lvl is not None and d["code"] == 5 and not lo[2] <= lvl <= hi[2]:
                warnings.append(f"{d['face']} boundary: fluid elevation {g(lvl)} is outside the mesh (z {g(lo[2])} .. {g(hi[2])})")
    if not meshes:
        warnings.append("no mesh block (&MESH) found")

    summary = {
        "Simulation": name, "Title": title,
        "Product": " ".join(str(x) for x in ((details.get("f3d_product_name"), details.get("f3d_version_number")) if details else ()) if x)
        or rep.get("solver"),
        "Created / modified": " / ".join(str(x) for x in ((details.get("created"), details.get("modified")) if details else ()) if x),
        "Precision": header.get("version") if header else None,
        "Units": ", ".join(f"{k} {v}" for k, v in units.items() if v),
        "Finish time": f"{g(twfin)} {T}" if twfin is not None else None,
        "Mesh blocks": len(meshes),
        "Cells (all blocks)": sum(b["cells"] or 0 for b in meshes) or None,
        "Components": len(comps),
        "Baffles": len(baffles) or None,
        "Fluid regions": len(fluid.get("regions", [])) or None,
        "Run status": run["status"],
    }
    files = sorted((q.name, q.stat().st_size) for q in folder.iterdir() if q.is_file())
    return {"name": name, "path": str(path), "folder": str(folder), "title": title, "notes": notes, "summary": summary,
            "units": units, "physics": physics, "fluids": fluids, "meshes": meshes, "boundaries": bcs, "components": comps,
            "fluid_init": fluid, "baffles": baffles, "output": out_req, "numerics": numerics,
            "tables": read_tables(tail), "run": run, "warnings": warnings,
            "files": [{"name": n, "size_kb": round(s / 1024, 1)} for n, s in files],
            "namelists": [{"name": gr.name, "items": gr.as_rows()} for gr in groups],
            "_L": L, "_T": T}


def build_config(arg: str, only: str | None = None) -> dict:
    files = find_sims(arg)
    if only:
        files = [f for f in files if f.name.split(".", 1)[1].lower() == only.lower() or f.parent.name.lower() == only.lower()] or files
    root = Path(arg).expanduser().resolve()
    return {"root": str(root if root.is_dir() else root.parent), "name": root.name if root.is_dir() else root.parent.name,
            "sims": [build_sim(f) for f in files]}


# --------------------------------------------------------------------------- #
# Terminal
# --------------------------------------------------------------------------- #
def show_sim(s, full=False):
    h1(f"FLOW-3D SIMULATION: {s['name']}")
    row("File", s["path"])
    h2("Summary")
    for k, v in s["summary"].items():
        row(k, v)
    if s["notes"]:
        h2("Notes")
        for ln in s["notes"].splitlines()[:40 if not full else None]:
            if ln.strip():
                print("  " + ln.strip())
    h2("Physics")
    for k, v in s["physics"].items():
        row(k, v)
    for f in s["fluids"]:
        row(f"Fluid: {f['name']}", {k: g(v) for k, v in f.items() if k not in ("name",) and v is not None})
    h2("Mesh blocks")
    text_table(["Block", "Name", "x range", "y range", "z range", "Cells nx*ny*nz", "Total", "Size"],
               [[b["block"], b["name"], f"{g(b['xmin'])} .. {g(b['xmax'])}", f"{g(b['ymin'])} .. {g(b['ymax'])}",
                 f"{g(b['zmin'])} .. {g(b['zmax'])}", f"{b['nx']} x {b['ny']} x {b['nz']}", b["cells"], g(b["size"])]
                for b in s["meshes"]], maxw=28)
    if s["boundaries"]:
        h2("Mesh boundaries")
        text_table(["Block", "Face", "Type", "Values"],
                   [[d["block"], d["face"], d.get("report_type") or d["type"], _bc_text(d)] for d in s["boundaries"]], maxw=46)
    if s["components"]:
        h2("Geometry components")
        for c in s["components"]:
            row(f"[{c['index']}] {c['name']}", {k: _f(v) for k, v in c["props"].items()})
            for sc in c["subs"]:
                desc = sc["kind"] + (" (hole)" if sc.get("hole") else "")
                if sc.get("file"):
                    desc += f" {sc['file']}"
                st = sc.get("stl")
                if st and st.get("bbox"):
                    bb = st["bbox"]
                    desc += f", {st['triangles']} triangles, x {g(bb[0])}..{g(bb[1])} y {g(bb[2])}..{g(bb[3])} z {g(bb[4])}..{g(bb[5])}"
                if sc.get("box"):
                    desc += " " + ", ".join(f"{k}={g(v)}" for k, v in zip(("xl", "xh", "yl", "yh", "zl", "zh"), sc["box"]) if v is not None)
                if sc["transform"]:
                    desc += " · " + ", ".join(f"{k}={g(v)}" for k, v in sc["transform"].items())
                row(sc["name"], desc, indent=6)
    fi = s["fluid_init"]
    if fi:
        h2("Initial conditions")
        row("Global fluid elevation", g(fi.get("global_level")))
        row("Initial velocity (u, v, w)", ", ".join(_f(v) for v in fi.get("velocity", [])))
        for r in fi.get("regions", []):
            row(f"Region {r['index']}: {r['name']}", ", ".join(f"{k}={g(v)}" for k, v in r["bounds"].items()) or "whole domain")
    if s["baffles"]:
        h2(f"Baffles / flux planes ({len(s['baffles'])})")
        for b in s["baffles"]:
            row(b["name"], ("flux plane; " if b["flux_plane"] else "") + ", ".join(f"{k}={_f(v)}" for k, v in list(b["values"].items())[:10]))
    h2("Output and numerics")
    for k, v in s["output"].items():
        row(k, _f(v))
    if full:
        for k, v in s["numerics"].items():
            row(k, _f(v))
    run = s["run"]
    h2(f"Run: {run['status']}")
    if run.get("completion"):
        row("Completion", run["completion"])
        row("End time / cycle", f"{g(run.get('end_time'))} {s['_T']} / {run.get('end_cycle')}")
        row("Elapsed / CPU time", f"{g(run.get('elapsed_s'))} s / {g(run.get('cpu_s'))} s")
    rep = run.get("report", {})
    for k, v in rep.get("cells", {}).items():
        row(k, v)
    rows = run.get("progress", {}).get("rows", [])
    if rows:
        print(f"  Short prints: {len(rows)}")
        pick = rows if full else [rows[i] for i in sorted({int(round(k * (len(rows) - 1) / 10)) for k in range(11)})]
        text_table(["time", "cycle", "dt", "stability", "iter", "fluid volume", "% lost", "fill"],
                   [[g(r["t"]), r["cycle"], g(r["dt"], 3), f"{g(r['dt_stbl'], 3)}/{r['code']}", r["iter"], g(r.get("volume"), 6),
                     g(r.get("loss_pct"), 3), g(r.get("fill"), 3)] for r in pick], indent=4)
    cat = run.get("catalog")
    if cat:
        tv = cat["times"]
        row("Result file catalogue", f"{cat['file']}: {len(tv.get('spat_times', []))} spatial, {len(tv.get('anim_times', []))} selected-data times; "
            f"{len(cat['variables'].get('spat_var', []))} spatial, {len(cat['variables'].get('hist_var', []))} history variables")
    for f in run.get("result_files", []):
        row(f["file"], f"{f['size_mb']} MB")
    if full:
        for gr in s["namelists"]:
            h2(f"&{gr['name']}")
            for k, v in gr["items"]:
                row(k, _f(v), indent=4)
    if s["warnings"]:
        h2("Warnings")
        for w in s["warnings"]:
            print(f"  ! {w}")


def show(cfg, full=False):
    for s in cfg["sims"]:
        show_sim(s, full)
    print()


# --------------------------------------------------------------------------- #
# HTML
# --------------------------------------------------------------------------- #
EXTRA_CSS = """
svg.map .dom{fill:none;stroke:var(--acc);stroke-width:1.5;stroke-dasharray:6 3} svg.map .grid{stroke:var(--line);stroke-width:.5}
svg.map .wat{fill:#4aa3df;fill-opacity:.35;stroke:none} svg.map .reg{fill:#1f78b4;fill-opacity:.3;stroke:#1f78b4;stroke-width:1;stroke-dasharray:3 2}
svg.map .sol{fill:#8d6e63;fill-opacity:.85;stroke:#5d4037;stroke-width:.8} svg.map .bx{fill:#a1887f;fill-opacity:.7;stroke:#5d4037;stroke-width:.8}
svg.map .bcl{stroke:#1565c0;stroke-width:2.5} svg.map .bct{font-size:11px;fill:var(--ink)} svg.map .baf{stroke:#c62828;stroke-width:2}
"""


def _envelope_poly(F, env, lo_key, hi_key):
    top = list(zip(env["x"], env[hi_key]))
    bot = list(zip(env["x"], env[lo_key]))[::-1]
    return f'<polygon points="{F.pts(top + bot)}" class="sol"/>'


def domain_view(s, plane="xz") -> str:
    a, b = plane[0], plane[1]
    meshes = [m for m in s["meshes"] if None not in (m[a + "min"], m[a + "max"], m[b + "min"], m[b + "max"])]
    if not meshes:
        return ""
    A0, A1 = min(m[a + "min"] for m in meshes), max(m[a + "max"] for m in meshes)
    B0, B1 = min(m[b + "min"] for m in meshes), max(m[b + "max"] for m in meshes)
    pts = [(A0, B0), (A1, B1)]
    for c in s["components"]:
        for sc in c["subs"]:
            bb = sc.get("stl", {}).get("bbox")
            if bb and not sc["transform"]:
                ia, ib = "xyz".index(a), "xyz".index(b)
                pts += [(bb[2 * ia], bb[2 * ib]), (bb[2 * ia + 1], bb[2 * ib + 1])]
            if sc.get("box"):
                bx = sc["box"]
                ia, ib = "xyz".index(a), "xyz".index(b)
                if None not in (bx[2 * ia], bx[2 * ia + 1], bx[2 * ib], bx[2 * ib + 1]):
                    pts += [(bx[2 * ia], bx[2 * ib]), (bx[2 * ia + 1], bx[2 * ib + 1])]
    F = MapFrame(pts, w=940, hmax=520, pad=0.05)
    o = []
    fi = s["fluid_init"]
    lv = fi.get("global_level") if fi else None
    if plane == "xz" and lv is not None and lv > B0:
        o.append(f'<rect x="{F.X(A0):.1f}" y="{F.Y(min(lv, B1)):.1f}" width="{(A1 - A0) * F.sc:.1f}" '
                 f'height="{(min(lv, B1) - B0) * F.sc:.1f}" class="wat"><title>initial fluid elevation {g(lv)}</title></rect>')
    if plane == "xz":
        for r in (fi or {}).get("regions", []):
            if not r["box_only"]:
                continue
            bd = r["bounds"]
            x0, x1 = max(A0, bd.get("fxl", A0)), min(A1, bd.get("fxh", A1))
            z0, z1 = max(B0, bd.get("fzl", B0)), min(B1, bd.get("fzh", B1))
            if x1 > x0 and z1 > z0:
                o.append(f'<rect x="{F.X(x0):.1f}" y="{F.Y(z1):.1f}" width="{(x1 - x0) * F.sc:.1f}" height="{(z1 - z0) * F.sc:.1f}" '
                         f'class="reg"><title>fluid region {_e(r["name"])}</title></rect>')
    for m in meshes:
        na, nb = m.get("n" + a), m.get("n" + b)
        if na and nb and na <= 80 and nb <= 80:
            for i in range(1, na):
                v = m[a + "min"] + (m[a + "max"] - m[a + "min"]) * i / na
                o.append(f'<line x1="{F.X(v):.1f}" x2="{F.X(v):.1f}" y1="{F.Y(m[b + "min"]):.1f}" y2="{F.Y(m[b + "max"]):.1f}" class="grid"/>')
            for j in range(1, nb):
                v = m[b + "min"] + (m[b + "max"] - m[b + "min"]) * j / nb
                o.append(f'<line x1="{F.X(m[a + "min"]):.1f}" x2="{F.X(m[a + "max"]):.1f}" y1="{F.Y(v):.1f}" y2="{F.Y(v):.1f}" class="grid"/>')
    for c in s["components"]:
        for sc in c["subs"]:
            env = sc.get("stl", {}).get("_env")
            if env and not sc["transform"]:
                o.append(_envelope_poly(F, env, b + "lo", b + "hi").replace("/>", f"><title>{_e(c['name'])} · {_e(sc['name'])}</title></polygon>"))
            if sc.get("box"):
                bx, ia, ib = sc["box"], "xyz".index(a), "xyz".index(b)
                if None not in (bx[2 * ia], bx[2 * ia + 1], bx[2 * ib], bx[2 * ib + 1]):
                    o.append(f'<rect x="{F.X(bx[2 * ia]):.1f}" y="{F.Y(bx[2 * ib + 1]):.1f}" width="{(bx[2 * ia + 1] - bx[2 * ia]) * F.sc:.1f}" '
                             f'height="{(bx[2 * ib + 1] - bx[2 * ib]) * F.sc:.1f}" class="bx"><title>{_e(c["name"])} · {_e(sc["name"])} (box)</title></rect>')
    for m in meshes:
        o.append(f'<rect x="{F.X(m[a + "min"]):.1f}" y="{F.Y(m[b + "max"]):.1f}" width="{(m[a + "max"] - m[a + "min"]) * F.sc:.1f}" '
                 f'height="{(m[b + "max"] - m[b + "min"]) * F.sc:.1f}" class="dom"><title>{_e(m["name"])}</title></rect>')
    # boundary labels on the outer faces of the first block
    m0 = meshes[0]
    face_pos = {f"{a.upper()}min": ("v", m0[a + "min"]), f"{a.upper()}max": ("v", m0[a + "max"]),
                f"{b.upper()}min": ("h", m0[b + "min"]), f"{b.upper()}max": ("h", m0[b + "max"])}
    for d in s["boundaries"]:
        if d["block"] != m0["block"] or d["face"] not in face_pos:
            continue
        ori, v = face_pos[d["face"]]
        lab = f'{d["face"]}: {d.get("report_type") or d["type"]}'
        lvl = d["values"].get("flhtbct")
        if ori == "v":
            x = F.X(v)
            anchor, dx = ("start", 6) if d["face"].endswith("min") else ("end", -6)
            o.append(f'<text x="{x + dx:.1f}" y="{F.Y(m0[b + "max"]) + 14:.1f}" text-anchor="{anchor}" class="bct">{_e(lab)}</text>')
            if plane == "xz" and isinstance(lvl, (int, float)) and m0[b + "min"] <= lvl <= m0[b + "max"]:
                o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{F.Y(lvl):.1f}" y2="{F.Y(m0[b + "min"]):.1f}" class="bcl">'
                         f'<title>{_e(d["face"])} fluid elevation {g(lvl)}</title></line>'
                         f'<text x="{x + dx:.1f}" y="{F.Y(lvl) - 4:.1f}" text-anchor="{anchor}" class="bct">▽ {g(lvl)}</text>')
        else:
            y = F.Y(v)
            o.append(f'<text x="{F.X((m0[a + "min"] + m0[a + "max"]) / 2):.1f}" y="{y + (-6 if d["face"].endswith("max") else 14):.1f}" '
                     f'text-anchor="middle" class="bct">{_e(lab)}</text>')
    items = [("border:1.5px dashed var(--acc)", "mesh block", "bx"), ("background:#8d6e63", "component (STL outline / box)", "bx")]
    if plane == "xz" and (lv is not None or (fi or {}).get("regions")):
        items.append(("background:#4aa3df;opacity:.5", "initial fluid", "bx"))
    if plane == "xz" and any(isinstance(d["values"].get("flhtbct"), (int, float)) for d in s["boundaries"]):
        items.append(("border-color:#1565c0", "boundary fluid elevation", "ln"))
    return F.svg(o) + legend(items)


def _views(s) -> str:
    out = []
    L = s["_L"]
    side = domain_view(s, "xz")
    if side:
        out.append(f"<h4>Side view (x-z{', ' + L if L else ''})</h4>{side}")
    m = s["meshes"]
    if m and all(b["ymin"] is not None for b in m):
        ry = max(b["ymax"] for b in m) - min(b["ymin"] for b in m)
        rx = max(b["xmax"] for b in m) - min(b["xmin"] for b in m)
        if rx and ry / rx > 0.08:
            out.append(f"<h4>Plan view (x-y)</h4>{domain_view(s, 'xy')}")
    if any(sc.get("transform") and sc.get("stl") for c in s["components"] for sc in c["subs"]):
        out.append('<p class="muted">Transformed (scaled / rotated / moved) STL subcomponents are not drawn.</p>')
    return "".join(out)


def _progress_plots(rows, T) -> str:
    if not rows:
        return ""
    t = [r["t"] for r in rows]
    out = []
    if any(r.get("volume") is not None for r in rows):
        out.append("<h4>Fluid volume</h4>" + svg_lines([("fluid #1 volume", PALETTE[0], t, [r.get("volume") for r in rows])],
                                                      f"time ({T})", "volume"))
    out.append("<h4>Time step</h4>" + svg_lines([("time step", PALETTE[1], t, [r["dt"] for r in rows]),
                                                ("stability limit", PALETTE[2], t, [r["dt_stbl"] for r in rows])], f"time ({T})", f"dt ({T})"))
    if any(r.get("loss_pct") is not None for r in rows):
        out.append("<h4>Cumulative volume error</h4>" + svg_lines([("% volume lost", PALETTE[4], t, [r.get("loss_pct") for r in rows])],
                                                                 f"time ({T})", "%"))
    out.append("<h4>Pressure iterations</h4>" + svg_lines([("iterations", PALETTE[3], t, [r["iter"] for r in rows])],
                                                         f"time ({T})", "iterations", step=True, ymin=0))
    return "".join(out)


def _run_html(s) -> str:
    run, T = s["run"], s["_T"]
    if run["status"] == "not run":
        return '<p class="muted">No solver output next to the input file (report, hd3msg, hd3out) - the simulation has not been run in this folder.</p>'
    rep = run.get("report", {})
    ho = run.get("hd3out", {})
    tiles = [(run["status"], "status"), (g(run.get("end_time")), f"end time ({T})"), (run.get("end_cycle"), "cycles"),
             (g(run.get("elapsed_s")), "elapsed (s)"), (g(run.get("cpu_s")), "CPU (s)"),
             (ho.get("cores"), "cores"), (g(run.get("max_volume_error_pct"), 3), "max volume error (%)")]
    out = ['<div class="stats">' + "".join(f'<div class="stat"><b>{_e(v)}</b><span>{_e(k)}</span></div>' for v, k in tiles
                                           if v not in (None, "")) + "</div>"]
    out.append(_two([("Completion", run.get("completion")), ("Solver", rep.get("solver")), ("Job id", rep.get("job_id")),
                     ("Date", rep.get("date") or run.get("info", {}).get("Completion Date")), ("Ranks / cores", f"{ho.get('ranks')} / {ho.get('cores')}" if ho.get("cores") else None),
                     ("Open regions", rep.get("open_regions")), ("Requested cells", rep.get("requested_cells"))]
                    + [(k, v) for k, v in run.get("info", {}).items() if k in ("Queue", "Job Type", "Completion Time")]))
    if rep.get("cells"):
        out.append("<h4>Cell summary</h4>" + _kv(list(rep["cells"].items())))
    if rep.get("initial"):
        out.append(_blk("Initial state (report)", _kv([(k, g(v, 6)) for k, v in rep["initial"].items()]), open_=False))
    rows = run.get("progress", {}).get("rows", [])
    if rows:
        out.append(_progress_plots(rows, T))
        out.append(_blk(f"Short prints · {_e(run['progress']['file'])}",
                        _table(["time", "cycle", "dt", "stability limit", "code", "iter", "res/eps", "fluid volume", "% lost", "fill", "elapsed"],
                               [[g(r["t"], 6), r["cycle"], g(r["dt"], 3), g(r["dt_stbl"], 3), _e(r["code"]), r["iter"], g(r["res"], 3),
                                 g(r.get("volume"), 6), g(r.get("loss_pct"), 3), g(r.get("fill"), 3), _e(r["elapsed"])] for r in rows]),
                        f"{len(rows)} rows · stability code: cx/cy/cz convective, fs free surface, v viscous", open_=False))
    if ho.get("timing"):
        tm = sorted(ho["timing"], key=lambda r: -(r["wall_s"] or 0))
        out.append(_blk("Solver timing (hd3out)", _table(["Timer", "Called", "Wall (s)", "% of total", "CPU (s)", "Parallel eff. (%)"],
                        [[_e(r["timer"]), r["called"], g(r["wall_s"]), g(r["pct"]), g(r["cpu_s"]), r["efficiency"]] for r in tm]), open_=False))
    msgs = run.get("progress", {}).get("messages", []) + run.get("prep_messages", [])
    if msgs:
        out.append("<h4>Messages</h4><ul class='warns'>" + "".join(f"<li>{_e(x)}</li>" for x in msgs[:60]) + "</ul>")
    return "".join(out)


def _catalog_html(s) -> str:
    run = s["run"]
    cat = run.get("catalog")
    out = []
    if run.get("result_files"):
        out.append(_table(["Result file", "Size (MB)"], [[_e(f["file"]), g(f["size_mb"])] for f in run["result_files"]], sortable=False))
    if not cat:
        return "".join(out)
    tv = cat["times"]
    T = s["_T"]
    out.append(_two([("Catalogue", cat["file"]), ("Data length (words)", cat.get("words")),
                     ("Restart / spatial data times", f"{len(tv.get('spat_times', []))}: " + ", ".join(g(t) for t in tv.get("spat_times", [])[:15])
                      + (" …" if len(tv.get("spat_times", [])) > 15 else "")),
                     ("Selected (animation) data times", f"{len(tv.get('anim_times', []))}" + (f", {g(tv['anim_times'][0])} .. {g(tv['anim_times'][-1])} {T}"
                                                                                               if tv.get("anim_times") else ""))]))
    for kind, lab in (("spat_var", "Spatial variables"), ("anim_var", "Selected-data variables"), ("hist_var", "History variables")):
        vs = cat["variables"].get(kind) or []
        if vs:
            out.append(_blk(lab, _table(["Name", "Description"], [[_e(v["name"]), _e(v["description"])] for v in vs]), f"{len(vs)}", open_=False))
    out.append('<p class="muted">The binary result file is not read; its catalogue lists what can be plotted in FLOW-3D POST / FlowSight.</p>')
    return "".join(out)


def _sim_html(s, si) -> tuple[str, list]:
    present, out = [], []
    T = s["_T"]

    def add(bid, title, body, note="", open_=True):
        if body:
            present.append((bid, title))
            out.append(_blk(title, body, note, open_=open_, bid=bid))

    sm = s["summary"]
    tiles = [(sm.get("Cells (all blocks)"), "cells"), (sm.get("Mesh blocks"), "mesh blocks"), (sm.get("Components"), "components"),
             (g(s["output"].get("finish time")), f"finish time ({T})"), (len(s["fluids"]) if s["physics"]["Fluids"] == 2 else 1, "fluids"),
             (s["run"]["status"], "run")]
    body = '<div class="stats">' + "".join(f'<div class="stat"><b>{_e(v)}</b><span>{_e(k)}</span></div>' for v, k in tiles if v not in (None, "")) + "</div>"
    body += _two([(k, v) for k, v in sm.items() if k not in ("Simulation",)])
    if s["notes"]:
        body += f'<h4>Notes</h4><div class="desc">{_e(s["notes"])}</div>'
    add(f"s{si}-sum", "Summary", body)
    dom = _views(s)
    mesh_tab = _table(["Block", "Name", "x min", "x max", "y min", "y max", "z min", "z max", "nx", "ny", "nz", "Cells", "Cell size"],
                      [[b["block"], _e(b["name"]), g(b["xmin"]), g(b["xmax"]), g(b["ymin"]), g(b["ymax"]), g(b["zmin"]), g(b["zmax"]),
                        b["nx"], b["ny"], b["nz"], b["cells"], g(b["size"])] for b in s["meshes"]])
    add(f"s{si}-dom", "Domain & mesh", dom + "<h4>Mesh blocks</h4>" + mesh_tab)
    if s["boundaries"]:
        rows = []
        for d in s["boundaries"]:
            det = "; ".join(f"{k}: {v}" for k, v in d.get("report_details", {}).items())
            rows.append([d["block"], d["face"], _e(d.get("report_type") or d["type"]), d["code"] if d["code"] is not None else "",
                         f'<span class="wrap">{_e(_bc_text(d))}</span>', f'<span class="wrap">{_e(det)}</span>'])
        plots = ""
        for d in s["boundaries"]:
            for k, ser in d["series"].items():
                if all(t is not None for t, _ in ser):
                    plots += f"<h4>{_e(d['face'])} · {_e(BC_LABELS.get(k, k))}</h4>" + svg_lines(
                        [(BC_LABELS.get(k, k), PALETTE[0], [t for t, _ in ser], [_num(v) for _, v in ser])], f"time ({T})", BC_LABELS.get(k, k))
        add(f"s{si}-bc", "Mesh boundary conditions",
            _table(["Block", "Face", "Type", "ibct", "Values (prepin)", "Report"], rows, sortable=False) + plots
            + '<p class="muted">Type in words from report.&lt;name&gt; when the simulation has run, otherwise from the ibct code.</p>')
    if s["components"]:
        rows = []
        for c in s["components"]:
            for sc in c["subs"]:
                st = sc.get("stl", {})
                bb = st.get("bbox")
                ext = (f"x {g(bb[0])}..{g(bb[1])}, y {g(bb[2])}..{g(bb[3])}, z {g(bb[4])}..{g(bb[5])}" if bb else
                       ", ".join(f"{k} {g(v)}" for k, v in zip(("xl", "xh", "yl", "yh", "zl", "zh"), sc.get("box") or []) if v is not None))
                rows.append([_e(c["name"]), _e(sc["name"]), _e(sc["kind"] + (" (hole)" if sc.get("hole") else "")), _e(sc.get("file") or ""),
                             st.get("triangles", ""), f'<span class="wrap">{_e(ext)}</span>',
                             _e(", ".join(f"{k}={g(v)}" for k, v in sc["transform"].items()))])
        props = _table(["#", "Component", "Properties", "Volume", "Surface area"],
                       [[c["index"], _e(c["name"]), f'<span class="wrap">{_e(", ".join(f"{k}: {_f(v)}" for k, v in c["props"].items()))}</span>',
                         g(s["run"].get("hd3out", {}).get("components", {}).get(c["index"], {}).get("volume")),
                         g(s["run"].get("hd3out", {}).get("components", {}).get(c["index"], {}).get("surface_area"))] for c in s["components"]])
        add(f"s{si}-geo", "Geometry components", props + "<h4>Subcomponents</h4>" +
            _table(["Component", "Subcomponent", "Kind", "File", "Triangles", "Extent", "Transform"], rows))
    fi = s["fluid_init"]
    if fi:
        regs = _table(["#", "Region", "Bounds", "Function", "Fraction", "Other"],
                      [[r["index"], _e(r["name"]), _e(", ".join(f"{k}={g(v)}" for k, v in r["bounds"].items()) or "whole domain"),
                        _e(", ".join(f"{k}={g(v)}" for k, v in r["function"].items()) or "-"), _f(r["fraction"]),
                        _e(", ".join(f"{k}={_f(r[k])}" for k in ("ureg", "vreg", "wreg", "preg", "treg") if k in r))] for r in fi["regions"]])
        add(f"s{si}-ini", "Initial conditions",
            _kv([("Global fluid elevation (flht)", g(fi.get("global_level"))), ("Initial velocity (ui, vi, wi)", ", ".join(_f(v) for v in fi["velocity"])),
                 ("Initialisation type (iflinittyp)", fi.get("init_type")), ("Droplet sources", fi.get("droplet_sources") or None)])
            + (f"<h4>Fluid regions</h4>{regs}" if fi["regions"] else ""))
    if s["baffles"]:
        add(f"s{si}-baf", "Baffles & flux planes",
            _table(["#", "Name", "Flux plane", "Parameters"],
                   [[b["index"], _e(b["name"]), "yes" if b["flux_plane"] else "", f'<span class="wrap">{_e(", ".join(f"{k}={_f(v)}" for k, v in b["values"].items()))}</span>']
                    for b in s["baffles"]]))
    fl = _table(["Fluid", "Density", "Viscosity", "Surface tension", "Contact angle", "Role"],
                [[_e(f["name"]), g(f.get("density")), g(f.get("viscosity")), g(f.get("surface_tension")), g(f.get("contact_angle")),
                  _e(f.get("role", "fluid #1"))] for f in s["fluids"]], sortable=False)
    tabs = ""
    if s["tables"]:
        tabs = "<h4>Property tables</h4>" + _table(["Table", "Points", "x range", "y range"],
                                                  [[_e(t["name"]), t["points"], f"{g(min(t['x']))} .. {g(max(t['x']))}",
                                                    f"{g(min(t['y']))} .. {g(max(t['y']))}" if t["y"] else ""] for t in s["tables"]])
    add(f"s{si}-phy", "Physics & fluids", _two(list(s["physics"].items())) + "<h4>Fluids</h4>" + fl + tabs)
    add(f"s{si}-out", "Output & numerics", "<h4>Output</h4>" + _kv([(k, _f(v)) for k, v in s["output"].items()]) +
        _blk("Numerical options (prepin)", _kv([(k, _f(v)) for k, v in s["numerics"].items()]), open_=False) +
        "".join(_blk(f"Solver options in effect · {gn}", _kv([(k, _f(v) if not isinstance(v, list) else f"{_f(v[0])} …") for k, v in d.items()]),
                     "hd3opt", open_=False) for gn, d in s["run"].get("solver_options", {}).items()))
    add(f"s{si}-run", "Run", _run_html(s), s["run"]["status"])
    add(f"s{si}-res", "Result files", _catalog_html(s), open_=False)
    nl = "".join(_blk(f"&amp;{_e(gr['name'])}", _table(["Key", "Value"], [[_e(k), f'<span class="wrap">{_e(_f(v) if not isinstance(v, list) else ", ".join(map(_f, v)))}</span>']
                                                                         for k, v in gr["items"]]), f"{len(gr['items'])} entries", open_=False)
                 for gr in s["namelists"])
    add(f"s{si}-nl", "All prepin parameters", '<input class="pfilter" placeholder="filter keys / values…" '
        'style="width:100%;max-width:420px;padding:6px 10px;border:1px solid var(--line);border-radius:6px;'
        'background:var(--panel);color:var(--ink);margin:4px 0 6px">' + nl, f"{len(s['namelists'])} namelists", open_=False)
    add(f"s{si}-f", "Files in the simulation folder",
        _table(["File", "Size (kB)"], [[_e(f["name"]), g(f["size_kb"])] for f in s["files"]]), f"{len(s['files'])} files", open_=False)
    return "".join(out), present


def render_html(cfg) -> str:
    nav, body = [], []
    for i, s in enumerate(cfg["sims"]):
        st = s["run"]["status"]
        badge = f'<span class="badge{"" if st == "finished" else " o"}">{_e(st)}</span>'
        if s["warnings"]:
            badge += f' <span class="badge w">{len(s["warnings"])} warning(s)</span>'
        sec = [f'<section id="s{i}"><h2>{_e(s["name"])} {badge}</h2><p class="muted">{_e(s["title"])} · <code>{_e(s["path"])}</code></p>']
        if s["warnings"]:
            sec.append('<ul class="warns">' + "".join(f"<li>{_e(w)}</li>" for w in s["warnings"]) + "</ul>")
        h, present = _sim_html(s, i)
        sec.append(h + "</section>")
        body.append("".join(sec))
        nav.append(f'<a href="#s{i}"><b>{_e(s["name"])}</b></a>')
        nav += [f'<a class="sub" href="#{b}">{_e(t)}</a>' for b, t in present]
    s0 = cfg["sims"][0]
    sub = f'{len(cfg["sims"])} simulations' if len(cfg["sims"]) > 1 else " · ".join(
        str(x) for x in (s0["title"], s0["summary"].get("Product")) if x)
    return page("FLOW-3D", "f3dvue", s0["name"] if len(cfg["sims"]) == 1 else cfg["name"], sub, nav, body, cfg["root"], EXTRA_CSS)


def write_html(cfg, out: Path, open_browser=True):
    return write_page(render_html(cfg), out, open_browser)


# --------------------------------------------------------------------------- #
def main(argv=None, prog=None):
    ap = argparse.ArgumentParser(prog=prog, description="Show the configuration of a FLOW-3D simulation.")
    ap.add_argument("model", help="prepin.<name> file, any file of the simulation, or a folder holding simulations")
    ap.add_argument("--sim", dest="only", metavar="NAME", help="when several simulations are found, show only this one")
    ap.add_argument("--all", action="store_true", help="terminal: every namelist parameter and every short print")
    ap.add_argument("--json", metavar="FILE", help="also write the configuration to a JSON file")
    ap.add_argument("--html", nargs="?", const="", metavar="FILE",
                    help="write the configuration as a webpage and open it in the browser, instead of printing it "
                         "(default file: <name>_config.html next to prepin)")
    ap.add_argument("--no-browser", action="store_true", help="with --html, write the page but don't open it")
    a = ap.parse_args(argv)

    cfg = build_config(a.model, a.only)
    if a.html is None:
        show(cfg, a.all)
    else:
        s0 = cfg["sims"][0]
        out = Path(a.html) if a.html else (Path(s0["folder"]) / f"{s0['name']}_config.html" if len(cfg["sims"]) == 1
                                           else Path(cfg["root"]) / f"{cfg['name']}_config.html")
        write_html(cfg, out, open_browser=not a.no_browser)
    if a.json:
        Path(a.json).write_text(json.dumps(strip_private(cfg), indent=2, default=str), encoding="utf-8")
        print(f"Configuration written to {a.json}")


if __name__ == "__main__":
    main()
