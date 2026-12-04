"""
modelvue.ofvue - Read an OpenFOAM case and show its configuration.

Reads the case dictionaries - system/controlDict (application or solver module, time
control, function objects), fvSchemes, fvSolution (linear solvers, PISO / PIMPLE /
SIMPLE), decomposeParDict, the mesh dictionaries (blockMeshDict, PDRblockMeshDict,
snappyHexMeshDict) and the physical properties in constant/ (turbulence model,
viscosity / thermophysical models, gravity) - plus the mesh (constant/polyMesh: cell,
face and point counts, patches, extent), the initial and boundary conditions of every
field in 0/ and the written time directories (field statistics in time). Solver and
utility logs (log.*, *.log) give residuals, Courant numbers, run time and errors;
postProcessing/ data files are plotted.

The case is attributed to one of the two OpenFOAM distributions - OpenFOAM.org (The
OpenFOAM Foundation: versions 2.x-13, dev) or OpenFOAM.com (ESI-OpenCFD: v1606+ ...
v2412) - from the file banners, log build lines and the dictionaries only one of them
uses (momentumTransport / physicalProperties / fvConstraints / 'solver' modules are
OpenFOAM.org; PDRblockMeshDict / surfaceFeatureExtractDict / setExprFieldsDict and
vYYMM versions are OpenFOAM.com), with the evidence listed.

ASCII and binary files, also gzip-compressed (.gz). Standard library only.

Usage
-----
    ofvue  path/to/case                     # a case folder (has system/controlDict)
    ofvue  path/to/case/case.foam           # or any file inside the case
    ofvue  tutorials --case cavity          # one case of many below a folder
    ofvue  case --all                       # terminal: every dictionary entry
    ofvue  case --json config.json
    ofvue  case --html                      # webpage only, opens in the browser
    ofvue  case --html report.html --no-browser
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import struct
import sys
from pathlib import Path

from ._common import _blk, _e, _kv, _table, _two, h1, h2, row, strip_private
from ._report import MapFrame, g, legend, page, svg_lines, text_table, write_page

# dataviz reference palette: categorical slots (fixed order), sequential blue ramp, diverging blue <-> red
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SEQ = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd",
       "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
DIV = ["#0f4a96", "#2370cd", "#519ced", "#9dc8f7", "#efefef", "#f5a3a3", "#ec4647", "#c4302f", "#8f1f1f"]
OTHER = "#8c8c8c"

NCOMP = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9, "sphericalTensor": 1, "label": 1, "bool": 1}
DIMS = ["kg", "m", "s", "K", "mol", "A", "cd"]
CUT_MIN = 50            # lists longer than this are cut out of the text before parsing
MAX_VALUES = 400_000    # keep cell values for maps / statistics up to this length
MAX_MAP_CELLS = 40_000  # draw 2D field maps up to this many cells
MAX_HISTORY_BYTES = 300 * 2 ** 20
MAX_TIMES = 300

ORG, COM = "OpenFOAM.org", "OpenFOAM.com"
FLAVOUR_NAMES = {ORG: "OpenFOAM.org (The OpenFOAM Foundation)", COM: "OpenFOAM.com (ESI-OpenCFD, vYYMM releases)"}


# --------------------------------------------------------------------------- #
# Low-level file reading
# --------------------------------------------------------------------------- #
def _resolve(path: Path) -> Path | None:
    if path.exists():
        return path
    gz = path.with_name(path.name + ".gz")
    return gz if gz.exists() else None


def read_bytes(path: Path) -> bytes:
    data = Path(path).read_bytes()
    return gzip.decompress(data) if str(path).endswith(".gz") else data


_COMMENT = re.compile(r'"(?:\\.|[^"\\])*"|//[^\n]*|/\*.*?\*/', re.S)
_TOKEN = re.compile(r'#\{.*?#\}|"(?:\\.|[^"\\])*"|[{}()\[\];]|[^\s{}()\[\];"]+', re.S)
_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[-+]?(?:nan|inf)", re.I)
_LIST_HEAD = re.compile(r"(?:List<(\w+)>|(?<![\w<])(\w*Field)\b)?\s*(\d+)\s*\(")


class Entry(list):
    """A dictionary value made of several tokens, e.g. ``uniform (1 0 0)``."""


class Dim(list):
    """A ``[ ... ]`` group: dimensions or a unit."""


def _strip_comments(text: str) -> str:
    return _COMMENT.sub(lambda m: m.group(0) if m.group(0).startswith('"') else " ", text)


def _conv(t: str):
    if t.startswith('"') and t.endswith('"') and len(t) >= 2:
        return t[1:-1]
    try:
        return int(t)
    except ValueError:
        pass
    try:
        return float(t)
    except ValueError:
        return t


def _parse_value(toks, i):
    t = toks[i]
    if t == "(":
        out, i = [], i + 1
        while i < len(toks) and toks[i] != ")":
            if toks[i] == ";":
                i += 1
                continue
            v, i = _parse_value(toks, i)
            out.append(v)
        return out, i + 1
    if t == "[":
        out, i = Dim(), i + 1
        while i < len(toks) and toks[i] != "]":
            out.append(_conv(toks[i]))
            i += 1
        return out, i + 1
    if t == "{":
        return _parse_entries(toks, i + 1, "}")
    return _conv(t), i + 1


def _parse_entries(toks, i, end=None):
    d = {}
    n = len(toks)
    while i < n:
        t = toks[i]
        if t == end:
            return d, i + 1
        if t in (";", ")", "]") or (t == "}" and end != "}"):
            i += 1
            continue
        if t.startswith("#") and not t.startswith("#{"):  # #include "file", #includeEtc, #inputMode, #remove ...
            arg = toks[i + 1] if i + 1 < n and toks[i + 1] not in ("{", "}", ";") else ""
            i += 2 if arg else 1
            text = f"{t} {_conv(arg) if arg else ''}".strip()
            if t in ("#includeFunc", "#includeModel") and i < n and toks[i] == "(":  # residuals(p, U)
                v, i = _parse_value(toks, i)
                text += fmt(v)
            d.setdefault("#directives", []).append(text)
            continue
        if t in ("(", "{", "["):  # a bare list at top level (polyMesh/boundary: N ( ... ))
            v, i = _parse_value(toks, i)
            d.setdefault("__list__", v)
            continue
        key, i = _conv(t), i + 1
        if i < n and toks[i] == "{":
            sub, i = _parse_entries(toks, i + 1, "}")
            d[str(key)] = sub
            continue
        if isinstance(key, int) and i < n and toks[i] == "(":
            v, i = _parse_value(toks, i)
            d["__list__"] = v
            continue
        vals = []
        while i < n and toks[i] not in (";", "}"):
            v, i = _parse_value(toks, i)
            vals.append(v)
        if i < n and toks[i] == ";":
            i += 1
        d[str(key)] = vals[0] if len(vals) == 1 else (Entry(vals) if vals else None)
    return d, i


def parse_dict(text: str) -> dict:
    return _parse_entries(_TOKEN.findall(_strip_comments(text)), 0)[0]


def _banner(head: str) -> dict:
    b = {}
    m = re.search(r"Version:\s*([^\s|]+)", head)
    if m:
        b["version"] = m.group(1)
    m = re.search(r"Website:\s*([^\s|]+)", head)
    if m:
        b["website"] = m.group(1)
    return b


def _header(text: str) -> tuple[dict, int]:
    m = re.search(r"FoamFile\s*\{(.*?)\}", text, re.S)
    if not m:
        return {}, 0
    return parse_dict(m.group(1)), m.end()


def _cut_lists(text: str, data: bytes, binary: bool, scalar_bytes: int, label_bytes: int, lists: list) -> str:
    """Replace long ``N ( ... )`` lists by placeholders ``__LISTk__`` and keep their values in ``lists``."""
    out, pos = [], 0
    while True:
        m = _LIST_HEAD.search(text, pos)
        if not m:
            break
        n = int(m.group(3))
        kind = m.group(1) or (m.group(2) or "").replace("Field", "") or None
        if kind in ("vector", "scalar", "tensor", "symmTensor", "sphericalTensor", "label"):
            pass
        elif kind is None:
            kind = "?"
        if n < CUT_MIN:
            out.append(text[pos:m.end()])
            pos = m.end()
            continue
        start = m.end()
        nc = NCOMP.get(kind, 1)
        vals = None
        if binary and kind != "?":
            size = label_bytes if kind == "label" else scalar_bytes
            end = start + n * nc * size
            if end <= len(data):
                if n * nc <= MAX_VALUES * 3:
                    fmt = {4: "i", 8: "q"}[size] if kind == "label" else {4: "f", 8: "d"}[size]
                    vals = list(struct.unpack(f"<{n * nc}{fmt}", data[start:end]))
            close = text.find(")", end)
        else:
            depth, close = 1, None
            for pm in re.finditer(r"[()]", text[start:]):
                depth += 1 if pm.group(0) == "(" else -1
                if depth == 0:
                    close = start + pm.start()
                    break
            if close is not None and n * nc <= MAX_VALUES * 3:
                vals = [float(x) for x in _NUM.findall(text, start, close)]
        if close is None or close < 0:
            out.append(text[pos:])
            pos = len(text)
            break
        k = len(lists)
        lists.append({"kind": kind, "n": n, "values": vals})
        out.append(text[pos:m.start()])
        out.append(f" {('List<' + kind + '>') if m.group(1) else ''} __LIST{k}__ ")
        pos = close + 1
    out.append(text[pos:])
    return "".join(out)


def read_foam(path: Path) -> dict | None:
    """Header, banner and parsed body of an OpenFOAM file; long lists are cut out into ``lists``."""
    p = _resolve(Path(path))
    if p is None:
        return None
    data = read_bytes(p)
    text = data.decode("latin-1")
    hdr, hend = _header(text)
    binary = str(hdr.get("format", "ascii")).lower() == "binary"
    arch = str(hdr.get("arch", ""))
    sb = 4 if "scalar=32" in arch else 8
    lb = 8 if "label=64" in arch else 4
    lists = []
    body = _cut_lists(text[hend:], data[hend:], binary, sb, lb, lists)
    try:
        d = parse_dict(body)
    except (IndexError, RecursionError) as e:  # damaged file: keep going
        d = {"#error": str(e)}
    return {"path": str(p), "header": hdr, "banner": _banner(text[:1500]), "dict": d, "lists": lists,
            "size": p.stat().st_size, "binary": binary}


def fmt(v, maxlen=160) -> str:
    """OpenFOAM-like text of a parsed value."""
    if isinstance(v, dict) and not v:
        s = ""
    elif isinstance(v, dict):
        s = "{ " + "; ".join(f"{k} {fmt(x, maxlen)}" for k, x in v.items()) + " }"
    elif isinstance(v, Dim):
        s = "[" + " ".join(fmt(x) for x in v) + "]"
    elif isinstance(v, Entry):
        s = " ".join(fmt(x, maxlen) for x in v)
    elif isinstance(v, list):
        s = "(" + " ".join(fmt(x, maxlen) for x in v) + ")"
    elif isinstance(v, float):
        s = g(v, 6)
    elif v is None:
        s = ""
    else:
        s = str(v)
    return s if len(s) <= maxlen else s[:maxlen - 1] + "…"


def units(dims) -> str:
    """[0 1 -1 0 0 0 0] -> 'm s^-1'; a unit given as text ([m^2/s]) is shown as is."""
    if not isinstance(dims, list) or not dims:
        return ""
    if not all(isinstance(x, (int, float)) for x in dims):
        return " ".join(str(x) for x in dims)
    parts = []
    for name, e in zip(DIMS, dims):
        if e:
            parts.append(name if e == 1 else f"{name}^{g(e)}")
    return " ".join(parts) or "-"


def _get(d: dict | None, *keys, default=None):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return default
        d = d[k]
    return d


# --------------------------------------------------------------------------- #
# Fields
# --------------------------------------------------------------------------- #
def _stats(lst: dict) -> dict:
    vals, kind = lst.get("values"), lst["kind"]
    s = {"n": lst["n"], "kind": kind}
    if not vals:
        return s
    nc = NCOMP.get(kind, 1)
    if nc == 1:
        mag = vals
    else:
        mag = [math.sqrt(sum(vals[i + c] ** 2 for c in range(nc))) for i in range(0, len(vals) - nc + 1, nc)]
        if nc == 3:
            for c, ax in enumerate("xyz"):
                comp = vals[c::3]
                s[ax] = (min(comp), max(comp))
    fin = [v for v in mag if math.isfinite(v)]
    if fin:
        s.update(min=min(fin), max=max(fin), mean=sum(fin) / len(fin))
    if len(fin) < len(mag):
        s["non_finite"] = len(mag) - len(fin)
    if len(mag) <= MAX_VALUES:
        s["_values"] = mag
    return s


def _value_text(v, lists) -> tuple[str, dict | None]:
    """Text of a field value and, for a nonuniform list, its statistics."""
    if isinstance(v, Entry) and v and v[0] == "uniform":
        return "uniform " + fmt(v[1] if len(v) == 2 else Entry(v[1:])), None
    if isinstance(v, Entry) and v and v[0] == "nonuniform":
        ph = next((x for x in v if isinstance(x, str) and x.startswith("__LIST")), None)
        if ph:
            st = _stats(lists[int(ph[6:-2])])
            txt = f"nonuniform, {st['n']} values"
            if "min" in st:
                txt += f" ({'|v| ' if NCOMP.get(st['kind'], 1) > 1 else ''}{g(st['min'])} .. {g(st['max'])})"
            return txt, st
        inline = next((x for x in v if isinstance(x, list) and not isinstance(x, Dim)), None)
        kind = next((x[5:-1] for x in v if isinstance(x, str) and x.startswith("List<")), "scalar")
        if inline is not None:  # a short list kept in the text
            flat = [y for x in inline for y in (x if isinstance(x, list) else [x]) if isinstance(y, (int, float))]
            st = _stats({"kind": kind, "n": len(inline), "values": [float(y) for y in flat]})
            return f"nonuniform, {st['n']} values" + (f" ({g(st['min'])} .. {g(st['max'])})" if "min" in st else ""), st
        return "nonuniform " + fmt(Entry(v[1:]), 80), None
    return fmt(v, 120), None


def read_field(path: Path) -> dict:
    f = read_foam(path)
    if f is None:
        return {"name": path.name, "error": "not found"}
    d = f["dict"]
    cls = str(f["header"].get("class", ""))
    out = {"name": Path(f["path"]).name.replace(".gz", ""), "class": cls, "dimensions": units(d.get("dimensions")),
           "binary": f["binary"], "size_kb": round(f["size"] / 1024, 1), "banner": f["banner"]}
    txt, st = _value_text(d.get("internalField"), f["lists"])
    out["internal"] = txt
    if st:
        out["stats"] = st
    elif isinstance(d.get("internalField"), Entry) and d["internalField"][0] == "uniform":
        u = d["internalField"][1] if len(d["internalField"]) == 2 else None
        if isinstance(u, (int, float)):
            out["stats"] = {"min": u, "max": u, "mean": u, "uniform": True}
        elif isinstance(u, list) and all(isinstance(x, (int, float)) for x in u):
            m = math.sqrt(sum(x * x for x in u))
            out["stats"] = {"min": m, "max": m, "mean": m, "uniform": True}
    bnd = {}
    for patch, bc in (d.get("boundaryField") or {}).items():
        if not isinstance(bc, dict):
            continue
        b = {"type": str(bc.get("type", ""))}
        for k, v in bc.items():
            if k == "type":
                continue
            b[k] = _value_text(v, f["lists"])[0] if k in ("value", "inletValue", "refValue", "uniformValue", "gradient") else fmt(v, 120)
        bnd[str(patch)] = b
    out["boundary"] = bnd
    return out


def _is_field_file(p: Path) -> bool:
    if not p.is_file() or p.name.startswith(".") or p.suffix in (".orig", ".bak", ".swp"):
        return False
    try:
        with open(p, "rb") as fh:
            head = fh.read(1200)
        if p.suffix == ".gz":
            return True
        return b"FoamFile" in head and re.search(rb"class\s+(vol|surface|point)\w*Field", head) is not None
    except OSError:
        return False


def read_time_dir(folder: Path, with_fields=True) -> dict:
    files = sorted(q for q in folder.iterdir() if _is_field_file(q))
    out = {"name": folder.name, "time": _num_or_none(folder.name), "fields": [q.name.replace(".gz", "") for q in files],
           "size_kb": round(sum(q.stat().st_size for q in files) / 1024, 1)}
    tf = read_foam(folder / "uniform" / "time")
    if tf:
        out["deltaT"] = tf["dict"].get("deltaT")
        out["index"] = tf["dict"].get("index")
    if with_fields:
        out["field_info"] = [read_field(q) for q in files]
    return out


def _num_or_none(s):
    try:
        return float(s)
    except ValueError:
        return None


# --------------------------------------------------------------------------- #
# Mesh
# --------------------------------------------------------------------------- #
def _raw_list(path: Path, kind: str):
    """points / owner / faces of constant/polyMesh as plain Python lists (ASCII or binary)."""
    p = _resolve(path)
    if p is None:
        return None
    data = read_bytes(p)
    text = data.decode("latin-1")
    hdr, hend = _header(text)
    binary = str(hdr.get("format", "ascii")).lower() == "binary"
    arch = str(hdr.get("arch", ""))
    sb, lb = (4 if "scalar=32" in arch else 8), (8 if "label=64" in arch else 4)
    lf = "q" if lb == 8 else "i"

    def head(pos):
        m = re.compile(r"(\d+)\s*\(").search(text, pos)
        return (int(m.group(1)), m.end()) if m else (None, None)

    n, start = head(hend)
    if n is None:
        return None
    if kind == "points":
        if binary:
            v = struct.unpack(f"<{3 * n}{'d' if sb == 8 else 'f'}", data[start:start + 3 * n * sb])
        else:
            v = [float(x) for x in _NUM.findall(text, start, text.rfind(")"))][:3 * n]
        return [(v[i], v[i + 1], v[i + 2]) for i in range(0, 3 * n, 3)]
    if kind == "owner":
        if binary:
            return list(struct.unpack(f"<{n}{lf}", data[start:start + n * lb]))
        return [int(x) for x in re.findall(r"-?\d+", text[start:text.rfind(")")])][:n]
    if kind == "faces":
        if binary or "faceCompactList" in str(hdr.get("class", "")):
            if binary:
                offs = struct.unpack(f"<{n}{lf}", data[start:start + n * lb])
                m, s2 = head(start + n * lb + 1)
                flat = struct.unpack(f"<{m}{lf}", data[s2:s2 + m * lb])
            else:
                end = text.find(")", start)
                offs = [int(x) for x in re.findall(r"\d+", text[start:end])]
                m, s2 = head(end + 1)
                flat = [int(x) for x in re.findall(r"\d+", text[s2:text.find(")", s2)])]
            return [list(flat[offs[i]:offs[i + 1]]) for i in range(len(offs) - 1)]
        ints = [int(x) for x in re.findall(r"\d+", text[start:text.rfind(")")])]
        faces, i = [], 0
        while i < len(ints) and len(faces) < n:
            k = ints[i]
            faces.append(ints[i + 1:i + 1 + k])
            i += 1 + k
        return faces
    return None


def read_polymesh(case: Path, warnings: list) -> dict | None:
    pm = case / "constant" / "polyMesh"
    if not pm.is_dir():
        return None
    mesh = {"source": "constant/polyMesh"}
    own = _resolve(pm / "owner")
    if own:
        if own.suffix == ".gz":
            head = read_bytes(own)[:2000]
        else:
            with open(own, "rb") as fh:
                head = fh.read(2000)
        m =re.search(rb'note\s+"([^"]*)"', head)
        if m:
            for k, v in re.findall(r"(\w+):\s*(\d+)", m.group(1).decode("latin-1")):
                mesh[k] = int(v)
    b = read_foam(pm / "boundary")
    patches = []
    if b:
        lst = b["dict"].get("__list__") or []
        for i in range(0, len(lst) - 1, 2):
            if isinstance(lst[i + 1], dict):
                d = lst[i + 1]
                patches.append({"name": str(lst[i]), "type": str(d.get("type", "")), "nFaces": d.get("nFaces"),
                                "startFace": d.get("startFace"), "groups": re.sub(r"^List<\w+>\s*\d+\s*", "", fmt(d.get("inGroups", ""))).strip("()")[:60],
                                "extra": {k: fmt(v, 60) for k, v in d.items() if k not in ("type", "nFaces", "startFace", "inGroups")}})
    mesh["patches"] = patches
    pts_file = _resolve(pm / "points")
    if pts_file:  # the boundary file is always ASCII; points tells the write format
        mesh["format"] = "binary" if re.search(rb"format\s+binary", read_bytes(pts_file)[:1500]) else "ascii"
    if pts_file and pts_file.stat().st_size < 400 * 2 ** 20:
        try:
            pts = _raw_list(pm / "points", "points")
            if pts:
                mesh["nPoints"] = mesh.get("nPoints", len(pts))
                mesh["bbox"] = [min(p[0] for p in pts), max(p[0] for p in pts), min(p[1] for p in pts),
                                max(p[1] for p in pts), min(p[2] for p in pts), max(p[2] for p in pts)]
                mesh["_points"] = pts
        except (struct.error, ValueError, IndexError) as e:
            warnings.append(f"polyMesh/points: {e}")
    zones = [z for z in ("cellZones", "faceZones", "pointZones") if _resolve(pm / z)]
    if zones:
        mesh["zones"] = zones
    if (pm / "sets").is_dir():
        mesh["sets"] = sorted(q.name for q in (pm / "sets").iterdir())
    return mesh


def read_blockmesh(path: Path) -> dict | None:
    f = read_foam(path)
    if not f:
        return None
    d = f["dict"]
    scale = d.get("convertToMeters", d.get("scale", 1))
    scale = scale if isinstance(scale, (int, float)) else 1
    verts = [tuple(float(x) * scale for x in v) for v in (d.get("vertices") or []) if isinstance(v, list) and len(v) == 3
             and all(isinstance(x, (int, float)) for x in v)]
    blocks, items = [], d.get("blocks") or []
    i = 0
    while i < len(items):
        if items[i] == "hex" and i + 2 < len(items):
            vi = items[i + 1]
            j = i + 2
            zone = None
            if isinstance(items[j], str) and not isinstance(items[j], list):
                zone, j = items[j], j + 1
            cells = items[j] if j < len(items) and isinstance(items[j], list) else []
            grading = ""
            if j + 1 < len(items) and isinstance(items[j + 1], str):
                grading = items[j + 1] + (" " + fmt(items[j + 2]) if j + 2 < len(items) else "")
            n = 1
            for c in cells:
                n *= int(c) if isinstance(c, (int, float)) else 1
            blocks.append({"vertices": vi, "cells": cells, "n": n, "zone": zone, "grading": grading})
            i = j + 1
        else:
            i += 1
    patches = []
    bnd = d.get("boundary") or d.get("patches") or []
    for k in range(0, len(bnd) - 1):
        if isinstance(bnd[k], str) and isinstance(bnd[k + 1], dict):
            faces = bnd[k + 1].get("faces") or []
            patches.append({"name": bnd[k], "type": str(bnd[k + 1].get("type", "")), "faces": len(faces), "_faces": faces})
    return {"file": Path(f["path"]).name, "scale": scale, "vertices": len(verts), "blocks": blocks,
            "cells": sum(b["n"] for b in blocks), "patches": patches, "_verts": verts,
            "edges": len(d.get("edges") or []) // 3 if isinstance(d.get("edges"), list) else 0,
            "merge_pairs": len(d.get("mergePatchPairs") or []) if isinstance(d.get("mergePatchPairs"), list) else 0,
            "banner": f["banner"], "_dict": d}


def read_pdrblockmesh(path: Path) -> dict | None:
    f = read_foam(path)
    if not f:
        return None
    d = f["dict"]
    scale = d.get("scale", 1) if isinstance(d.get("scale", 1), (int, float)) else 1
    axes, n = {}, 1
    for ax in "xyz":
        a = d.get(ax) or {}
        pts = [float(x) * scale for x in (a.get("points") or []) if isinstance(x, (int, float))]
        nc = [int(x) for x in (a.get("nCells") or []) if isinstance(x, (int, float))]
        axes[ax] = {"range": (min(pts), max(pts)) if pts else None, "cells": sum(nc)}
        n *= max(sum(nc), 1)
    patches = []
    bnd = d.get("boundary") or []
    for k in range(0, len(bnd) - 1):
        if isinstance(bnd[k], str) and isinstance(bnd[k + 1], dict):
            patches.append({"name": bnd[k], "type": str(bnd[k + 1].get("type", "")),
                            "faces": fmt(bnd[k + 1].get("faces", ""))})
    return {"file": Path(f["path"]).name, "scale": scale, "axes": axes, "cells": n, "patches": patches, "banner": f["banner"]}


def read_snappy(path: Path) -> dict | None:
    f = read_foam(path)
    if not f:
        return None
    d = f["dict"]
    cm = d.get("castellatedMeshControls") or {}
    surf = cm.get("refinementSurfaces") or {}
    return {"file": Path(f["path"]).name, "castellatedMesh": d.get("castellatedMesh"), "snap": d.get("snap"),
            "addLayers": d.get("addLayers"), "geometry": list((d.get("geometry") or {}).keys()),
            "refinementSurfaces": {k: fmt(v.get("level", "") if isinstance(v, dict) else v) for k, v in surf.items()},
            "refinementRegions": {k: fmt(v.get("levels", v.get("mode", "")) if isinstance(v, dict) else v)
                                  for k, v in (cm.get("refinementRegions") or {}).items()},
            "locationInMesh": fmt(cm.get("locationInMesh") or cm.get("locationsInMesh") or ""),
            "maxGlobalCells": cm.get("maxGlobalCells"), "nCellsBetweenLevels": cm.get("nCellsBetweenLevels"),
            "layers": {k: fmt(v.get("nSurfaceLayers", "")) for k, v in (_get(d, "addLayersControls", "layers") or {}).items()
                       if isinstance(v, dict)}}


# --------------------------------------------------------------------------- #
# Logs and postProcessing
# --------------------------------------------------------------------------- #
_LOG_NAME = re.compile(r"^(log\b.*|.*\.log|.*log.*\.txt)$", re.I)


def read_log(path: Path) -> dict:
    text = read_bytes(path).decode("latin-1", "replace")
    r = {"file": path.name, "banner": _banner(text[:1500]), "size_kb": round(len(text) / 1024, 1)}
    for key in ("Build", "Exec", "Date", "Time", "Host", "Case", "nProcs", "Arch"):
        m = re.search(rf"^{key}\s*:\s*(.+)$", text, re.M)
        if m:
            r[key.lower()] = m.group(1).strip()
    m = re.search(r"Creating block mesh|blockMesh", r.get("exec", ""))
    times, cos, res, exe = [], [], {}, []
    cur = None
    for m in re.finditer(r"^(?:Time|Time =)\s*=?\s*([-+0-9.eE]+)s?\s*$|^Courant Number mean:\s*(\S+)\s+max:\s*(\S+)"
                         r"|Solving for (\w+), Initial residual = (\S+?),|^ExecutionTime = (\S+) s\s+ClockTime = (\S+) s", text, re.M):
        if m.group(1) is not None:
            cur = _num_or_none(m.group(1))
            times.append(cur)
            continue
        if m.group(2) is not None and cur is not None:
            cos.append((cur, _num_or_none(m.group(2)), _num_or_none(m.group(3))))
        elif m.group(4) is not None and cur is not None:
            series = res.setdefault(m.group(4), {})
            series.setdefault(cur, _num_or_none(m.group(5)))  # first solve of the step
        elif m.group(6) is not None:
            exe.append((cur, _num_or_none(m.group(6)), _num_or_none(m.group(7))))
    r["steps"] = len(times)
    if times:
        r["time_range"] = (times[0], times[-1])
    r["_courant"] = cos
    r["_residuals"] = {k: sorted(v.items()) for k, v in res.items()}
    if exe:
        r["execution_s"], r["clock_s"] = exe[-1][1], exe[-1][2]
    r["finished"] = bool(re.search(r"^End\s*$", text, re.M))
    r["errors"] = [" ".join(x.split())[:300] for x in re.findall(r"--> FOAM FATAL (?:IO )?ERROR.*?(?:\n\s*\n)", text + "\n\n", re.S)][:5]
    warns = re.findall(r"--> FOAM Warning\s*:?\s*(.*?)(?:\n\s*\n)", text + "\n\n", re.S)
    r["warnings"] = sorted({" ".join(w.split())[:200] for w in warns})[:10]
    r["n_warnings"] = len(warns)
    mi = {}
    for k in ("boundingBox", "nPoints", "nCells", "nFaces", "nInternalFaces"):
        m = re.search(rf"^\s*{k}:\s*(.+)$", text, re.M)
        if m:
            mi[k] = _conv(m.group(1).strip())
    if mi:
        r["mesh_info"] = mi
        r["patches"] = [{"name": m.group(4), "start": int(m.group(2)), "size": int(m.group(3))}
                        for m in re.finditer(r"patch (\d+) \(start: (\d+) size: (\d+)\) name: (\S+)", text)]
    m = re.search(r"^\s*(Mesh OK\.|Failed \d+ mesh checks\.)", text, re.M)
    if m:
        r["checkMesh"] = m.group(1)
        r["checkMesh_details"] = [" ".join(x.split()) for x in re.findall(r"^\s*\*\*\*.*$", text, re.M)][:10]
    return r


def read_postprocessing(case: Path, limit=40) -> list[dict]:
    root = case / "postProcessing"
    if not root.is_dir():
        return []
    out = []
    for p in sorted(root.rglob("*")):
        if len(out) >= limit:
            break
        if not p.is_file() or p.suffix.lower() not in (".dat", ".xy", ".csv", "") or p.stat().st_size > 20 * 2 ** 20:
            continue
        try:
            text = p.read_text(encoding="latin-1")
        except OSError:
            continue
        header, rows = [], []
        for ln in text.splitlines():
            s = ln.strip()
            if not s:
                continue
            if s.startswith("#"):
                cols = s.lstrip("#").split()
                if cols and not all(_num_or_none(c.strip("()")) is not None for c in cols):
                    header = cols
                continue
            vals = [_num_or_none(x) for x in re.split(r"[\s,()]+", s) if x]
            if vals and all(v is not None for v in vals):
                rows.append(vals)
        if len(rows) < 2:
            continue
        ncol = min(len(r) for r in rows)
        if len(header) != ncol:
            header = (header + [f"col{i}" for i in range(len(header), ncol)])[:ncol]
        out.append({"file": str(p.relative_to(root)).replace("\\", "/"), "columns": header, "rows": len(rows),
                    "_data": [r[:ncol] for r in rows[:: max(1, len(rows) // 2000)]]})
    return out


# --------------------------------------------------------------------------- #
# OpenFOAM.org or OpenFOAM.com
# --------------------------------------------------------------------------- #
def _version_side(v: str) -> tuple[str | None, str]:
    s = v.strip().lower()
    if re.fullmatch(r"v\d{4}(\.\d+)?", s) or re.fullmatch(r"\d{4}", s):
        return COM, f"version {v} has the vYYMM form of OpenFOAM.com"
    m = re.fullmatch(r"(\d+)(\.\d+)*(-\w+)?|dev", s)
    if m:
        if s == "dev" or int(m.group(1)) >= 4:
            return ORG, f"version {v} is an OpenFOAM.org (Foundation) release number"
        return None, f"version {v} predates the 2016 split of OpenFOAM into two distributions"
    return None, f"version {v}"


# file (relative to the case) -> (side, weight, reason)
FILE_HINTS = [
    ("constant/momentumTransport", ORG, 2, "constant/momentumTransport is the OpenFOAM.org (v8+) name of turbulenceProperties"),
    ("constant/physicalProperties", ORG, 2, "constant/physicalProperties is the OpenFOAM.org (v9+) name of transport/thermophysicalProperties"),
    ("constant/thermophysicalTransport", ORG, 2, "constant/thermophysicalTransport exists only in OpenFOAM.org (v8+)"),
    ("system/fvConstraints", ORG, 2, "system/fvConstraints exists only in OpenFOAM.org (v9+)"),
    ("system/fvModels", ORG, 2, "system/fvModels exists only in OpenFOAM.org (v9+)"),
    ("constant/fvModels", ORG, 2, "constant/fvModels exists only in OpenFOAM.org (v9+)"),
    ("system/surfaceFeaturesDict", ORG, 2, "system/surfaceFeaturesDict is the OpenFOAM.org name (OpenFOAM.com: surfaceFeatureExtractDict)"),
    ("system/PDRblockMeshDict", COM, 3, "system/PDRblockMeshDict (PDRblockMesh) exists only in OpenFOAM.com"),
    ("system/surfaceFeatureExtractDict", COM, 2, "system/surfaceFeatureExtractDict is the OpenFOAM.com name (OpenFOAM.org v6+: surfaceFeaturesDict)"),
    ("system/setExprFieldsDict", COM, 3, "system/setExprFieldsDict (setExprFields) exists only in OpenFOAM.com"),
    ("system/setExprBoundaryFieldsDict", COM, 3, "system/setExprBoundaryFieldsDict exists only in OpenFOAM.com"),
    ("system/overInterpolation", COM, 1, "overset meshes are typical of OpenFOAM.com"),
    ("constant/turbulenceProperties", COM, 1, "constant/turbulenceProperties: OpenFOAM.com, or OpenFOAM.org up to v7"),
    ("constant/transportProperties", COM, 1, "constant/transportProperties: OpenFOAM.com, or OpenFOAM.org up to v8"),
    ("system/fvOptions", COM, 1, "system/fvOptions: OpenFOAM.com, or OpenFOAM.org up to v8"),
    ("constant/fvOptions", COM, 1, "constant/fvOptions: OpenFOAM.com, or OpenFOAM.org up to v8"),
]


def detect_flavour(case: Path, banners: list[tuple[str, dict]], control: dict, logs: list[dict], headers: list[tuple[str, dict]]) -> dict:
    ev = []  # (side, weight, source, reason)
    seen_ban = set()
    for src, b in banners:
        key = (b.get("website"), b.get("version"))
        if not b or key in seen_ban:
            continue
        seen_ban.add(key)
        w = (b.get("website") or "").lower()
        if "openfoam.org" in w:
            ev.append((ORG, 3, src, f"file banner names the website {b['website']}"))
        elif "openfoam.com" in w:
            ev.append((COM, 3, src, f"file banner names the website {b['website']}"))
        if b.get("version"):
            side, why = _version_side(b["version"])
            ev.append((side, 3 if side else 0, src, f"file banner: {why}"))
    for lg in logs:
        bd = lg.get("build", "")
        if re.search(r"OPENFOAM=\d{4}|version=v\d{4}", bd):
            ev.append((COM, 3, lg["file"], f"log build line '{bd}' has the OpenFOAM.com form"))
        elif bd and re.match(r"(\d+|dev)\b", bd):
            ev.append((ORG, 3, lg["file"], f"log build line '{bd}' starts with an OpenFOAM.org version"))
        ex = lg.get("exec", "")
        if re.match(r"foam(Multi)?Run\b", ex):
            ev.append((ORG, 3, lg["file"], f"the log was written by {ex.split()[0]}, the OpenFOAM.org (v11+) modular solver runner"))
    solver = control.get("solver")
    app = str(control.get("application", ""))
    if solver and app in ("", "foamRun", "foamMultiRun"):
        ev.append((ORG, 3, "system/controlDict", f"'solver {solver};' selects an OpenFOAM.org (v11+) solver module run by foamRun"))
    if app in ("foamRun", "foamMultiRun"):
        ev.append((ORG, 3, "system/controlDict", f"application {app} exists only in OpenFOAM.org (v11+)"))
    if control.get("regionSolvers"):
        ev.append((ORG, 2, "system/controlDict", "regionSolvers (foamMultiRun) exists only in OpenFOAM.org"))
    for rel, side, w, why in FILE_HINTS:
        if _resolve(case / rel):
            ev.append((side, w, rel, why))
    with_version = [src for src, h in headers if "version" in h]
    if headers:
        if with_version and len(with_version) >= len(headers) / 2:
            ev.append((COM, 1, f"{len(with_version)} files", "FoamFile headers carry 'version 2.0;' (kept by OpenFOAM.com, dropped by OpenFOAM.org v7+)"))
        elif not with_version:
            ev.append((ORG, 1, f"{len(headers)} files", "FoamFile headers have no 'version' entry (OpenFOAM.org v7+ style)"))
    score = {ORG: sum(w for s, w, _, _ in ev if s == ORG), COM: sum(w for s, w, _, _ in ev if s == COM)}
    if score[ORG] == score[COM]:
        flavour, conf = None, "undetermined"
    else:
        flavour = ORG if score[ORG] > score[COM] else COM
        lo, hi = sorted(score.values())
        conf = "certain" if hi >= 3 and lo == 0 else "likely" if hi >= 2 * max(lo, 1) else "uncertain"
    versions = [b.get("version") for _, b in banners if b.get("version")]
    for lg in logs:
        m = re.search(r"version=(v\d{4})", lg.get("build", "")) or re.match(r"(\d+|dev)\b", lg.get("build", ""))
        if m:
            versions.append(m.group(1))
    version = max(set(versions), key=versions.count) if versions else None
    return {"flavour": flavour, "name": FLAVOUR_NAMES.get(flavour, "undetermined"), "version": version,
            "confidence": conf, "score": score,
            "evidence": [{"side": s or "neutral", "weight": w, "source": src, "reason": why} for s, w, src, why in ev]}


# --------------------------------------------------------------------------- #
# Case
# --------------------------------------------------------------------------- #
def _is_case(p: Path) -> bool:
    return (p / "system" / "controlDict").is_file() or (p / "system" / "controlDict.gz").is_file()


def find_cases(arg: str, depth=6) -> list[Path]:
    p = Path(arg).expanduser().resolve()
    if not p.exists():
        sys.exit(f"Path not found: {p}")
    start = p if p.is_dir() else p.parent
    for q in [start, *start.parents][:4]:  # a file or sub-folder inside a case
        if _is_case(q) and (q == start or p.is_file() or q in p.parents):
            return [q]
    found = []

    def walk(d: Path, k: int):
        if _is_case(d):
            found.append(d)
            return
        if k <= 0:
            return
        try:
            subs = sorted(x for x in d.iterdir() if x.is_dir() and not x.name.startswith((".", "processor")))
        except OSError:
            return
        for s in subs:
            walk(s, k - 1)

    walk(start, depth)
    if not found:
        sys.exit(f"No OpenFOAM case (system/controlDict) found under {p}")
    return found


def _time_dirs(case: Path) -> list[Path]:
    out = []
    for q in case.iterdir():
        if q.is_dir() and _num_or_none(q.name) is not None and not q.name.startswith(("+", "-")):
            out.append(q)
    return sorted(out, key=lambda q: float(q.name))


def build_case(case: Path) -> dict:
    warnings = []
    sysd, const = case / "system", case / "constant"
    dicts, banners, headers = {}, [], []

    def load(rel):
        f = read_foam(case / rel)
        if f is None:
            return None
        dicts[rel] = f["dict"]
        if f["banner"]:
            banners.append((rel, f["banner"]))
        headers.append((rel, f["header"]))
        return f["dict"]

    control = load("system/controlDict") or {}
    schemes = load("system/fvSchemes") or {}
    solution = load("system/fvSolution") or {}
    decomp = load("system/decomposeParDict")
    for rel in ("constant/momentumTransport", "constant/turbulenceProperties", "constant/physicalProperties",
                "constant/transportProperties", "constant/thermophysicalProperties", "constant/thermophysicalTransport",
                "constant/g", "constant/dynamicMeshDict", "constant/dynamicMotionSolverDict", "system/fvConstraints",
                "system/fvModels", "constant/fvModels", "system/fvOptions", "constant/fvOptions", "system/setFieldsDict",
                "system/topoSetDict", "system/createPatchDict", "system/mapFieldsDict", "system/extrudeMeshDict",
                "system/surfaceFeaturesDict", "system/surfaceFeatureExtractDict", "constant/MRFProperties",
                "constant/radiationProperties", "constant/combustionProperties", "constant/chemistryProperties",
                "constant/reactions", "constant/phaseProperties", "constant/cloudProperties", "constant/waveProperties"):
        load(rel)
    for q in sorted(list(sysd.glob("*")) + (list(const.glob("*")) if const.is_dir() else [])):
        rel = f"{q.parent.name}/{q.name}".replace(".gz", "")
        if q.is_file() and rel not in dicts and not q.name.startswith(".") and q.stat().st_size < 2 * 2 ** 20:
            try:
                with open(q, "rb") as fh:
                    if b"FoamFile" in fh.read(1500):
                        load(rel)
            except OSError:
                pass

    # mesh
    mesh = read_polymesh(case, warnings)
    bm = read_blockmesh(sysd / "blockMeshDict") or read_blockmesh(const / "polyMesh" / "blockMeshDict")
    pdr = read_pdrblockmesh(sysd / "PDRblockMeshDict")
    shm = read_snappy(sysd / "snappyHexMeshDict")
    for f in (bm, pdr, shm):
        if f and f.get("banner"):
            banners.append((f"system/{f['file']}", f["banner"]))

    # fields
    zero = next((case / n for n in ("0", "0.orig", "0.org") if (case / n).is_dir()), None)
    initial = read_time_dir(zero) if zero else None
    times = [t for t in _time_dirs(case) if t.name != (zero.name if zero else None)]
    results = [read_time_dir(t, with_fields=False) for t in times[-MAX_TIMES:]]
    latest = read_time_dir(times[-1]) if times else None
    for f in (initial or {}).get("field_info", []) + (latest or {}).get("field_info", []):
        if f.get("banner"):
            banners.append((f"{(zero or times[-1]).name}/{f['name']}", f["banner"]))
    history = {}
    total = sum(r["size_kb"] for r in results) * 1024
    if 1 < len(results) and total <= MAX_HISTORY_BYTES:
        for t in times[-MAX_TIMES:]:
            for q in sorted(t.iterdir()):
                if not _is_field_file(q):
                    continue
                fi = read_field(q)
                st = fi.get("stats") or {}
                if "min" in st and fi["class"].startswith("vol"):
                    history.setdefault(fi["name"], []).append((float(t.name), st["min"], st["mean"], st["max"]))
    procs = sorted((q for q in case.glob("processor*") if q.is_dir()), key=lambda q: int(re.sub(r"\D", "", q.name) or 0))
    proc = None
    if procs:
        pt = _time_dirs(procs[0])
        proc = {"count": len(procs), "times": [t.name for t in pt], "latest": pt[-1].name if pt else None}

    logs = []
    for q in sorted(case.iterdir()):
        if q.is_file() and _LOG_NAME.match(q.name) and q.stat().st_size < 200 * 2 ** 20:
            try:
                logs.append(read_log(q))
            except OSError:
                pass
    for lg in logs:
        if lg.get("banner"):
            banners.append((lg["file"], lg["banner"]))
        for e in lg.get("errors", []):
            warnings.append(f"{lg['file']}: {e}")
    post = read_postprocessing(case)

    flavour = detect_flavour(case, banners, control, logs, headers)

    # physics
    turb = dicts.get("constant/momentumTransport") or dicts.get("constant/turbulenceProperties") or {}
    sim = turb.get("simulationType")
    model = _get(turb, str(sim), "model") or _get(turb, str(sim), "RASModel") or _get(turb, str(sim), "LESModel") if sim else None
    phys = dicts.get("constant/physicalProperties") or dicts.get("constant/transportProperties") or {}
    thermo = dicts.get("constant/thermophysicalProperties") or (phys if "thermoType" in phys else {})
    physics = {
        "Turbulence": (f"{sim}" + (f" - {model}" if model else "")) if sim else None,
        "Turbulence file": next((k for k in ("constant/momentumTransport", "constant/turbulenceProperties") if k in dicts), None),
        "Viscosity model": fmt(phys.get("viscosityModel") or phys.get("transportModel") or ""),
        "Kinematic viscosity nu": fmt(phys.get("nu")) if phys.get("nu") is not None else None,
        "Density rho": fmt(phys.get("rho")) if phys.get("rho") is not None else None,
        "Thermophysical model": fmt(_get(thermo, "thermoType", "type") or "") if thermo else None,
        "Equation of state": fmt(_get(thermo, "thermoType", "equationOfState") or "") if thermo else None,
        "Gravity": fmt(dicts.get("constant/g", {}).get("value")) if dicts.get("constant/g") else None,
        "Phases": fmt(dicts.get("constant/transportProperties", {}).get("phases") or
                      dicts.get("constant/phaseProperties", {}).get("phases") or ""),
        "Dynamic mesh": fmt(dicts.get("constant/dynamicMeshDict", {}).get("dynamicFvMesh") or
                            dicts.get("constant/dynamicMeshDict", {}).get("motionSolver") or ""),
        "fvModels / fvOptions": ", ".join(k for k in ("system/fvModels", "constant/fvModels", "system/fvConstraints",
                                                      "system/fvOptions", "constant/fvOptions") if k in dicts),
    }
    physics = {k: v for k, v in physics.items() if v not in (None, "")}

    # time control
    app = control.get("application")
    solver = control.get("solver")
    ctrl = {k: fmt(control.get(k)) for k in ("application", "solver", "startFrom", "startTime", "stopAt", "endTime", "deltaT",
                                             "writeControl", "writeInterval", "purgeWrite", "writeFormat", "writePrecision",
                                             "writeCompression", "timeFormat", "adjustTimeStep", "maxCo", "maxAlphaCo",
                                             "maxDeltaT", "runTimeModifiable", "libs") if control.get(k) is not None}
    funcs = []
    fo = control.get("functions") or {}
    if isinstance(fo, dict):
        for k, v in fo.items():
            if k == "#directives":
                funcs += [{"name": x.split(None, 1)[-1], "type": x.split(None, 1)[0], "detail": ""} for x in v]
            elif isinstance(v, dict):
                funcs.append({"name": k, "type": str(v.get("type", "")), "detail": fmt({x: y for x, y in v.items()
                                                                                       if x not in ("type", "libs")}, 140)})
    for x in control.get("#directives", []) if isinstance(control.get("#directives"), list) else []:
        if x.startswith("#includeFunc"):
            funcs.append({"name": x.split(None, 1)[-1], "type": "#includeFunc", "detail": ""})

    algo = next((a for a in ("PIMPLE", "PISO", "SIMPLE") if isinstance(solution.get(a), dict)), None)
    lin = []
    for k, v in (solution.get("solvers") or {}).items():
        if isinstance(v, dict):
            lin.append({"field": k, "solver": fmt(v.get("solver", "")), "preconditioner": fmt(v.get("preconditioner", v.get("smoother", ""))),
                        "tolerance": fmt(v.get("tolerance", "")), "relTol": fmt(v.get("relTol", "")),
                        "other": fmt({x: y for x, y in v.items() if x not in ("solver", "preconditioner", "smoother", "tolerance", "relTol")}, 100)})
    scheme_rows = []
    for grp in ("ddtSchemes", "gradSchemes", "divSchemes", "laplacianSchemes", "interpolationSchemes", "snGradSchemes", "wallDist", "fluxRequired"):
        for k, v in (schemes.get(grp) or {}).items():
            scheme_rows.append((grp, k, fmt(v)))

    # checks
    patch_names = [p["name"] for p in (mesh or {}).get("patches", [])] or [p["name"] for p in (bm or {}).get("patches", [])] \
        or [p["name"] for p in (pdr or {}).get("patches", [])]
    for f in (initial or {}).get("field_info", []):
        if f.get("error") or not f.get("boundary"):
            continue
        missing = [p for p in patch_names if p not in f["boundary"] and not any(re.fullmatch(k.strip('"'), p) for k in f["boundary"]
                                                                                    if re.search(r"[.*|(]", k))]
        if missing and patch_names:
            warnings.append(f"field {f['name']}: no boundary condition for patch(es) {', '.join(missing[:6])}")
    if not mesh and not bm and not pdr and not shm:
        warnings.append("no mesh: neither constant/polyMesh nor a blockMesh / snappyHexMesh dictionary")
    elif not mesh:
        warnings.append("constant/polyMesh is missing - the mesh has not been generated in this case folder")
    if latest is None and logs:
        pass
    for lg in logs:
        if lg.get("steps") and not lg["finished"] and not lg.get("errors"):
            warnings.append(f"{lg['file']}: no 'End' - the run stopped early or is still running")
    if decomp and procs and decomp.get("numberOfSubdomains") not in (None, len(procs)):
        warnings.append(f"decomposeParDict asks for {decomp.get('numberOfSubdomains')} subdomains, {len(procs)} processor folders exist")

    cells = (mesh or {}).get("nCells") or next((lg["mesh_info"].get("nCells") for lg in logs if lg.get("mesh_info")), None) \
        or (bm or {}).get("cells") or (pdr or {}).get("cells")
    run_state = ("results written" if times else "decomposed results" if proc and proc["latest"] not in (None, "0") else
                 "mesh only" if mesh else "set-up only")
    summary = {
        "Case": case.name, "Distribution": flavour["name"] + (f" ({flavour['confidence']})" if flavour["flavour"] else ""),
        "Version": flavour["version"], "Solver": solver or app,
        "Runner": "foamRun (solver module)" if solver and not app else None,
        "Time": f"{fmt(control.get('startTime'))} .. {fmt(control.get('endTime'))}, deltaT {fmt(control.get('deltaT'))}",
        "Cells": cells, "Patches": len(patch_names) or None, "Fields (initial)": ", ".join((initial or {}).get("fields", [])),
        "Written times": len(times) or None, "Latest time": times[-1].name if times else None,
        "Processor folders": proc["count"] if proc else None, "State": run_state,
    }
    files = []
    for q in sorted(case.iterdir()):
        if q.is_file():
            files.append({"name": q.name, "size_kb": round(q.stat().st_size / 1024, 1)})
        elif q.is_dir():
            files.append({"name": q.name + "/", "size_kb": None})
    return {"name": case.name, "path": str(case), "summary": summary, "flavour": flavour, "control": ctrl, "functions": funcs,
            "physics": physics, "algorithm": {"name": algo, "settings": {k: fmt(v) for k, v in (solution.get(algo) or {}).items()}} if algo else None,
            "linear_solvers": lin, "relaxation": fmt(solution.get("relaxationFactors")) if solution.get("relaxationFactors") else None,
            "schemes": scheme_rows,
            "decomposition": {"subdomains": decomp.get("numberOfSubdomains"), "method": fmt(decomp.get("method")),
                              "coeffs": fmt(decomp.get("coeffs") or decomp.get(f"{decomp.get('method')}Coeffs") or "")} if decomp else None,
            "mesh": mesh, "blockmesh": bm, "pdrblockmesh": pdr, "snappy": shm, "initial": initial, "latest": latest,
            "times": [{"name": r["name"], "fields": len(r["fields"]), "size_kb": r["size_kb"], "deltaT": r.get("deltaT"),
                       "index": r.get("index")} for r in results],
            "history": history, "processors": proc, "logs": logs, "postprocessing": post, "warnings": warnings,
            "dictionaries": {k: v for k, v in dicts.items()}, "files": files}


def build_config(arg: str, only: str | None = None) -> dict:
    cases = find_cases(arg)
    if only:
        cases = [c for c in cases if c.name.lower() == only.lower()] or cases
    root = Path(arg).expanduser().resolve()
    root = root if root.is_dir() else root.parent
    return {"root": str(root), "name": root.name, "cases": [build_case(c) for c in cases]}


# --------------------------------------------------------------------------- #
# Terminal
# --------------------------------------------------------------------------- #
def _bc_matrix(fields):
    patches = []
    for f in fields:
        for p in f.get("boundary", {}):
            if p not in patches:
                patches.append(p)
    return patches


def show_case(c, full=False):
    h1(f"OPENFOAM CASE: {c['name']}")
    row("Folder", c["path"])
    h2("Summary")
    for k, v in c["summary"].items():
        row(k, v)
    fl = c["flavour"]
    h2(f"Distribution: {fl['name']}")
    row("Version", fl["version"])
    row("Confidence", f"{fl['confidence']} (score org {fl['score'][ORG]} / com {fl['score'][COM]})")
    for e in fl["evidence"]:
        print(f"    [{e['side']:<12}] {e['source']}: {e['reason']}")
    h2("Time control")
    for k, v in c["control"].items():
        row(k, v)
    for fo in c["functions"]:
        row(f"function {fo['name']}", f"{fo['type']} {fo['detail']}".strip())
    if c["physics"]:
        h2("Physics")
        for k, v in c["physics"].items():
            row(k, v)
    h2("Mesh")
    m = c["mesh"]
    if m:
        row("polyMesh", ", ".join(f"{k} {m[k]}" for k in ("nCells", "nFaces", "nInternalFaces", "nPoints") if m.get(k)) + f" ({m.get('format', '')})")
        if m.get("bbox"):
            b = m["bbox"]
            row("Bounding box", f"x {g(b[0])}..{g(b[1])}, y {g(b[2])}..{g(b[3])}, z {g(b[4])}..{g(b[5])}")
        text_table(["Patch", "Type", "Faces", "Start"], [[p["name"], p["type"], p["nFaces"], p["startFace"]] for p in m["patches"]], indent=4)
    for key, lab in (("blockmesh", "blockMeshDict"), ("pdrblockmesh", "PDRblockMeshDict")):
        bm = c[key]
        if bm:
            row(lab, f"{bm['cells']} cells, scale {g(bm['scale'])}" + (f", {len(bm['blocks'])} block(s)" if "blocks" in bm else ""))
            for p in bm["patches"]:
                row(f"  {p['name']}", f"{p['type']}, {p['faces']} {'face(s)' if isinstance(p['faces'], int) else ''}".strip(), indent=4)
    if c["snappy"]:
        s = c["snappy"]
        row("snappyHexMeshDict", f"geometry {', '.join(s['geometry'])}; castellated {s['castellatedMesh']}, snap {s['snap']}, layers {s['addLayers']}")
    for lg in c["logs"]:
        if lg.get("mesh_info"):
            row(f"Mesh from {lg['file']}", ", ".join(f"{k} {v}" for k, v in lg["mesh_info"].items()))
    for title, td in (("Initial conditions", c["initial"]), (f"Latest time {c['latest']['name']}" if c["latest"] else "", c["latest"])):
        if not td:
            continue
        h2(f"{title} ({td['name']}/)")
        fields = td["field_info"]
        text_table(["Field", "Class", "Units", "Internal field"], [[f["name"], f["class"], f.get("dimensions", ""), f.get("internal", "")]
                                                                  for f in fields], indent=4, maxw=48)
        if title == "Initial conditions":
            patches = _bc_matrix(fields)
            if patches:
                print("    Boundary conditions")
                text_table(["Patch"] + [f["name"] for f in fields],
                           [[p] + [f["boundary"].get(p, {}).get("type", "") for f in fields] for p in patches], indent=6, maxw=24)
    if c["times"]:
        h2(f"Written times ({len(c['times'])})")
        row("Times", ", ".join(t["name"] for t in c["times"][:30]) + (" …" if len(c["times"]) > 30 else ""))
    if c["processors"]:
        row("Processor folders", f"{c['processors']['count']}, times {', '.join(c['processors']['times'][:10])}")
    h2("Numerics")
    if c["algorithm"]:
        row(c["algorithm"]["name"], c["algorithm"]["settings"])
    text_table(["Field", "Solver", "Precond./smoother", "Tolerance", "relTol"],
               [[s["field"], s["solver"], s["preconditioner"], s["tolerance"], s["relTol"]] for s in c["linear_solvers"]], indent=4, maxw=30)
    if full:
        text_table(["Group", "Term", "Scheme"], [list(r) for r in c["schemes"]], indent=4, maxw=40)
    if c["decomposition"]:
        row("Decomposition", f"{c['decomposition']['subdomains']} subdomains, {c['decomposition']['method']} {c['decomposition']['coeffs']}")
    if c["logs"]:
        h2("Logs")
        for lg in c["logs"]:
            row(lg["file"], ", ".join(x for x in (lg.get("exec", ""), lg.get("build", ""), f"{lg['steps']} time steps" if lg["steps"] else "",
                                                  f"{g(lg.get('clock_s'))} s" if lg.get("clock_s") else "", "End" if lg["finished"] else "",
                                                  lg.get("checkMesh", "")) if x))
    if c["postprocessing"]:
        h2("postProcessing")
        for p in c["postprocessing"]:
            row(p["file"], f"{p['rows']} rows: {', '.join(p['columns'][:6])}")
    if full:
        for k, d in c["dictionaries"].items():
            h2(k)
            for kk, vv in d.items():
                row(kk, fmt(vv), indent=4)
    if c["warnings"]:
        h2("Warnings")
        for w in c["warnings"]:
            print(f"  ! {w}")


def show(cfg, full=False):
    for c in cfg["cases"]:
        show_case(c, full)
    print()


# --------------------------------------------------------------------------- #
# HTML
# --------------------------------------------------------------------------- #
EXTRA_CSS = """
svg.map .cell{stroke:none} svg.map .mesh{fill:none;stroke:var(--muted);stroke-width:.4} svg.map .blk{fill:var(--accs);fill-opacity:.5;stroke:var(--acc);stroke-width:1}
svg.map .cell:hover{stroke:var(--ink);stroke-width:1.2}
.verdict{display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin:4px 0 10px}
.verdict b{font-size:20px;color:var(--acc)} .tag{font-size:11px;border-radius:10px;padding:1px 8px;font-weight:600}
.tag.org{background:#e6f0fc;color:#1b64be} .tag.com{background:#fdecea;color:#b02a2a} .tag.neutral{background:var(--accs);color:var(--muted)}
[data-theme=dark] .tag.org{background:#18243a;color:#8fb4ec} [data-theme=dark] .tag.com{background:#3a1d1d;color:#f3a1a1}
.cbar{display:flex;align-items:center;gap:8px;font-size:12px;color:var(--muted);margin:2px 0 10px} .cbar i{display:inline-block;width:220px;height:10px;border-radius:2px}
"""


def _ramp(t: float, steps) -> str:
    t = 0.0 if not math.isfinite(t) else min(1.0, max(0.0, t))
    x = t * (len(steps) - 1)
    i = min(int(x), len(steps) - 2)
    f = x - i
    a, b = steps[i], steps[i + 1]
    c = [round(int(a[k:k + 2], 16) * (1 - f) + int(b[k:k + 2], 16) * f) for k in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(c)


def _projection(bbox):
    ext = [bbox[1] - bbox[0], bbox[3] - bbox[2], bbox[5] - bbox[4]]
    thin = ext.index(min(ext))
    a, b = [k for k in range(3) if k != thin]
    return thin, a, b


def _cells2d(c):
    """Polygons (cell -> 2D points) of a one-cell-thick mesh, from the faces of its empty / wedge patches."""
    m = c["mesh"]
    if not m or not m.get("_points") or not m.get("bbox") or (m.get("nCells") or 0) > MAX_MAP_CELLS:
        return None
    flat = [p for p in m["patches"] if p["type"] in ("empty", "wedge") and p["nFaces"]]
    if not flat:
        return None
    pm = Path(c["path"]) / "constant" / "polyMesh"
    try:
        faces = _raw_list(pm / "faces", "faces")
        owner = _raw_list(pm / "owner", "owner")
    except (struct.error, ValueError, IndexError):
        return None
    if not faces or not owner:
        return None
    pts = m["_points"]
    thin, a, b = _projection(m["bbox"])
    mid = (m["bbox"][2 * thin] + m["bbox"][2 * thin + 1]) / 2
    polys = {}
    for p in flat:
        for fi in range(p["startFace"], p["startFace"] + p["nFaces"]):
            if fi >= len(faces) or fi >= len(owner):
                break
            f = faces[fi]
            if sum(pts[v][thin] for v in f) / len(f) > mid:
                continue
            polys.setdefault(owner[fi], [(pts[v][a], pts[v][b]) for v in f])
    return {"polys": polys, "axes": ("xyz"[a], "xyz"[b])} if polys else None


def _map_svg(geo, values, label, unit):
    polys = geo["polys"]
    F = MapFrame([pt for poly in polys.values() for pt in poly], w=760, hmax=560, pad=0.02)
    if values is None:
        o = [f'<polygon points="{F.pts(poly)}" class="mesh"><title>cell {ci}</title></polygon>' for ci, poly in polys.items()]
        return F.svg(o) + f'<p class="muted">{len(polys)} cells, {geo["axes"][0]}-{geo["axes"][1]} plane</p>'
    fin = [values[ci] for ci in polys if ci < len(values) and math.isfinite(values[ci])]
    if not fin:
        return ""
    lo, hi = min(fin), max(fin)
    div = lo < 0 < hi
    if div:
        r = max(abs(lo), abs(hi))
        norm, steps, lo_s, hi_s = (lambda v: (v + r) / (2 * r)), DIV, -r, r
    else:
        span = (hi - lo) or 1.0
        norm, steps, lo_s, hi_s = (lambda v: (v - lo) / span), SEQ, lo, hi
    o = []
    for ci, poly in polys.items():
        v = values[ci] if ci < len(values) else float("nan")
        o.append(f'<polygon points="{F.pts(poly)}" class="cell" fill="{_ramp(norm(v), steps)}"><title>cell {ci}: {_e(label)} = {g(v)} {_e(unit)}</title></polygon>')
    grad = ",".join(steps)
    bar = (f'<div class="cbar"><span>{g(lo_s)}</span><i style="background:linear-gradient(90deg,{grad})"></i><span>{g(hi_s)} {_e(unit)}</span>'
           f'<span>· {_e(label)}{" (diverging about 0)" if div else ""} · {geo["axes"][0]}-{geo["axes"][1]} plane</span></div>')
    return F.svg(o) + bar


def _blockmesh_svg(bm):
    verts = bm["_verts"]
    if len(verts) < 4:
        return ""
    bbox = [min(v[0] for v in verts), max(v[0] for v in verts), min(v[1] for v in verts), max(v[1] for v in verts),
            min(v[2] for v in verts), max(v[2] for v in verts)]
    thin, a, b = _projection(bbox)
    P = [(v[a], v[b]) for v in verts]
    F = MapFrame(P, w=620, hmax=460, pad=0.08)
    o = []
    for blk in bm["blocks"]:
        vi = blk["vertices"]
        if isinstance(vi, list) and len(vi) == 8 and all(isinstance(x, int) and x < len(P) for x in vi):
            for face in ((0, 1, 2, 3), (4, 5, 6, 7)):
                o.append(f'<polygon points="{F.pts([P[vi[k]] for k in face])}" class="blk"><title>block {_e(fmt(blk["cells"]))}</title></polygon>')
            # cell lines (uniform spacing; grading not drawn)
            nc = blk["cells"]
            if isinstance(nc, list) and len(nc) == 3 and all(isinstance(x, int) for x in nc):
                c0, c1, c2, c3 = (P[vi[k]] for k in range(4))
                ni, nj = nc[0], nc[1]
                if ni * nj <= 4000:
                    for i in range(1, ni):
                        t = i / ni
                        p0 = (c0[0] + (c1[0] - c0[0]) * t, c0[1] + (c1[1] - c0[1]) * t)
                        p1 = (c3[0] + (c2[0] - c3[0]) * t, c3[1] + (c2[1] - c3[1]) * t)
                        o.append(f'<polyline points="{F.pts([p0, p1])}" class="mesh"/>')
                    for j in range(1, nj):
                        t = j / nj
                        p0 = (c0[0] + (c3[0] - c0[0]) * t, c0[1] + (c3[1] - c0[1]) * t)
                        p1 = (c1[0] + (c2[0] - c1[0]) * t, c1[1] + (c2[1] - c1[1]) * t)
                        o.append(f'<polyline points="{F.pts([p0, p1])}" class="mesh"/>')
    items = []
    for k, p in enumerate(bm["patches"]):
        col = SERIES[k] if k < len(SERIES) else OTHER
        drawn = False
        for face in p["_faces"]:
            if not (isinstance(face, list) and all(isinstance(x, int) and x < len(P) for x in face)):
                continue
            q = [P[x] for x in face]
            area = 0.5 * abs(sum(q[i][0] * q[i - 1][1] - q[i - 1][0] * q[i][1] for i in range(len(q))))
            if area > 1e-12 * ((bbox[1] - bbox[0]) * (bbox[3] - bbox[2]) + 1e-30):
                continue  # a face in the drawing plane (front / back)
            o.append(f'<polyline points="{F.pts(q)}" fill="none" stroke="{col}" stroke-width="4" stroke-linecap="round">'
                     f'<title>{_e(p["name"])} ({_e(p["type"])})</title></polyline>')
            drawn = True
        items.append((f"border-color:{col}", f"{p['name']} ({p['type']})" + ("" if drawn else " - in the drawing plane"), "ln"))
    for i, (x, y) in enumerate(P):
        o.append(f'<circle cx="{F.X(x):.1f}" cy="{F.Y(y):.1f}" r="2.5" fill="var(--ink)"><title>vertex {i}</title></circle>')
    return F.svg(o) + legend(items) + f'<p class="muted">{"xyz"[a]}-{"xyz"[b]} plane, vertices scaled by {g(bm["scale"])}; cell lines evenly spaced (grading not drawn).</p>'


def _flavour_html(fl) -> str:
    cls = {ORG: "org", COM: "com"}.get(fl["flavour"], "neutral")
    out = [f'<div class="verdict"><b>{_e(fl["name"])}</b>' + (f'<span class="tag {cls}">version {_e(fl["version"])}</span>' if fl["version"] else "")
           + f'<span class="tag neutral">{_e(fl["confidence"])} · score .org {fl["score"][ORG]} / .com {fl["score"][COM]}</span></div>']
    rows = [[f'<span class="tag {({ORG: "org", COM: "com"}).get(e["side"], "neutral")}">{_e(e["side"])}</span>', e["weight"],
             f"<code>{_e(e['source'])}</code>", f'<span class="wrap">{_e(e["reason"])}</span>'] for e in fl["evidence"]]
    out.append(_table(["Points to", "Weight", "Source", "Evidence"], rows, sortable=False))
    out.append('<p class="muted">OpenFOAM.org (The OpenFOAM Foundation, openfoam.org: versions 4-13, dev) and OpenFOAM.com '
               '(ESI-OpenCFD, openfoam.com: v1606 … vYYMM) share their history up to 2016 but differ in file names, solver '
               'set-up and version numbering. Weights: 3 = conclusive (banner, build line, solver module), 2 = a file only one '
               'distribution uses, 1 = a hint that older versions of the other also show.</p>')
    return "".join(out)


def _fields_html(td, patches_order=None, show_bc=True) -> str:
    fields = [f for f in td["field_info"] if not f.get("error")]
    if not fields:
        return '<p class="muted">No field files.</p>'
    out = [_table(["Field", "Class", "Units", "Internal field", "Format", "Size (kB)"],
                  [[_e(f["name"]), _e(f["class"]), _e(f.get("dimensions", "")), f'<span class="wrap">{_e(f.get("internal", ""))}</span>',
                    "binary" if f["binary"] else "ascii", g(f["size_kb"])] for f in fields])]
    if show_bc:
        patches = patches_order or _bc_matrix(fields)
        rows = []
        for p in patches:
            cells = [_e(p)]
            for f in fields:
                bc = f["boundary"].get(p) or next((v for k, v in f["boundary"].items() if re.search(r"[.*|(]", k)
                                                   and re.fullmatch(k.strip('"'), p)), None)
                if bc:
                    extra = "; ".join(f"{k} {v}" for k, v in bc.items() if k != "type")
                    cells.append(f'<span class="wrap"><b>{_e(bc["type"])}</b>{"<br><small class=muted>" + _e(extra) + "</small>" if extra else ""}</span>')
                else:
                    cells.append('<span class="warn">-</span>')
            rows.append(cells)
        out.append("<h4>Boundary conditions</h4>" + _table(["Patch"] + [f["name"] for f in fields], rows, sortable=False))
    return "".join(out)


def _maps_html(c) -> str:
    geo = _cells2d(c)
    if not geo:
        return ""
    td = c["latest"]
    out = []
    shown = 0
    if td:
        rank = {"U": 0, "p": 1, "p_rgh": 1, "alpha.water": 2, "T": 2}
        for f in sorted(td["field_info"], key=lambda f: (rank.get(f["name"], 5), f["name"].lower())):
            st = f.get("stats") or {}
            if not f["class"].startswith("vol") or not st.get("_values") or shown >= 6:
                continue
            nc = NCOMP.get(st.get("kind"), 1)
            lab = f"|{f['name']}|" if nc > 1 else f["name"]
            svg = _map_svg(geo, st["_values"], lab, f.get("dimensions", ""))
            if svg:
                out.append(_blk(f"{_e(lab)} at t = {_e(td['name'])}", svg, f"{g(st.get('min'))} .. {g(st.get('max'))}", open_=shown == 0))
                shown += 1
    if not shown:
        out.append("<h4>Mesh</h4>" + _map_svg(geo, None, "", ""))
    return "".join(out)


def _history_html(c) -> str:
    out = []
    for k, (name, rows) in enumerate(sorted(c["history"].items())):
        if len(rows) < 2:
            continue
        t = [r[0] for r in rows]
        out.append(f"<h4>{_e(name)}</h4>" + svg_lines([("max", SERIES[0], t, [r[3] for r in rows]), ("mean", SERIES[1], t, [r[2] for r in rows]),
                                                       ("min", SERIES[2], t, [r[1] for r in rows])], "time", name, h=200))
    if out:
        out.insert(0, '<p class="muted">Statistics of the internal field in every written time (magnitude for vectors).</p>')
    return "".join(out)


def _logs_html(c) -> str:
    out = []
    for lg in c["logs"]:
        kv = [("Application", lg.get("exec")), ("Build", lg.get("build")), ("Date", " ".join(x for x in (lg.get("date"), lg.get("time")) if x)),
              ("Host", lg.get("host")), ("Processors", lg.get("nprocs")), ("Time steps", lg["steps"] or None),
              ("Time range", " .. ".join(g(x) for x in lg["time_range"]) if lg.get("time_range") else None),
              ("Execution / clock time (s)", f"{g(lg.get('execution_s'))} / {g(lg.get('clock_s'))}" if lg.get("clock_s") else None),
              ("Finished (End)", "yes" if lg["finished"] else "no"), ("Warnings", lg["n_warnings"] or None), ("checkMesh", lg.get("checkMesh"))]
        body = _two(kv)
        if lg.get("mesh_info"):
            body += "<h4>Mesh information</h4>" + _kv(list(lg["mesh_info"].items()))
            if lg.get("patches"):
                body += _table(["Patch", "Start", "Size"], [[_e(p["name"]), p["start"], p["size"]] for p in lg["patches"]], sortable=False)
        res = lg["_residuals"]
        if res:
            series = []
            for k, (fld, pts) in enumerate(list(res.items())[:8]):
                pts = [(t, math.log10(v)) for t, v in pts if v and v > 0]
                if pts:
                    series.append((fld, SERIES[k], [p[0] for p in pts], [p[1] for p in pts]))
            body += "<h4>Initial residuals (log10)</h4>" + svg_lines(series, "time", "log10 residual")
        if lg["_courant"]:
            cs = lg["_courant"]
            body += "<h4>Courant number (max)</h4>" + svg_lines([("max Courant", SERIES[0], [x[0] for x in cs], [x[2] for x in cs])], "time", "Co", h=180)
        if lg.get("checkMesh_details"):
            body += '<ul class="warns">' + "".join(f"<li>{_e(x)}</li>" for x in lg["checkMesh_details"]) + "</ul>"
        if lg["errors"] or lg["warnings"]:
            body += '<ul class="warns">' + "".join(f"<li>{_e(x)}</li>" for x in lg["errors"] + lg["warnings"]) + "</ul>"
        out.append(_blk(f"Log · {_e(lg['file'])}", body, lg.get("exec", ""), open_=len(c["logs"]) == 1))
    return "".join(out)


def _post_html(c) -> str:
    out = []
    for p in c["postprocessing"][:20]:
        data = p["_data"]
        cols = p["columns"]
        series = [(cols[k], SERIES[k - 1], [r[0] for r in data], [r[k] for r in data]) for k in range(1, min(len(cols), 9))]
        out.append(_blk(_e(p["file"]), svg_lines(series, cols[0], "", h=220) + f'<p class="muted">{p["rows"]} rows · columns {_e(", ".join(cols))}</p>',
                        open_=False))
    return "".join(out)


def _case_html(c, ci) -> tuple[str, list]:
    present, out = [], []

    def add(bid, title, body, note="", open_=True):
        if body:
            present.append((bid, title))
            out.append(_blk(title, body, note, open_=open_, bid=bid))

    s = c["summary"]
    tiles = [(s.get("Cells"), "cells"), (s.get("Patches"), "patches"), (s.get("Solver"), "solver"), (s.get("Written times"), "written times"),
             (s.get("Version"), "version"), (s.get("State"), "state")]
    add(f"c{ci}-sum", "Summary", '<div class="stats">' + "".join(f'<div class="stat"><b>{_e(v)}</b><span>{_e(k)}</span></div>'
                                                               for v, k in tiles if v not in (None, "")) + "</div>" + _two(list(s.items())))
    add(f"c{ci}-dist", "OpenFOAM distribution", _flavour_html(c["flavour"]), c["flavour"]["name"])
    tc = _two(list(c["control"].items()))
    if c["functions"]:
        tc += "<h4>Function objects</h4>" + _table(["Name", "Type", "Settings"], [[_e(f["name"]), _e(f["type"]), f'<span class="wrap">{_e(f["detail"])}</span>']
                                                                               for f in c["functions"]])
    add(f"c{ci}-ctl", "Time control (controlDict)", tc)
    if c["physics"]:
        add(f"c{ci}-phy", "Physics", _kv(list(c["physics"].items())))
    # mesh
    mb = []
    m = c["mesh"]
    if m:
        b = m.get("bbox")
        mb.append(_two([("Source", "constant/polyMesh"), ("Format", m.get("format")), ("Cells", m.get("nCells")), ("Faces", m.get("nFaces")),
                        ("Internal faces", m.get("nInternalFaces")), ("Points", m.get("nPoints")),
                        ("Bounding box", f"x {g(b[0])} .. {g(b[1])}, y {g(b[2])} .. {g(b[3])}, z {g(b[4])} .. {g(b[5])}" if b else None),
                        ("Zones", ", ".join(m.get("zones", []))), ("Sets", ", ".join(m.get("sets", [])))]))
        mb.append("<h4>Patches</h4>" + _table(["Patch", "Type", "Faces", "Start face", "Groups", "Other"],
                                              [[_e(p["name"]), _e(p["type"]), p["nFaces"], p["startFace"], _e(p["groups"]), _e(fmt(p["extra"]))]
                                               for p in m["patches"]]))
    for lg in c["logs"]:
        if lg.get("mesh_info") and not m:
            mb.append(f"<h4>Mesh written by {_e(lg.get('exec') or lg['file'])} (from {_e(lg['file'])})</h4>" + _kv(list(lg["mesh_info"].items())))
    bm = c["blockmesh"]
    if bm:
        rows = [[k, _e(fmt(b_["vertices"])), _e(fmt(b_["cells"])), b_["n"], _e(b_["zone"] or ""), _e(b_["grading"])] for k, b_ in enumerate(bm["blocks"])]
        mb.append("<h4>blockMeshDict</h4>" + _two([("Scale", g(bm["scale"])), ("Vertices", bm["vertices"]), ("Blocks", len(bm["blocks"])),
                                                    ("Cells", bm["cells"]), ("Curved edges", bm["edges"] or None), ("Merge patch pairs", bm["merge_pairs"] or None)])
                  + _table(["Block", "Vertices", "Cells", "Count", "Zone", "Grading"], rows, sortable=False) + _blockmesh_svg(bm))
    pdr = c["pdrblockmesh"]
    if pdr:
        mb.append("<h4>PDRblockMeshDict</h4>" + _table(["Axis", "Range", "Cells"], [[ax, f"{g(a['range'][0])} .. {g(a['range'][1])}" if a["range"] else "", a["cells"]]
                                                                                    for ax, a in pdr["axes"].items()], sortable=False)
                  + _table(["Patch", "Type", "Faces (PDR face ids)"], [[_e(p["name"]), _e(p["type"]), _e(p["faces"])] for p in pdr["patches"]], sortable=False)
                  + f'<p class="muted">{pdr["cells"]} cells, scale {g(pdr["scale"])}.</p>')
    sh = c["snappy"]
    if sh:
        mb.append("<h4>snappyHexMeshDict</h4>" + _two([("Castellated / snap / layers", f"{sh['castellatedMesh']} / {sh['snap']} / {sh['addLayers']}"),
                                                       ("Geometry", ", ".join(sh["geometry"])), ("Location in mesh", sh["locationInMesh"]),
                                                       ("Max global cells", sh["maxGlobalCells"]), ("Cells between levels", sh["nCellsBetweenLevels"])])
                  + _kv([(f"surface {k}", v) for k, v in sh["refinementSurfaces"].items()] + [(f"region {k}", v) for k, v in sh["refinementRegions"].items()]
                        + [(f"layers {k}", v) for k, v in sh["layers"].items()]))
    maps = _maps_html(c)
    add(f"c{ci}-mesh", "Mesh", "".join(mb))
    if c["initial"]:
        order = [p["name"] for p in (m or {}).get("patches", [])] or None
        add(f"c{ci}-ic", f"Initial & boundary conditions ({c['initial']['name']}/)", _fields_html(c["initial"], order))
    if c["latest"] or maps:
        lt = c["latest"]
        body = maps + (f"<h4>Fields at t = {_e(lt['name'])}</h4>" + _fields_html(lt, show_bc=False) if lt else "")
        add(f"c{ci}-res", f"Results{' · t = ' + lt['name'] if lt else ''}", body)
    hist = _history_html(c)
    tl = ""
    if c["times"]:
        tl = _table(["Time", "Fields", "Size (kB)", "deltaT", "Index"], [[_e(t["name"]), t["fields"], g(t["size_kb"]), _f(t["deltaT"]), _f(t["index"])]
                                                                       for t in c["times"]])
    if c["processors"]:
        pr = c["processors"]
        tl += f'<p>{pr["count"]} processor folders; times in processor0: {_e(", ".join(pr["times"][:20]))}</p>'
    add(f"c{ci}-time", "Written times", hist + (_blk("Time directories", tl, f"{len(c['times'])}", open_=not hist) if tl else ""))
    num = []
    if c["algorithm"]:
        num.append(f"<h4>{_e(c['algorithm']['name'])}</h4>" + _kv(list(c["algorithm"]["settings"].items())))
    if c["linear_solvers"]:
        num.append("<h4>Linear solvers</h4>" + _table(["Field", "Solver", "Preconditioner / smoother", "Tolerance", "relTol", "Other"],
                                                      [[_e(s_["field"]), _e(s_["solver"]), _e(s_["preconditioner"]), _e(s_["tolerance"]), _e(s_["relTol"]),
                                                        f'<span class="wrap">{_e(s_["other"])}</span>'] for s_ in c["linear_solvers"]]))
    if c["relaxation"]:
        num.append("<h4>Relaxation factors</h4><p><code>" + _e(c["relaxation"]) + "</code></p>")
    if c["schemes"]:
        num.append("<h4>Discretisation schemes</h4>" + _table(["Group", "Term", "Scheme"], [[_e(a), _e(b), _e(v)] for a, b, v in c["schemes"]]))
    if c["decomposition"]:
        d = c["decomposition"]
        num.append("<h4>Decomposition</h4>" + _kv([("Subdomains", d["subdomains"]), ("Method", d["method"]), ("Coefficients", d["coeffs"])]))
    add(f"c{ci}-num", "Numerics", "".join(num), open_=False)
    add(f"c{ci}-log", "Logs", _logs_html(c), f"{len(c['logs'])} file(s)")
    add(f"c{ci}-pp", "postProcessing", _post_html(c), f"{len(c['postprocessing'])} file(s)", open_=False)
    dic = "".join(_blk(_e(k), _table(["Key", "Value"], [[_e(kk), f'<span class="wrap">{_e(fmt(vv, 400))}</span>'] for kk, vv in d.items()]),
                       f"{len(d)} entries", open_=False) for k, d in c["dictionaries"].items())
    add(f"c{ci}-dict", "All dictionaries", '<input class="pfilter" placeholder="filter keys / values…" '
        'style="width:100%;max-width:420px;padding:6px 10px;border:1px solid var(--line);border-radius:6px;'
        'background:var(--panel);color:var(--ink);margin:4px 0 6px">' + dic, f"{len(c['dictionaries'])} files", open_=False)
    add(f"c{ci}-files", "Files in the case folder", _table(["Name", "Size (kB)"], [[_e(f["name"]), g(f["size_kb"]) if f["size_kb"] is not None else ""]
                                                                                 for f in c["files"]]), open_=False)
    return "".join(out), present


def _f(v):
    return g(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else ("" if v is None else _e(v))


def render_html(cfg) -> str:
    nav, body = [], []
    for i, c in enumerate(cfg["cases"]):
        fl = c["flavour"]
        badge = f'<span class="badge">{_e({ORG: ".org", COM: ".com"}.get(fl["flavour"], "?"))} {_e(fl["version"] or "")}</span>'
        badge += f' <span class="badge o">{_e(c["summary"]["State"])}</span>'
        if c["warnings"]:
            badge += f' <span class="badge w">{len(c["warnings"])} warning(s)</span>'
        sec = [f'<section id="c{i}"><h2>{_e(c["name"])} {badge}</h2><p class="muted"><code>{_e(c["path"])}</code></p>']
        if c["warnings"]:
            sec.append('<ul class="warns">' + "".join(f"<li>{_e(w)}</li>" for w in c["warnings"]) + "</ul>")
        h, present = _case_html(c, i)
        sec.append(h + "</section>")
        body.append("".join(sec))
        nav.append(f'<a href="#c{i}"><b>{_e(c["name"])}</b></a>')
        nav += [f'<a class="sub" href="#{b}">{_e(t)}</a>' for b, t in present]
    c0 = cfg["cases"][0]
    sub = f'{len(cfg["cases"])} cases' if len(cfg["cases"]) > 1 else " · ".join(
        str(x) for x in (c0["flavour"]["name"], c0["flavour"]["version"], c0["summary"].get("Solver")) if x)
    return page("OpenFOAM", "ofvue", c0["name"] if len(cfg["cases"]) == 1 else cfg["name"], sub, nav, body, cfg["root"], EXTRA_CSS)


def write_html(cfg, out: Path, open_browser=True):
    return write_page(render_html(cfg), out, open_browser)


# --------------------------------------------------------------------------- #
def main(argv=None, prog=None):
    ap = argparse.ArgumentParser(prog=prog, description="Show the configuration of an OpenFOAM case.")
    ap.add_argument("model", help="case folder (with system/controlDict), any file inside it, or a folder holding cases")
    ap.add_argument("--case", dest="only", metavar="NAME", help="when several cases are found, show only this one")
    ap.add_argument("--all", action="store_true", help="terminal: every dictionary entry and scheme")
    ap.add_argument("--json", metavar="FILE", help="also write the configuration to a JSON file")
    ap.add_argument("--html", nargs="?", const="", metavar="FILE",
                    help="write the configuration as a webpage and open it in the browser, instead of printing it "
                         "(default file: <case>_config.html in the case folder)")
    ap.add_argument("--no-browser", action="store_true", help="with --html, write the page but don't open it")
    a = ap.parse_args(argv)

    cfg = build_config(a.model, a.only)
    if a.html is None:
        show(cfg, a.all)
    else:
        c0 = cfg["cases"][0]
        out = Path(a.html) if a.html else (Path(c0["path"]) / f"{c0['name']}_config.html" if len(cfg["cases"]) == 1
                                           else Path(cfg["root"]) / f"{cfg['name']}_config.html")
        write_html(cfg, out, open_browser=not a.no_browser)
    if a.json:
        Path(a.json).write_text(json.dumps(strip_private(cfg), indent=2, default=str), encoding="utf-8")
        print(f"Configuration written to {a.json}")


if __name__ == "__main__":
    main()
