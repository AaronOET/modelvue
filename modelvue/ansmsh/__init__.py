#!/usr/bin/env python
"""
ANSMSH - show the meshes of ANSYS Fluent and ANSYS Workbench (Mechanical) projects.

    ansmsh                         window listing the projects and meshes of this folder
    ansmsh folder                  the same for another folder
    ansmsh project.wbpj            window on a Workbench project
    ansmsh FFF.msh                 window on one mesh
    ansmsh --info [PATH]           print size, shapes, zones and quality, no window
    ansmsh FFF.msh --html          HTML report with pictures of the mesh, no window

Reads Fluent .msh / .cas (also .gz and .h5), the ds.dat Mechanical writes when it solves, and
.cdb / .inp / .dat files with NBLOCK / EBLOCK sections. ANSYS is not needed and projects are
never changed. Needs numpy (h5py for .h5 files); the window needs pyvista, pyvistaqt and PySide6.

The readers also work alone:

    from modelvue.ansmsh import read_mesh
    m = read_mesh("FFF.msh")
    print(m.summary())
    q = m.metric("Orthogonal quality")
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

from .._common import _blk, _e, _kv, _table, _two, h1, h2, row, strip_private
from .._report import g, legend, page, png_base64, svg_bars, text_table, write_page
from . import projects
from .fluent_mesh import FluentMesh
from .scenes import MeshError, open_scene, read_mesh, scene_of

__all__ = ["build_config", "show", "render_html", "write_html", "main", "read_mesh", "open_scene", "MeshError"]

UNREADABLE = (*MeshError, OSError, EOFError)
BINS = 10


# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
def _walk(item, trail=()):
    """(names of the projects / folders above, item) for every mesh and note below an item."""
    if item.kind in ("mesh", "note"):
        yield trail, item
    else:
        for c in item.children:
            yield from _walk(c, (*trail, item.name))


def find_meshes(arg):
    """-> (root path, [(name, Item)], [notes])"""
    p = Path(arg).expanduser().resolve()
    if not p.exists():
        sys.exit(f"Path not found: {p}")
    if p.is_file() and p.suffix.lower() != ".wbpj":
        return p, [(p.name, projects.Item(p.name, p, str(p), kind="mesh"))], []
    top = projects.scan(p) if p.is_dir() else projects.project(p)
    found, notes = [], []
    for trail, i in _walk(top):
        name = " / ".join([*(trail[1:] if p.is_dir() and top.kind == "folder" else trail), i.name])
        if i.kind == "mesh":
            found.append((name, i))
        else:
            notes.append(f"{name}. {i.tip}")
    if not found:
        sys.exit("\n".join([f"No meshes found in {p}", *notes]))
    return p, found, notes


def _quality(scene):
    out = []
    for name in scene.metrics:
        v = scene.metric(name)
        v = v[np.isfinite(v)]
        if not len(v):
            continue
        q = {"name": scene.metric_title(name), "min": float(v.min()), "mean": float(v.mean()), "max": float(v.max()),
             "best": ("high" if name in scene.best_high else "low") if name in scene.zero_to_one else ""}
        if name in scene.zero_to_one:
            q["histogram"] = np.histogram(np.clip(v, 0, 1), BINS, (0, 1))[0].tolist()
        out.append(q)
    return out


def _parts(scene):
    mesh = scene.mesh
    if isinstance(mesh, FluentMesh):
        def zones(rows, unit):
            return [{"name": z.name, "type": z.type, "zone": z.id, unit: z.count} for z in rows]
        return {"cell_zones": zones(mesh.cell_zones, "cells"), "face_zones": zones(mesh.face_zones, "faces")}
    group = {k: title for title, parts in scene.groups for k in (p.key for p in parts)}
    return {"bodies": [{"name": b.name, "type": scene.parts[("body", i)].type, "material": b.material, "elements": b.count}
                       for i, b in enumerate(mesh.bodies)],
            "regions": [{"name": mesh.region_label(r), "group": group[("region", i)], "type": r.kind,
                         "faces": len(r.faces), "nodes": r.n_nodes} for i, r in enumerate(mesh.regions)]}


def describe_mesh(mesh) -> dict:
    """The configuration of one mesh from :func:`read_mesh`."""
    scene = scene_of(mesh)
    lo, hi = (v[:2 if scene.flat else 3].tolist() for v in scene.bounds)
    fluent = isinstance(mesh, FluentMesh)
    c = {"program": scene.program, "title": scene.title, "dimension": 2 if scene.flat else 3, "unit": scene.unit,
         "nodes": mesh.n_points if fluent else mesh.n_nodes, "elements": mesh.n_cells if fluent else mesh.n_elems,
         "faces": mesh.n_faces if fluent else None, "midside_nodes": scene.has_midside, "shapes": mesh.shape_counts(),
         "bounds": {"min": lo, "max": hi}, "size": [b - a for a, b in zip(lo, hi)], **_parts(scene)}
    c["quality"] = _quality(scene)
    c["warnings"] = []
    if fluent:
        if scene.warning():
            c["warnings"].append(scene.warning().replace("Warning: ", ""))
    else:
        bad = int((mesh.metric(scene.metrics[0]) <= 0).sum())
        if bad:
            c["warnings"].append(f"{bad:,} elements have zero or negative volume")
    return c


def build_config(arg: str, only: str | None = None) -> dict:
    """Read a mesh file, or every mesh of a .wbpj or folder. ``only`` keeps the meshes with this text in their name or path."""
    root, found, notes = find_meshes(arg)
    if only:
        text = only.lower()
        found = [(n, i) for n, i in found if text in n.lower() or text in str(i.path.relative_to(i.path.anchor)).lower()]
        if not found:
            sys.exit(f"No mesh matches {only!r} in {root}")
    meshes = []
    for name, item in found:
        st = item.path.stat()
        c = {"name": name, "path": str(item.path), "size_kb": round(st.st_size / 1024, 1),
             "modified": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M"),
             "older_saves": [str(k.path) for k in item.children]}
        try:
            mesh = read_mesh(item.path)
        except UNREADABLE as e:
            if len(found) == 1:
                sys.exit(f"{item.path} could not be read: {e}")
            meshes.append({**c, "error": str(e), "warnings": [f"could not be read: {e}"]})
            continue
        c.update(describe_mesh(mesh))
        if len(found) == 1:
            c["_mesh"] = mesh           # for the pictures; with several, they are read again to save memory
        meshes.append(c)
    return {"root": str(root), "name": root.name if root.is_dir() else root.stem, "meshes": meshes, "notes": notes}


# --------------------------------------------------------------------------- #
# Terminal
# --------------------------------------------------------------------------- #
def _size(c):
    return (" x ".join(g(v) for v in c["size"]) + f" {c['unit']}").strip()


def _shapes(c):
    return ", ".join(f"{v:,} {k}" for k, v in c["shapes"].items())


def _tables(c):
    """(title, headers, rows) of the parts of one mesh."""
    if "cell_zones" in c:
        for title, key, unit in (("Cell zones", "cell_zones", "cells"), ("Face zones", "face_zones", "faces")):
            yield title, ["Zone", "Name", "Type", unit.capitalize()], [[z["zone"], z["name"], z["type"], z[unit]] for z in c[key]]
        return
    yield "Bodies", ["Name", "Element type", "Material", "Elements"], [[b["name"], b["type"], b["material"], b["elements"]]
                                                                      for b in c["bodies"]]
    for title in ("Supports and loads", "Contacts", "Named selections"):
        yield title, ["Name", "Type", "Faces", "Nodes"], [[r["name"], r["type"], r["faces"], r["nodes"]]
                                                          for r in c["regions"] if r["group"] == title]


def show_mesh(c, full=False):
    h1(f"ANSYS MESH: {c['name']}")
    row("File", c["path"])
    row("Saved", f"{c['modified']}, {c['size_kb']:,} kB")
    if c["older_saves"]:
        row("Older saves", len(c["older_saves"]))
    if "error" in c:
        print(f"  ! could not be read: {c['error']}")
        return
    row("Program", f"{c['program']}, {c['dimension']}D")
    row("Title", c["title"] if c["title"] != Path(c["path"]).name else None)
    row("Nodes", f"{c['nodes']:,}")
    row("Elements", f"{c['elements']:,}  ({_shapes(c)})")
    row("Faces", f"{c['faces']:,}" if c["faces"] else None)
    row("Size", _size(c))
    for k, ax in enumerate("xyz"[:c["dimension"]]):
        row(ax, f"{g(c['bounds']['min'][k], 6)} .. {g(c['bounds']['max'][k], 6)}")
    for title, heads, rows in _tables(c):
        if rows:
            h2(title)
            text_table(heads, rows, maxw=40, limit=None if full else 25)
    if c["quality"]:
        h2("Quality")
        text_table(["Metric", "Min", "Mean", "Max", "Best"], [[q["name"], g(q["min"]), g(q["mean"]), g(q["max"]),
                                                              {"high": "1", "low": "0"}.get(q["best"], "")] for q in c["quality"]], maxw=26)
    if full:
        for q in c["quality"]:
            if "histogram" in q:
                h2(f"{q['name']} (elements per range)")
                text_table(["Range", "Elements", "%"], [[lab, n, g(100 * n / sum(q["histogram"]))] for lab, n in _bins(q)])
    for w in c["warnings"]:
        print(f"  ! {w}")


def _bins(q):
    return [(f"{k / BINS:.1f} - {(k + 1) / BINS:.1f}", n) for k, n in enumerate(q["histogram"])]


def show(cfg, full=False):
    for c in cfg["meshes"]:
        show_mesh(c, full)
    if cfg["notes"]:
        h2("Without a mesh")
        for n in cfg["notes"]:
            print(f"  {n}")
    print()


# --------------------------------------------------------------------------- #
# HTML
# --------------------------------------------------------------------------- #
EXTRA_CSS = """
figure.mesh{margin:8px 0 18px} figure.mesh img{max-width:100%;height:auto;display:block;background:#fff;border:1px solid var(--line);border-radius:6px}
figure.mesh figcaption{color:var(--muted);font-size:12px;margin-bottom:4px}
"""


def _figure(scene, caption):
    from .picture import draw
    raw, w, h, keys = draw(scene)
    seen = [scene.parts[k] for k in keys]
    leg = legend([(f"background:{p.color}", p.name, "bx") for p in seen[:24]]
                 + ([("", f"and {len(seen) - 24} more", "bx")] if len(seen) > 24 else []))
    return (f'<figure class="mesh"><figcaption>{_e(caption)}</figcaption>'
            f'<img width="{w}" height="{h}" alt="{_e(caption)}" src="data:image/png;base64,{png_base64(w, h, raw)}"></figure>{leg}')


def _pictures(c):
    try:
        scene = scene_of(c["_mesh"] if "_mesh" in c else read_mesh(c["path"]))
    except UNREADABLE as e:                     # moved or changed since the configuration was built
        return f'<p class="warn">No picture: {_e(e)}</p>'
    if scene.flat:
        return _figure(scene, "The mesh in the XY plane")
    out = _figure(scene, "Isometric view, Z up")
    lo, hi = scene.bounds
    axis = int(np.argmin(hi - lo))              # the plane with the largest section
    scene.cut = (axis, float((lo + hi)[axis] / 2 + 1e-6 * scene.size), False)   # cells centred on the plane are all kept
    if scene.kept().any():
        out += _figure(scene, f"Cut at {'XYZ'[axis]} = {g(scene.cut[1])} {scene.unit}, whole {scene.word}s kept")
    return out


def _mesh_html(c, si):
    present, out = [], []

    def add(bid, title, body, note="", open_=True):
        if body:
            present.append((f"m{si}-{bid}", title))
            out.append(_blk(title, body, note, open_=open_, bid=f"m{si}-{bid}"))

    word = "cells" if c["program"] == "Fluent" else "elements"
    tiles = [(f"{c['elements']:,}", word), (f"{c['nodes']:,}", "nodes"), (f"{c['dimension']}D", "mesh")]
    tiles += [(g(q["min"] if q["best"] == "high" else q["max"], 3), f"{'lowest' if q['best'] == 'high' else 'highest'} {q['name'].lower()}")
              for q in c["quality"] if q["best"]]
    add("sum", "Summary", '<div class="stats">' + "".join(f'<div class="stat"><b>{_e(v)}</b><span>{_e(k)}</span></div>' for v, k in tiles)
        + "</div>" + _two([("Program", c["program"]), ("Title", c["title"]), ("Shapes", _shapes(c)),
                           ("Faces", f"{c['faces']:,}" if c["faces"] else None), ("Midside nodes", "yes" if c["midside_nodes"] else None),
                           ("Size", _size(c))]
                          + [(ax, f"{g(c['bounds']['min'][k], 6)} .. {g(c['bounds']['max'][k], 6)}") for k, ax in enumerate("xyz"[:c["dimension"]])]
                          + [("Saved", c["modified"]), ("File size", f"{c['size_kb']:,} kB")]))
    add("pic", "Pictures", _pictures(c))
    for title, heads, rows in _tables(c):
        add(title.split()[0].lower() + title.split()[-1].lower(), title, _table(heads, [[_e(v) for v in r] for r in rows]), str(len(rows)))
    if c["quality"]:
        body = _table(["Metric", "Min", "Mean", "Max", "Best value"],
                      [[_e(q["name"]), g(q["min"]), g(q["mean"]), g(q["max"]), {"high": "1", "low": "0"}.get(q["best"], "")]
                       for q in c["quality"]], sortable=False)
        for q in c["quality"]:
            if "histogram" in q:
                body += f"<h4>{_e(q['name'])}, {word} per range</h4>" + svg_bars(*zip(*_bins(q)))
        if c["program"] == "Mechanical":
            body += ('<p class="muted">Skewness is taken from the face angles. Mechanical uses a volume-based skewness for '
                     'tetrahedra, so its numbers differ.</p>')
        add("quality", "Quality", body)
    if c["older_saves"]:
        add("old", "Older saves of this run", _kv([(k + 1, p) for k, p in enumerate(c["older_saves"])]), str(len(c["older_saves"])), open_=False)
    return "".join(out), present


def render_html(cfg) -> str:
    nav, body = [], []
    for i, c in enumerate(cfg["meshes"]):
        badge = f'<span class="badge">{_e(c["program"])}</span>' if "program" in c else '<span class="badge w">not read</span>'
        sec = [f'<section id="m{i}"><h2>{_e(c["name"])} {badge}</h2><p class="muted"><code>{_e(c["path"])}</code></p>']
        if c["warnings"]:
            sec.append('<ul class="warns">' + "".join(f"<li>{_e(w)}</li>" for w in c["warnings"]) + "</ul>")
        h, present = _mesh_html(c, i) if "error" not in c else ("", [])
        body.append("".join(sec) + h + "</section>")
        nav.append(f'<a href="#m{i}"><b>{_e(c["name"])}</b></a>')
        nav += [f'<a class="sub" href="#{b}">{_e(t)}</a>' for b, t in present]
    if cfg["notes"]:
        body.append('<section id="notes"><h2>Without a mesh</h2><ul>' + "".join(f"<li>{_e(n)}</li>" for n in cfg["notes"]) + "</ul></section>")
        nav.append('<a href="#notes"><b>Without a mesh</b></a>')
    one = cfg["meshes"][0] if len(cfg["meshes"]) == 1 else None
    sub = f"{one['elements']:,} elements, {one['nodes']:,} nodes" if one else f"{len(cfg['meshes'])} meshes"
    return page("ANSYS mesh", "ansmsh", one["name"] if one else cfg["name"], sub, nav, body, cfg["root"], EXTRA_CSS)


def write_html(cfg, out: Path, open_browser=True):
    return write_page(render_html(cfg), out, open_browser)


def default_html(root) -> Path:
    """<name>_config.html beside the mesh or project; never inside the _files folder of a project."""
    root = Path(root)
    if root.is_dir():
        return root / f"{root.name}_config.html"
    for d in root.parents:
        if d.name.endswith("_files") and d.with_name(d.name[:-6] + ".wbpj").is_file():
            return d.with_name(d.name[:-6] + "_config.html")
    return root.with_name((root.stem if root.suffix.lower() == ".wbpj" else root.name) + "_config.html")


# --------------------------------------------------------------------------- #
def view(path="."):
    """Open the interactive window; returns when it is closed."""
    try:
        from .window import run
        return run(path)
    except ImportError as e:                    # also qtpy's "no Qt bindings could be found"
        sys.exit(f'The mesh window could not start: {e}\n'
                 'It needs pyvista, pyvistaqt, qtpy and PySide6:  pip install "modelvue[ansmsh]"\n'
                 'If they are installed, see whether Qt itself loads:  python -c "import PySide6.QtCore"')


def main(argv=None, prog=None):
    ap = argparse.ArgumentParser(prog=prog, description="Show the meshes of ANSYS Fluent and Workbench (Mechanical) projects.")
    ap.add_argument("path", nargs="?", default=".",
                    help="mesh file (.msh .cas, also .gz .h5; ds.dat .cdb .inp), Workbench project (.wbpj), "
                         "or a folder holding several (default: the current folder)")
    ap.add_argument("--info", action="store_true", help="print the mesh details instead of opening the window")
    ap.add_argument("--mesh", dest="only", metavar="NAME", help="without the window: keep those with this text in their name or path")
    ap.add_argument("--all", action="store_true", help="print every zone and the quality distribution (implies --info)")
    ap.add_argument("--json", metavar="FILE", help="write the configuration to a JSON file (implies --info)")
    ap.add_argument("--html", nargs="?", const="", metavar="FILE",
                    help="write a webpage with pictures and open it in the browser, instead of the window "
                         "(default file: <name>_config.html beside the mesh or project)")
    ap.add_argument("--no-browser", action="store_true", help="with --html, write the page but don't open it")
    a = ap.parse_args(argv)
    if not (a.info or a.all or a.only or a.json or a.html is not None):
        if not Path(a.path).exists():
            ap.error(f"{a.path} does not exist")
        return view(a.path)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")        # zone names and units on a non-Unicode console

    cfg = build_config(a.path, a.only)
    if a.html is None:
        show(cfg, a.all)
    else:
        write_html(cfg, Path(a.html) if a.html else default_html(cfg["root"]), open_browser=not a.no_browser)
    if a.json:
        Path(a.json).write_text(json.dumps(strip_private(cfg), indent=2, default=str), encoding="utf-8")
        print(f"Configuration written to {a.json}")


if __name__ == "__main__":
    main()
