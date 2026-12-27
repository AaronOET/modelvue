"""Finds Workbench projects and mesh files, and arranges them as a tree of Items."""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path

FLUENT = re.compile(r"\.(msh|cas)(\.gz|\.h5)?$", re.I)
MECHANICAL = re.compile(r"\.(cdb|inp|dat)$", re.I)
SAVE = re.compile(r"^(.*)-(\d{4,})(\.(?:msh|cas)(?:\.gz|\.h5)?)$", re.I)     # FFF-3-00045.cas.gz


@dataclass
class Item:
    name: str
    path: Path | None = None        # the file to open; None for folders and projects
    tip: str = ""
    children: list = field(default_factory=list)
    kind: str = "folder"            # folder, project, mesh or note (greyed out)

    def meshes(self):
        """Every mesh below this item (for a group of saves, only the latest)."""
        if self.kind == "mesh":
            yield self
        else:
            for c in self.children:
                yield from c.meshes()


def scan(root) -> Item:
    """All projects and loose mesh files below a folder."""
    return _folder(Path(root)) or Item(Path(root).name, tip=str(root))


def _natural(name):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)]


def _folder(path):
    try:
        entries = sorted(os.scandir(path), key=lambda e: _natural(e.name))
    except OSError:
        return None
    item = Item(path.name or str(path), tip=str(path))
    files = [e.name for e in entries if e.is_file()]
    item.children += [project(path / f) for f in files if f.lower().endswith(".wbpj")]
    item.children += _group([path / f for f in files
                             if (FLUENT.search(f) and looks_fluent(path / f)) or f.lower().endswith(".cdb")])
    for e in entries:
        # project folders are read through their .wbpj; the others are backups and scratch
        if e.is_dir() and not e.name.lower().endswith("_files") and e.name[0] not in "._~$":
            sub = _folder(Path(e.path))
            if sub and sub.children:
                item.children.append(sub)
    if len(item.children) == 1 and item.children[0].kind != "mesh":     # skip needless levels
        only = item.children[0]
        if only.name.lower() != item.name.lower():
            only.name = f"{item.name} / {only.name}"
        return only
    return item


def project(path) -> Item:
    """One .wbpj with the meshes of its Mechanical and Fluent systems."""
    path = Path(path)
    item = Item(path.stem, tip=str(path), kind="project")
    base = path.with_name(path.stem + "_files")
    for system in sorted(base.glob("dp*/*"), key=lambda p: _natural(str(p))):
        if not system.is_dir() or system.name == "global":
            continue
        design = system.parent.name
        found = []
        mech = system / "MECH"
        if (mech / "ds.dat").is_file():
            found.append(_mechanical(mech))
        fluent = [Path(d, f) for d, _, files in os.walk(system)
                  for f in sorted(files, key=_natural) if FLUENT.search(f) and looks_fluent(Path(d, f))]
        found += _group(fluent, prefix=True)
        for f in found:
            if design != "dp0":
                f.name += f"  [{design}]"
        item.children += found
    if not item.children:
        item.children.append(Item("no mesh saved in this project", kind="note", tip=(
            "Mechanical writes its mesh when it solves; Fluent when the mesh is exported.")))
    return item


def _mechanical(mech):
    main = mech / "ds.dat"
    name = _title(main) or mech.parent.name
    # after a restart ds.dat has no mesh, but the first input file does
    for dat in [main, *sorted(mech.glob("ds_*.dat"))]:
        if _has_mesh(dat):
            return Item(name, dat, str(dat), kind="mesh")
    return Item(f"{name}: no mesh of its own", kind="note",
                tip="This analysis continues from another system; open that one to see the mesh.")


def _read_start(path, size):
    try:
        with open(path, "rb") as f:
            return f.read(size)
    except OSError:
        return b""


def _has_mesh(path):
    return re.search(rb"^\s*nblock", _read_start(path, 400_000), re.I | re.M) is not None


def _title(path):
    m = re.search(rb"^/title,(.*?)\r?$", _read_start(path, 20_000), re.M | re.I)
    return m.group(1).decode("utf-8", "replace").split("--")[-1].strip() if m else ""


def _group(paths, prefix=False):
    """Items for mesh files; numbered saves of one run (FFF-1-00010 ...) become one item."""
    out, runs = [], {}
    for p in paths:
        label = p.name
        if prefix:
            label = f"Fluent {'case' if '.cas' in p.name.lower() else 'mesh'}: {p.name}"
        one = Item(label, p, str(p), kind="mesh")
        m = SAVE.match(p.name)
        if m:
            key = (p.parent, m[1], m[3].lower())
            if key not in runs:
                runs[key] = []
                out.append(runs[key])
            runs[key].append((int(m[2]), one))
        else:
            out.append(one)
    for k, saves in enumerate(out):
        if isinstance(saves, list):
            saves = [i for _, i in sorted(saves, key=lambda s: -s[0])]
            last = saves[0]
            if len(saves) > 1:
                last = Item(f"{last.name}  (latest of {len(saves)})", last.path, last.tip,
                            saves[1:], "mesh")
            out[k] = last
    return out


def looks_fluent(path):
    """False for the .msh and .cas files of other programs (Gmsh, SOBEK ...).  Fluent text and
    binary files start with a parenthesis; .gz and .h5 files are taken at their name."""
    if Path(path).suffix.lower() in (".gz", ".h5"):
        return True
    start = _read_start(path, 4096)
    return start.lstrip()[:1] == b"(" or start[:4] == b"\x89HDF" or start[:2] == b"\x1f\x8b"


def is_fluent(path):
    """True for a Fluent mesh, False for an ANSYS (Mechanical) input file."""
    path = Path(path)
    if FLUENT.search(path.name):
        return True
    if MECHANICAL.search(path.name):
        return False
    start = _read_start(path, 400_000)
    if start[:4] == b"\x89HDF" or start[:2] == b"\x1f\x8b":
        return True
    return re.search(rb"^\s*nblock", start, re.I | re.M) is None
