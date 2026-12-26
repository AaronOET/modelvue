"""
modelvue.sfvue - Read a SFINCS model and show its configuration.

Reads sfincs.inp (grid, times, physics, numerics, output settings and the input files it
names) and the input files themselves: the active-cell index and mask (sfincs.ind /
sfincs.msk, binary or ASCII), bed level and other per-cell grids (depfile, manningfile,
qinffile, scs / Green-Ampt / Horton infiltration files), water level boundary points and
time series (bndfile / bzsfile / bzifile), point discharges (srcfile / disfile),
observation points (obsfile), cross-sections (crsfile), thin dams (thdfile), weirs
(weirfile), drainage structures (drnfile), spatially uniform meteo (prcfile, wndfile),
gridded meteo (amu / amv / amp / ampr / spiderweb ASCII files) and the NetCDF inputs
(subgrid tables, netamprfile, netamuamvfile, netbndbzsbzifile, netsrcdisfile, ...).

Results are read from sfincs_map.nc (bed level, maximum water level / depth, cumulative
rainfall and infiltration, run time and status) and sfincs_his.nc (water levels at the
observation points, discharge through the cross-sections); the run log (sfincs_log.txt /
sfincs.log) gives the SFINCS version, active cells, processes, progress and timing.

NetCDF-3 files are read with the standard library; NetCDF-4 (SFINCS's default output)
needs the netCDF4 package - without it those files are listed but not read.

Usage
-----
    sfvue  path/to/model                       # a folder with sfincs.inp
    sfvue  path/to/model/sfincs.inp
    sfvue  runs --sim event01                  # one model of many below a folder
    sfvue  model --all                         # terminal: every sfincs.inp key
    sfvue  model --json config.json
    sfvue  model --html                        # webpage only, opens in the browser
    sfvue  model --html report.html --no-browser
"""
from __future__ import annotations

import argparse
import base64
import datetime as dt
import hashlib
import json
import math
import re
import struct
import sys
import zlib
from pathlib import Path

from ._common import _blk, _e, _kv, _table, _two, h1, h2, row, strip_private
from ._report import MapFrame, g, page, read_text, svg_bars, svg_lines, text_table, write_page

# dataviz reference palette: categorical slots (fixed order) and sequential ramps
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SEQ = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd",
       "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
SEQ_LAND = ["#f7f1e3", "#eadfc4", "#dccaa2", "#cdb483", "#bd9d66", "#a9864e", "#90703f", "#755a33", "#5a4527"]
SEQ_RAIN = ["#e3f6ee", "#bfe9d6", "#94dbbb", "#66cb9e", "#3ab884", "#1ea06d", "#16865b", "#106b49", "#0b5138"]
DRY = (228, 231, 236)
ACTIVE = (208, 213, 221)

MAX_PX = 1000          # rasters are drawn at most this many pixels wide / high (cells are skipped beyond)
WET = 0.05             # cells with a maximum depth below this (m) are drawn as dry
MAX_NC_SERIES = 6_000_000  # read gridded NetCDF forcing for statistics up to this many values

#: role of each sfincs.inp file key
FILE_KEYS = {
    "depfile": "bed level per cell", "mskfile": "active-cell mask", "indexfile": "active-cell index",
    "sbgfile": "subgrid tables", "qtrfile": "quadtree mesh", "manningfile": "Manning roughness per cell",
    "bndfile": "water level boundary points", "bzsfile": "water level boundary time series",
    "bzifile": "incoming wave (IG) boundary time series", "bwvfile": "wave boundary points",
    "bhsfile": "wave height boundary", "btpfile": "wave period boundary", "bwdfile": "wave direction boundary",
    "srcfile": "point discharge locations", "disfile": "point discharge time series",
    "obsfile": "observation points", "crsfile": "cross-sections (discharge output)", "thdfile": "thin dams",
    "weirfile": "weirs / levees", "drnfile": "drainage structures (pumps, culverts)",
    "wndfile": "uniform wind time series", "prcfile": "uniform precipitation time series",
    "precipfile": "uniform precipitation time series", "spwfile": "spiderweb (cyclone) wind field",
    "amufile": "gridded wind u (Delft3D meteo)", "amvfile": "gridded wind v (Delft3D meteo)",
    "ampfile": "gridded air pressure (Delft3D meteo)", "amprfile": "gridded precipitation (Delft3D meteo)",
    "netamuamvfile": "gridded wind (NetCDF)", "netampfile": "gridded air pressure (NetCDF)",
    "netamprfile": "gridded precipitation (NetCDF)", "netspwfile": "spiderweb wind field (NetCDF)",
    "netbndbzsbzifile": "water level boundary (NetCDF)", "netsrcdisfile": "point discharges (NetCDF)",
    "qinffile": "constant infiltration rate per cell", "scsfile": "SCS curve number: max. retention S",
    "smaxfile": "SCS (recovery): max. soil moisture storage", "sefffile": "SCS (recovery): initial storage",
    "ksfile": "Green-Ampt / recovery: saturated conductivity", "psifile": "Green-Ampt: suction head",
    "sigmafile": "Green-Ampt: soil moisture deficit", "f0file": "Horton: max. infiltration rate",
    "fcfile": "Horton: min. infiltration rate", "kdfile": "Horton: recovery constant",
    "inifile": "initial water levels (ASCII)", "ncinifile": "initial conditions (NetCDF)",
    "rstfile": "restart file", "wvmfile": "wave maker (paddle) points", "snapwave_bndfile": "SnapWave boundary points",
    "snapwave_bhsfile": "SnapWave wave height", "snapwave_btpfile": "SnapWave wave period",
    "snapwave_bwdfile": "SnapWave wave direction", "snapwave_bdsfile": "SnapWave directional spreading",
    "z0lfile": "roughness length (wind) per cell", "volfile": "storage volume per cell", "structurefile": "structures",
}
#: per-cell grid files: key -> (label, unit)
CELL_FILES = {
    "depfile": ("Bed level", "m"), "manningfile": ("Manning n", "s/m^(1/3)"), "qinffile": ("Infiltration rate", "mm/h"),
    "scsfile": ("SCS max. retention S", "inch"), "smaxfile": ("Max. soil moisture storage", "m"),
    "sefffile": ("Initial soil moisture storage", "m"), "ksfile": ("Saturated conductivity", "mm/h"),
    "psifile": ("Suction head", ""), "sigmafile": ("Soil moisture deficit", ""), "f0file": ("Horton max. rate", "mm/h"),
    "fcfile": ("Horton min. rate", "mm/h"), "kdfile": ("Horton recovery constant", ""), "volfile": ("Storage volume", "m3"),
    "z0lfile": ("Roughness length", "m"),
}
#: short description of the common sfincs.inp keys
PARAM_DOC = {
    "mmax": "cells in m (x) direction", "nmax": "cells in n (y) direction", "dx": "cell size in m direction",
    "dy": "cell size in n direction", "x0": "x of the grid origin", "y0": "y of the grid origin",
    "rotation": "grid rotation (degrees, anti-clockwise)", "epsg": "EPSG code of the coordinate system",
    "crsgeo": "geographic (spherical) coordinates", "latitude": "latitude for Coriolis", "tref": "reference time",
    "tstart": "start time", "tstop": "stop time", "tspinup": "spin-up of the boundary forcing (s)",
    "dtout": "map output interval (s)", "dtmapout": "map output interval (s)", "dthisout": "his (point) output interval (s)",
    "dtmaxout": "interval of maximum maps (s)", "dtrstout": "restart output interval (s)", "trstout": "restart output time (s)",
    "dtwnd": "wind / meteo update interval (s)", "alpha": "time step (CFL) factor", "theta": "smoothing factor (momentum)",
    "huthresh": "flow depth threshold (m)", "dtmax": "maximum time step (s)", "dtmin": "minimum time step (s)",
    "manning": "uniform Manning n", "manning_land": "Manning n above rgh_lev_land", "manning_sea": "Manning n below rgh_lev_land",
    "rgh_lev_land": "level separating land / sea roughness (m)", "zsini": "initial water level (m)", "qinf": "uniform infiltration (mm/h)",
    "advection": "advection term", "viscosity": "viscosity term", "nuvisc": "viscosity coefficient", "coriolis": "Coriolis",
    "baro": "barometric (inverse barometer) correction at boundaries", "pavbnd": "atmospheric pressure at the boundary (Pa)",
    "gapres": "background atmospheric pressure (Pa)", "rhoa": "air density (kg/m3)", "rhow": "water density (kg/m3)",
    "stopdepth": "stop when the depth exceeds this (m, instability check)", "btfilter": "boundary time filter (s)",
    "cdnrb": "number of wind drag breakpoints", "cdwnd": "wind speeds of the drag breakpoints (m/s)", "cdval": "drag coefficients",
    "inputformat": "input file format (bin / asc)", "outputformat": "output format (net / bin / asc)",
    "storecumprcp": "store cumulative precipitation", "storetzsmax": "store time of maximum water level",
    "storevelmax": "store maximum velocity", "storevel": "store velocities", "storeqdrain": "store drainage discharges",
    "storezvolume": "store subgrid volumes", "storemaxwind": "store maximum wind", "storehmean": "store mean depth",
    "storefw": "store wave forces", "storewavdir": "store wave direction", "percentage_done": "progress printing interval (%)",
    "spinup_meteo": "apply the spin-up to the meteo forcing", "sfacinf": "infiltration factor", "global": "global (spherical) model",
    "nc_deflate_level": "NetCDF compression level", "bndtype": "boundary type", "advlim": "advection limiter",
    "slopelim": "slope limiter", "wiggle_suppression": "wiggle suppression", "uvlim": "velocity limiter (m/s)",
    "uvmax": "velocity cap (m/s)", "freesurfacebnd": "free-surface boundary", "dtrstout_start": "first restart output (s)",
    "wmtfilter": "wave maker filter", "snapwave": "SnapWave wave solver", "wavemaker": "wave paddles", "zsmin": "minimum water level",
}
PROC_KEYS = [("Subgrid topography", "sbgfile"), ("Quadtree refinement", "qtrfile"), ("Advection", "advection"),
             ("Viscosity", "viscosity"), ("Coriolis", "coriolis")]


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #
def _conv(v: str):
    parts = v.split()
    vals = []
    for p in parts:
        try:
            vals.append(int(p))
        except ValueError:
            try:
                vals.append(float(p))
            except ValueError:
                return v
    if not vals:
        return v
    return vals[0] if len(vals) == 1 else vals


def parse_inp(text: str) -> dict:
    """sfincs.inp: one 'key = value' per line (keys lower-cased; values as text)."""
    out = {}
    for line in text.splitlines():
        if "=" not in line or line.lstrip().startswith(("#", "!", "%")):
            continue
        k, v = line.split("=", 1)
        k = k.strip().lower()
        if k:
            out[k] = v.strip()
    return out


def _f(params, key, default=None):
    v = _conv(params.get(key, "")) if key in params else None
    if isinstance(v, (int, float)):
        return v
    if isinstance(v, list) and v:
        return v[0]
    return default


def parse_time(s) -> dt.datetime | None:
    if not s:
        return None
    t = re.sub(r"[^0-9]", "", str(s))
    for fmt, n in (("%Y%m%d%H%M%S", 14), ("%Y%m%d%H%M", 12), ("%Y%m%d", 8)):
        if len(t) >= n:
            try:
                return dt.datetime.strptime(t[:n], fmt)
            except ValueError:
                pass
    return None


def _tstr(t: dt.datetime | None) -> str:
    return t.strftime("%Y-%m-%d %H:%M:%S").replace(" 00:00:00", " 00:00") if t else ""


def _dur(sec) -> str:
    if sec is None:
        return ""
    h = sec / 3600
    return f"{g(h, 5)} h" + (f" ({g(h / 24, 4)} days)" if h >= 48 else "")


def _stats(vals) -> dict | None:
    fin = [v for v in vals if v is not None]
    if not fin:
        return None
    return {"min": min(fin), "max": max(fin), "mean": sum(fin) / len(fin), "count": len(fin)}


def _pct(vals, lo=0.01, hi=0.99):
    fin = [v for v in vals if v is not None]
    if not fin:
        return None, None
    step = max(1, len(fin) // 200_000)
    s = sorted(fin[::step])
    return s[int(lo * (len(s) - 1))], s[int(hi * (len(s) - 1))]


def _clean(v, fill=None):
    if v is None or not isinstance(v, (int, float)) or not math.isfinite(v) or v <= -9999 or (fill is not None and v == fill):
        return None
    return float(v)


def _size_kb(p: Path):
    try:
        return round(p.stat().st_size / 1024, 1)
    except OSError:
        return None


# --------------------------------------------------------------------------- #
# Input files
# --------------------------------------------------------------------------- #
def read_xy(path: Path) -> list[dict]:
    """Point files (bnd, obs, src): 'x y [name]' per line, the name optionally quoted."""
    out = []
    for line in read_text(path).splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "!", "*")):
            continue
        m = re.match(r"\s*([-+0-9.eE]+)[\s,]+([-+0-9.eE]+)\s*(.*)$", line)
        if not m:
            continue
        try:
            x, y = float(m.group(1)), float(m.group(2))
        except ValueError:
            continue
        name = m.group(3).strip().strip("'\"").strip()
        out.append({"x": x, "y": y, "name": name or f"{len(out) + 1}"})
    return out


def read_series(path: Path) -> list[list[float]]:
    """Time series files (bzs, bzi, dis, prc, wnd): 'time v1 v2 ...' rows, time in s after tref."""
    rows = []
    for line in read_text(path).splitlines():
        p = line.split()
        if not p or p[0].startswith(("#", "!", "*")):
            continue
        try:
            rows.append([float(x) for x in p])
        except ValueError:
            continue
    return rows


def read_polylines(path: Path) -> list[dict]:
    """Tekal blocks (crs, thd, weir): a name, 'nrows ncols', then nrows rows of x y [z Cd ...]."""
    lines = [ln.strip() for ln in read_text(path).splitlines()]
    out, i = [], 0
    while i < len(lines):
        ln = lines[i]
        if not ln or ln.startswith(("*", "#", "!")):
            i += 1
            continue
        name = ln
        head = lines[i + 1].split() if i + 1 < len(lines) else []
        try:
            nr = int(float(head[0]))
        except (ValueError, IndexError):
            i += 1
            continue
        pts = []
        for r in lines[i + 2:i + 2 + nr]:
            try:
                pts.append([float(x) for x in r.split()])
            except ValueError:
                pass
        out.append({"name": name, "points": pts})
        i += 2 + nr
    return out


def read_drn(path: Path) -> list[dict]:
    """Drainage structures: 'xsnk ysnk xsrc ysrc type par1 [par2 ...]' per line."""
    out = []
    for line in read_text(path).splitlines():
        p = line.split()
        if len(p) < 5 or p[0].startswith(("#", "!", "*")):
            continue
        try:
            v = [float(x) for x in p]
        except ValueError:
            continue
        out.append({"sink": (v[0], v[1]), "source": (v[2], v[3]), "type": int(v[4]), "params": v[5:]})
    return out


def read_delft3d_meteo(path: Path) -> dict:
    """Header and number of time frames of a Delft3D equidistant / spiderweb meteo file."""
    info, frames = {}, 0
    try:
        with open(path, "rb") as f:
            data = f.read(200 * 2 ** 20)
    except OSError:
        return {}
    text = data.decode("latin-1", "replace")
    for line in text.splitlines()[:60]:
        if "=" in line and not line.strip().upper().startswith("TIME"):
            k, v = line.split("=", 1)
            info[k.strip()] = v.split("#")[0].strip()
    times = re.findall(r"(?im)^\s*TIME\s*=\s*(.+)$", text)
    frames = len(times)
    out = {"header": {k: info[k] for k in list(info)[:20]}, "frames": frames}
    if times:
        out["first_time"], out["last_time"] = times[0].strip(), times[-1].strip()
    return out


def _read_cells_bin(path: Path, n: int, kind="f"):
    data = path.read_bytes()
    size = {"f": 4, "i": 4, "b": 1}[kind]
    if len(data) < n * size:
        raise ValueError(f"{path.name}: {len(data)} bytes, expected {n * size} for {n} active cells")
    if kind == "b":
        return list(data[:n])
    return list(struct.unpack(f"<{n}{kind}", data[:n * size]))


def _read_asc_grid(path: Path, mmax: int, nmax: int) -> list[float]:
    vals = []
    for x in read_text(path).split():
        try:
            vals.append(float(x))
        except ValueError:
            pass
    if len(vals) < mmax * nmax:
        raise ValueError(f"{path.name}: {len(vals)} values, expected {mmax} x {nmax}")
    return vals[:mmax * nmax]


def read_cells(folder: Path, params: dict, grid: dict, warnings: list) -> dict:
    """Mask and per-cell inputs on the regular grid. Values are kept as grid lists (index n * mmax + m)."""
    out = {"format": params.get("inputformat", "bin").lower(), "active": None, "grids": {}, "stats": {}}
    mmax, nmax = grid.get("mmax"), grid.get("nmax")
    if grid.get("type") != "regular" or not mmax or not nmax:
        return out
    size = mmax * nmax
    fmt = out["format"]
    index = None
    mask = None
    try:
        if fmt == "asc":
            mp = folder / params["mskfile"] if params.get("mskfile") else None
            if mp and mp.is_file():
                mask = bytearray(int(v) & 0xFF for v in _read_asc_grid(mp, mmax, nmax))
        else:
            ip = folder / params["indexfile"] if params.get("indexfile") else None
            if ip and ip.is_file():
                raw = ip.read_bytes()
                n = struct.unpack("<i", raw[:4])[0]
                idx = struct.unpack(f"<{n}i", raw[4:4 + 4 * n])
                index = [(k - 1) % nmax * mmax + (k - 1) // nmax for k in idx if 0 < k <= size]
                mask = bytearray(size)
                mp = folder / params["mskfile"] if params.get("mskfile") else None
                if mp and mp.is_file():
                    msz = mp.stat().st_size
                    mv = _read_cells_bin(mp, n, "i" if msz >= 4 * n and msz != n else "b")
                else:
                    mv = [1] * n
                for c, v in zip(index, mv):
                    mask[c] = v & 0xFF
    except (OSError, ValueError, struct.error) as e:
        warnings.append(f"cannot read the mask / index: {e}")
    if mask is not None:
        counts = {k: mask.count(k) for k in (1, 2, 3)}
        out["active"] = sum(counts.values())
        out["mask"] = {"active": counts[1], "water level boundary": counts[2], "outflow boundary": counts[3],
                       "inactive": size - out["active"]}
        out["area_km2"] = out["active"] * grid["dx"] * grid["dy"] / 1e6
        out["_mask"] = mask
        out["_index"] = index
    for key, (label, unit) in CELL_FILES.items():
        fn = params.get(key)
        if not fn or not (folder / fn).is_file():
            continue
        try:
            if fmt == "asc" or index is None:
                vals = [_clean(v) for v in _read_asc_grid(folder / fn, mmax, nmax)]
                if mask is not None:
                    vals = [v if mask[i] else None for i, v in enumerate(vals)]
            else:
                cell = _read_cells_bin(folder / fn, len(index))
                vals = [None] * size
                for c, v in zip(index, cell):
                    vals[c] = _clean(v)
        except (OSError, ValueError, struct.error) as e:
            warnings.append(f"cannot read {key} {fn}: {e}")
            continue
        st = _stats(vals)
        if st:
            out["stats"][key] = {"label": label, "unit": unit, "file": fn, **st}
            out["grids"][key] = vals
    out["_grids"] = out.pop("grids")
    return out


# --------------------------------------------------------------------------- #
# NetCDF
# --------------------------------------------------------------------------- #
def _open_nc(path: Path, warnings: list):
    from ._netcdf import open_nc
    try:
        return open_nc(path)
    except Exception as e:  # noqa: BLE001 - any reader failure becomes a warning
        warnings.append(f"cannot read {path.name}: {e}")
        return None


def _nc_kind(path: Path) -> str:
    try:
        with open(path, "rb") as f:
            head = f.read(4)
    except OSError:
        return ""
    return "NetCDF-4 (HDF5)" if head == b"\x89HDF" else "NetCDF-3" if head[:3] == b"CDF" else "unknown"


def _nc_times(nc, var="time") -> list[dt.datetime] | None:
    if var not in nc.vars:
        return None
    units = str(nc.att(var, "units", "") or "")
    m = re.match(r"\s*(\w+)\s+since\s+(\d{4})-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{1,2})(?::(\d{1,2}(?:\.\d*)?))?)?", units)
    if not m:
        return None
    mult = {"seconds": 1, "second": 1, "s": 1, "minutes": 60, "minute": 60, "min": 60, "hours": 3600, "hour": 3600, "h": 3600,
            "days": 86400, "day": 86400, "d": 86400}.get(m.group(1).lower())
    if mult is None:
        return None
    base = dt.datetime(int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5) or 0), int(m.group(6) or 0),
                       int(float(m.group(7) or 0)))
    try:
        return [base + dt.timedelta(seconds=float(v) * mult) for v in nc.read(var)]
    except (OverflowError, ValueError):
        return None


def _nc_summary(nc) -> dict:
    vars_ = []
    for k, v in nc.vars.items():
        a = v.get("attrs", {})
        vars_.append({"name": k, "dims": " x ".join(f"{d} {n}" for d, n in zip(v["dims"], nc.shape(k))),
                      "units": str(a.get("units", "")), "long_name": str(a.get("long_name", a.get("standard_name", "")))})
    times = _nc_times(nc)
    out = {"dims": dict(nc.dims), "vars": vars_, "attrs": {k: str(v)[:200] for k, v in nc.attrs.items()}}
    if times:
        out["time_range"] = [_tstr(times[0]), _tstr(times[-1])]
        out["times"] = len(times)
        out["_times"] = times
    return out


def read_meteo_nc(path: Path, warnings: list) -> dict | None:
    """Gridded NetCDF forcing: summary plus the grid-mean / grid-max of each (time, y, x) variable."""
    nc = _open_nc(path, warnings)
    if nc is None:
        return None
    try:
        s = _nc_summary(nc)
        s["file"], s["format"] = path.name, _nc_kind(path)
        series = {}
        for k, v in nc.vars.items():
            shp = nc.shape(k)
            if len(shp) != 3 or not s.get("_times") or shp[0] != len(s["_times"]) or math.prod(shp) > MAX_NC_SERIES:
                continue
            fill = v["attrs"].get("_FillValue")
            fill = float(fill) if isinstance(fill, (int, float)) else None
            data = nc.read(k)
            per = shp[1] * shp[2]
            mean, mx, tot = [], [], [0.0] * per
            for t in range(shp[0]):
                fr = [_clean(x, fill) for x in data[t * per:(t + 1) * per]]
                fin = [x for x in fr if x is not None]
                mean.append(sum(fin) / len(fin) if fin else None)
                mx.append(max(fin) if fin else None)
                for j, x in enumerate(fr):
                    if x is not None:
                        tot[j] += x
            series[k] = {"units": str(v["attrs"].get("units", "")), "_mean": mean, "_max": mx, "_frame_sum": tot,
                         "max": max((x for x in mx if x is not None), default=None),
                         "peak_mean": max((x for x in mean if x is not None), default=None)}
        s["series"] = series
        # grid coordinates for a map of the forcing
        xs = next((n for n in ("x", "lon", "longitude") if n in nc.vars), None)
        ys = next((n for n in ("y", "lat", "latitude") if n in nc.vars), None)
        if xs and ys and len(nc.shape(xs)) == 1 and len(nc.shape(ys)) == 1:
            s["_x"], s["_y"] = nc.read(xs), nc.read(ys)
            s["grid"] = f"{len(s['_x'])} x {len(s['_y'])}"
            if len(s["_x"]) > 1:
                s["resolution"] = abs(s["_x"][1] - s["_x"][0])
        return s
    finally:
        nc.close()


def read_subgrid(path: Path, grid: dict, cells: dict, warnings: list) -> dict | None:
    info = {"file": path.name, "format": _nc_kind(path) if path.suffix.lower() == ".nc" else "binary (.sbg)"}
    if path.suffix.lower() != ".nc":
        return info
    nc = _open_nc(path, warnings)
    if nc is None:
        return info
    try:
        info["dims"] = dict(nc.dims)
        info["levels"] = nc.dim("levels")
        info["z points"] = nc.dim("np")
        info["uv points"] = nc.dim("npuv")
        for k in ("z_zmin", "z_zmax", "uv_zmin", "uv_zmax", "uv_navg", "uv_ffit"):
            if k in nc.vars and len(nc.shape(k)) == 1:
                vals = [_clean(v) for v in nc.read(k)]
                st = _stats(vals)
                if st:
                    info.setdefault("stats", {})[k] = st
                if k == "z_zmin" and cells.get("_index") and len(vals) == len(cells["_index"]):
                    gv = [None] * (grid["mmax"] * grid["nmax"])
                    for c, v in zip(cells["_index"], vals):
                        gv[c] = v
                    info["_zmin"] = gv
    except Exception as e:  # noqa: BLE001
        warnings.append(f"cannot read {path.name}: {e}")
    finally:
        nc.close()
    return info


MAP_VARS = ["zb", "zsmax", "hmax", "vmax", "cumprcp", "cuminf", "t_zsmax", "tmax", "qinf", "zvolmax", "windmax"]


def read_map(path: Path, grid: dict, warnings: list) -> dict | None:
    nc = _open_nc(path, warnings)
    if nc is None:
        return {"file": path.name, "format": _nc_kind(path), "read": False}
    try:
        s = _nc_summary(nc)
        s["file"], s["format"], s["read"] = path.name, _nc_kind(path), True
        for k in ("total_runtime", "average_dt", "status"):
            if k in nc.vars:
                v = nc.read(k)
                s[k] = _clean(v[0]) if v else None
        mmax, nmax = grid.get("mmax"), grid.get("nmax")
        s["regular"] = nc.dim("m") == mmax and nc.dim("n") == nmax and bool(mmax)
        maps, stats = {}, {}
        if s["regular"]:
            for k in MAP_VARS:
                if k not in nc.vars:
                    continue
                shp = nc.shape(k)
                if shp[-2:] != [nmax, mmax] or len(shp) > 3:
                    continue
                fill = nc.att(k, "_FillValue")
                fill = float(fill) if isinstance(fill, (int, float)) else None
                vals = nc.read(k, rec=shp[0] - 1) if len(shp) == 3 else nc.read(k)
                vals = [_clean(v, fill) for v in vals[-nmax * mmax:]]  # last frame (NC3 reads fixed-size variables whole)
                st = _stats(vals)
                if st:
                    maps[k] = vals
                    stats[k] = {"units": str(nc.att(k, "units", "")), "long_name": str(nc.att(k, "long_name", "")), **st}
        s["map_stats"] = stats
        s["_maps"] = maps
        if "zsmax" in maps and "zb" in maps and "hmax" not in maps:
            h = [(a - b) if a is not None and b is not None else None for a, b in zip(maps["zsmax"], maps["zb"])]
            maps["_depth"] = h
            st = _stats([v for v in h if v is not None and v >= WET])
            if st:
                st["wet_area_km2"] = st["count"] * grid["dx"] * grid["dy"] / 1e6
                stats["zsmax - zb"] = {"units": "m", "long_name": f"maximum depth (wet cells, >= {WET} m)", **st}
        return s
    except Exception as e:  # noqa: BLE001
        warnings.append(f"cannot read {path.name}: {e}")
        return {"file": path.name, "format": _nc_kind(path), "read": False}
    finally:
        nc.close()


def _names(nc, var, n):
    if var in nc.vars:
        try:
            names = [str(x).strip() for x in nc.strings(var)]
            if len(names) == n:
                return names
        except Exception:  # noqa: BLE001
            pass
    return None


def read_his(path: Path, warnings: list) -> dict | None:
    nc = _open_nc(path, warnings)
    if nc is None:
        return {"file": path.name, "format": _nc_kind(path), "read": False}
    try:
        s = _nc_summary(nc)
        s["file"], s["format"], s["read"] = path.name, _nc_kind(path), True
        times = s.get("_times") or []
        groups = {}
        for dim, namevar in (("stations", "station_name"), ("crosssections", "crosssection_name"), ("structures", None),
                             ("drainage", "drainage_name"), ("runup_gauges", "rug_name")):
            n = nc.dim(dim)
            if not n:
                continue
            names = (_names(nc, namevar, n) if namevar else None) or [f"{dim[:-1] if dim.endswith('s') else dim} {k + 1}" for k in range(n)]
            grp = {"names": names, "series": {}, "static": {}}
            for k, v in nc.vars.items():
                d = v["dims"]
                if d == ["time", dim] and len(times) == nc.shape(k)[0]:
                    fill = v["attrs"].get("_FillValue")
                    fill = float(fill) if isinstance(fill, (int, float)) else None
                    flat = nc.read(k)
                    cols = [[_clean(flat[t * n + j], fill) for t in range(len(times))] for j in range(n)]
                    grp["series"][k] = {"units": str(v["attrs"].get("units", "")), "long_name": str(v["attrs"].get("long_name", "")),
                                        "_data": cols, "max": [max((x for x in c if x is not None), default=None) for c in cols],
                                        "min": [min((x for x in c if x is not None), default=None) for c in cols]}
                elif d == [dim] and nc.vars[k].get("attrs") is not None and k not in (namevar,):
                    try:
                        grp["static"][k] = [_clean(x) for x in nc.read(k)]
                    except Exception:  # noqa: BLE001
                        pass
            groups[dim] = grp
        s["groups"] = groups
        for k in ("total_runtime", "average_dt", "status"):
            if k in nc.vars:
                v = nc.read(k)
                s[k] = _clean(v[0]) if v else None
        return s
    except Exception as e:  # noqa: BLE001
        warnings.append(f"cannot read {path.name}: {e}")
        return {"file": path.name, "format": _nc_kind(path), "read": False}
    finally:
        nc.close()


# --------------------------------------------------------------------------- #
# Log
# --------------------------------------------------------------------------- #
def read_log(path: Path) -> dict | None:
    text = read_text(path).replace("\r\n", "\n").replace("\r", "\n")
    if "SFINCS" not in text.upper() and "Build-Revision" not in text:
        return None
    lg = {"file": path.name, "size_kb": _size_kb(path), "processes": {}, "timing": [], "errors": [], "warnings": []}
    m = re.search(r"Build-Revision:\s*\$?Rev:?\s*(.+?)\s*\$?\s*$", text, re.M)
    if m:
        lg["version"] = m.group(1).strip().rstrip("$").strip()
    m = re.search(r"Build-Date:\s*\$?Date:?\s*(.+?)\s*\$?\s*$", text, re.M)
    if m:
        lg["build_date"] = m.group(1).strip().rstrip("$").strip()
    for key, pat in (("active_z", r"active z points\s*:\s*(\d+)"), ("active_uv", r"active u/v points\s*:\s*(\d+)")):
        m = re.search(pat, text, re.I)
        if m:
            lg[key] = int(m.group(1))
    sec = re.search(r"Processes\s*\n-+\n(.*?)\n-+", text, re.S)
    if sec:
        for line in sec.group(1).splitlines():
            if ":" in line:
                k, v = line.split(":", 1)
                lg["processes"][k.strip()] = v.strip()
    m = re.search(r"Using\s+(\d+)\s+of\s+(\d+)\s+available threads", text, re.I)
    if m:
        lg["threads"] = f"{m.group(1)} of {m.group(2)}"
    prog = re.findall(r"^\s*(\d+)% complete", text, re.M)
    lg["progress"] = int(prog[-1]) if prog else None
    lg["finished"] = bool(re.search(r"Simulation finished|Closing off SFINCS", text, re.I))
    for m in re.finditer(r"^\s*(Total time|Time in [\w /-]+?)\s*:\s*([\d.]+)(?:\s*\(\s*([\d.]+)%\))?", text, re.M):
        lg["timing"].append({"item": m.group(1).strip(), "seconds": float(m.group(2)), "percent": float(m.group(3)) if m.group(3) else None})
    m = re.search(r"Average time step \(s\)\s*:\s*([\d.eE+-]+)", text)
    if m:
        lg["average_dt"] = float(m.group(1))
    lg["info"] = []
    for line in text.splitlines():
        s = line.strip()
        mi = re.match(r"Info\s*:\s*(.+)", s)
        if mi:
            if mi.group(1) not in lg["info"]:
                lg["info"].append(mi.group(1).strip())
            continue
        if re.search(r"\berror\b", s, re.I):
            lg["errors"].append(s[:300])
        elif re.search(r"\bwarning\b", s, re.I):
            lg["warnings"].append(s[:300])
        elif re.search(r"instab|NaN|stopdepth|unstable", s, re.I) and "stopdepth" not in s.lower().split("=")[0]:
            lg["warnings"].append(s[:300])
    lg["errors"], lg["warnings"] = lg["errors"][:30], lg["warnings"][:30]
    tt = next((t["seconds"] for t in lg["timing"] if t["item"] == "Total time"), None)
    lg["total_s"] = tt
    lg["_hash"] = hashlib.md5(text.encode("utf-8", "replace")).hexdigest()
    return lg


# --------------------------------------------------------------------------- #
# Model
# --------------------------------------------------------------------------- #
def looks_sfincs(path: Path) -> bool:
    try:
        with open(path, "rb") as f:
            text = f.read(65536).decode("latin-1", "replace")
    except OSError:
        return False
    if re.search(r"^\s*\[", text, re.M):  # SWMM / EPANET sections
        return False
    keys = {k.strip().lower() for k in re.findall(r"^\s*([A-Za-z_]\w*)\s*=", text, re.M)}
    return ("mmax" in keys and "nmax" in keys) or "qtrfile" in keys or len(keys & {"tref", "tstart", "tstop", "dtmapout", "bzsfile", "depfile"}) >= 3


def find_models(arg: str, depth=5) -> list[Path]:
    p = Path(arg).expanduser().resolve()
    if not p.exists():
        sys.exit(f"Path not found: {p}")
    if p.is_file():
        if p.suffix.lower() == ".inp" and looks_sfincs(p):
            return [p]
        q = p.parent / "sfincs.inp"
        if q.is_file():
            return [q]
        sys.exit(f"{p} is not a SFINCS input file (sfincs.inp)")
    found = []

    def walk(d: Path, k: int):
        try:
            entries = sorted(d.iterdir())
        except OSError:
            return
        inps = [e for e in entries if e.is_file() and e.suffix.lower() == ".inp" and looks_sfincs(e)]
        main = [e for e in inps if e.name.lower() == "sfincs.inp"]
        found.extend(main or inps)
        if k > 0:
            for e in entries:
                if e.is_dir() and not e.name.startswith((".", "__")) and e.name.lower() not in ("gis", "subgrid"):
                    walk(e, k - 1)

    walk(p, depth)
    if not found:
        sys.exit(f"No SFINCS model (sfincs.inp) found under {p}")
    return found


def grid_info(params: dict) -> dict:
    if params.get("qtrfile"):
        gi = {"type": "quadtree", "qtrfile": params["qtrfile"]}
    else:
        gi = {"type": "regular"}
    for k in ("mmax", "nmax"):
        v = _f(params, k)
        gi[k] = int(v) if v is not None else None
    for k, d in (("dx", None), ("dy", None), ("x0", 0.0), ("y0", 0.0), ("rotation", 0.0)):
        gi[k] = _f(params, k, d)
    if gi["dy"] is None:
        gi["dy"] = gi["dx"]
    gi["epsg"] = _f(params, "epsg")
    gi["crsgeo"] = bool(_f(params, "crsgeo", 0))
    if gi["mmax"] and gi["nmax"] and gi["dx"] and gi["dy"]:
        gi["cells"] = gi["mmax"] * gi["nmax"]
        gi["extent"] = (gi["mmax"] * gi["dx"], gi["nmax"] * gi["dy"])
        gi["corners"] = [_rot(gi, a, b) for a, b in ((0, 0), (gi["extent"][0], 0), gi["extent"], (0, gi["extent"][1]))]
        xs, ys = [c[0] for c in gi["corners"]], [c[1] for c in gi["corners"]]
        gi["bbox"] = [min(xs), max(xs), min(ys), max(ys)]
    return gi


def _rot(gi, a, b):
    r = math.radians(gi.get("rotation") or 0.0)
    return (gi["x0"] + a * math.cos(r) - b * math.sin(r), gi["y0"] + a * math.sin(r) + b * math.cos(r))


def build_sim(inp: Path) -> dict:
    folder = inp.parent
    warnings: list[str] = []
    params = parse_inp(read_text(inp))
    gi = grid_info(params)
    tref, tstart, tstop = (parse_time(params.get(k)) for k in ("tref", "tstart", "tstop"))
    tref = tref or tstart
    times = {"tref": _tstr(tref), "tstart": _tstr(tstart), "tstop": _tstr(tstop),
             "duration_s": (tstop - tstart).total_seconds() if tstart and tstop else None,
             "tspinup": _f(params, "tspinup")}
    for k in ("dtmapout", "dtout", "dthisout", "dtmaxout", "dtrstout", "trstout", "dtwnd"):
        if k in params:
            times[k] = _f(params, k)

    # input files
    files = []
    for k, v in params.items():
        if k.endswith("file") and v and v.lower() not in ("none", "''"):
            p = folder / v
            files.append({"key": k, "file": v, "role": FILE_KEYS.get(k, ""), "exists": p.is_file(), "size_kb": _size_kb(p) if p.is_file() else None})
            if not p.is_file():
                warnings.append(f"{k} = {v}: file not found")

    def fp(key):
        v = params.get(key)
        return folder / v if v and (folder / v).is_file() else None

    cells = read_cells(folder, params, gi, warnings)

    # boundaries and forcing
    forcing = {}
    if fp("bndfile"):
        forcing["bnd"] = read_xy(fp("bndfile"))
    for key in ("bzsfile", "bzifile", "disfile", "prcfile", "precipfile", "wndfile"):
        if fp(key):
            rows = read_series(fp(key))
            if rows:
                forcing[key] = {"rows": len(rows), "columns": len(rows[0]) - 1, "t0": rows[0][0], "t1": rows[-1][0], "_rows": rows}
                vals = [v for r in rows for v in r[1:]]
                if vals:
                    forcing[key].update({"min": min(vals), "max": max(vals)})
    if fp("srcfile"):
        forcing["src"] = read_xy(fp("srcfile"))
    for key in ("spwfile", "amufile", "amvfile", "ampfile", "amprfile"):
        if fp(key):
            forcing[key] = read_delft3d_meteo(fp(key))
    meteo_nc = {}
    for key in ("netamprfile", "netamuamvfile", "netampfile", "netspwfile", "netbndbzsbzifile", "netsrcdisfile"):
        if fp(key):
            r = read_meteo_nc(fp(key), warnings)
            if r:
                meteo_nc[key] = r

    structures = {}
    if fp("obsfile"):
        structures["obs"] = read_xy(fp("obsfile"))
    for key in ("crsfile", "thdfile", "weirfile"):
        if fp(key):
            structures[key[:-4]] = read_polylines(fp(key))
    if fp("drnfile"):
        structures["drn"] = read_drn(fp("drnfile"))

    subgrid = read_subgrid(fp("sbgfile"), gi, cells, warnings) if fp("sbgfile") else None

    # outputs
    outputs = {"format": params.get("outputformat", "net").lower()}
    mp = folder / "sfincs_map.nc"
    hp = folder / "sfincs_his.nc"
    outputs["map"] = read_map(mp, gi, warnings) if mp.is_file() else None
    outputs["his"] = read_his(hp, warnings) if hp.is_file() else None
    outputs["binary"] = sorted(q.name for q in folder.glob("*.dat") if q.stem in ("zs", "zsmax", "hmax", "vmax", "zb", "zsm", "u", "v", "tmax"))
    rst = sorted(q.name for q in folder.glob("sfincs*.rst"))
    if rst:
        outputs["restart"] = rst

    # logs (deduplicated by content)
    logs, seen = [], {}
    cand = [q for q in sorted(folder.iterdir()) if q.is_file() and q.stat().st_size < 50 * 2 ** 20
            and (q.suffix.lower() == ".log" or re.match(r".*log.*\.txt$|^log", q.name, re.I))]
    for q in cand:
        try:
            lg = read_log(q)
        except OSError:
            lg = None
        if not lg:
            continue
        if lg["_hash"] in seen:
            seen[lg["_hash"]]["same_as"].append(q.name)
            continue
        lg["same_as"] = []
        seen[lg["_hash"]] = lg
        logs.append(lg)
    scripts = []
    for q in sorted(folder.iterdir()):
        if q.is_file() and q.suffix.lower() in (".bat", ".cmd", ".sh", ".ps1") and q.stat().st_size < 20000:
            scripts.append({"file": q.name, "text": read_text(q)})

    # processes
    lg0 = logs[0] if logs else {}
    procs = dict(lg0.get("processes") or {})
    if not procs:
        procs = {lab: "yes" if (params.get(k) if k.endswith("file") else _f(params, k, 0)) else "no" for lab, k in PROC_KEYS}
        procs["Wind"] = "yes" if any(params.get(k) for k in ("wndfile", "spwfile", "amufile", "netamuamvfile", "netspwfile")) else "no"
        procs["Atmospheric pressure"] = "yes" if any(params.get(k) for k in ("ampfile", "netampfile", "spwfile", "netspwfile")) else "no"
        procs["Precipitation"] = "yes" if any(params.get(k) for k in ("prcfile", "precipfile", "amprfile", "netamprfile", "spwfile")) else "no"
        procs["Infiltration"] = "yes" if any(params.get(k) for k in ("qinf", "qinffile", "scsfile", "ksfile", "f0file")) else "no"
        procs["(source)"] = "derived from sfincs.inp"

    # infiltration method
    inf = None
    if params.get("qinffile") or params.get("qinf"):
        inf = "constant rate" + (f" ({params['qinf']} mm/h)" if params.get("qinf") and not params.get("qinffile") else " per cell (qinffile)")
    if params.get("scsfile"):
        inf = "SCS curve number"
    if params.get("smaxfile"):
        inf = "SCS curve number with recovery"
    if params.get("ksfile") and params.get("psifile"):
        inf = "Green-Ampt"
    if params.get("f0file"):
        inf = "Horton"

    # state
    m_ = outputs["map"] or {}
    if lg0.get("errors"):
        state = "error"
    elif lg0.get("finished") or m_.get("status") == 0:
        state = "finished"
    elif lg0:
        state = f"incomplete ({lg0.get('progress')}%)" if lg0.get("progress") is not None else "incomplete"
    elif outputs["map"] or outputs["his"]:
        state = "results present"
    else:
        state = "not run"

    active = cells.get("active") or lg0.get("active_z")
    summary = {
        "Grid": (f"{gi['mmax']} x {gi['nmax']} cells of {g(gi['dx'])} x {g(gi['dy'])} m" if gi["type"] == "regular" and gi.get("mmax")
                 else f"quadtree ({params.get('qtrfile')})"),
        "Active cells": active,
        "Active area (km²)": g(cells["area_km2"], 5) if cells.get("area_km2") else None,
        "Coordinate system": f"EPSG:{g(gi['epsg'])}" if gi.get("epsg") else ("geographic" if gi["crsgeo"] else None),
        "Rotation": f"{g(gi['rotation'])}°" if gi.get("rotation") else None,
        "Simulation": f"{times['tstart']} → {times['tstop']}" if tstart and tstop else None,
        "Duration": _dur(times["duration_s"]),
        "Subgrid": "yes" if params.get("sbgfile") else "no",
        "Infiltration": inf,
        "SFINCS version": lg0.get("version"),
        "Run time": f"{g(lg0['total_s'])} s" if lg0.get("total_s") else (f"{g(m_.get('total_runtime'))} s" if m_.get("total_runtime") else None),
        "State": state,
    }
    physics = {k: params[k] for k in ("advection", "viscosity", "nuvisc", "coriolis", "latitude", "baro", "pavbnd", "gapres", "rhoa", "rhow",
                                      "cdnrb", "cdwnd", "cdval", "manning", "manning_land", "manning_sea", "rgh_lev_land", "qinf",
                                      "zsini", "sfacinf", "spinup_meteo") if k in params}
    numerics = {k: params[k] for k in ("alpha", "theta", "huthresh", "dtmax", "dtmin", "stopdepth", "btfilter", "advlim", "slopelim",
                                       "uvlim", "uvmax", "wiggle_suppression", "bndtype") if k in params}
    output_set = {k: params[k] for k in ("outputformat", "dtmapout", "dtout", "dthisout", "dtmaxout", "dtrstout", "trstout", "storecumprcp",
                                         "storetzsmax", "storevelmax", "storevel", "storeqdrain", "storezvolume", "storemaxwind",
                                         "storehmean", "percentage_done", "nc_deflate_level") if k in params}
    other = sorted(q.name + ("/" if q.is_dir() else "") for q in folder.iterdir())
    return {"name": folder.name if inp.name.lower() == "sfincs.inp" else f"{folder.name}/{inp.stem}", "path": str(folder), "inp": inp.name,
            "summary": summary, "params": params, "grid": gi, "times": times, "_tref": tref, "_tstart": tstart, "_tstop": tstop,
            "processes": procs, "physics": physics, "numerics": numerics, "output_settings": output_set, "infiltration": inf,
            "files": files, "cells": cells, "forcing": forcing, "meteo_nc": meteo_nc, "structures": structures, "subgrid": subgrid,
            "outputs": outputs, "logs": logs, "scripts": scripts, "folder_items": other, "warnings": warnings}


def build_config(arg: str, only: str | None = None) -> dict:
    inps = find_models(arg)
    if only:
        sel = [p for p in inps if p.parent.name.lower() == only.lower() or p.stem.lower() == only.lower()]
        inps = sel or inps
    root = Path(arg).expanduser().resolve()
    root = root if root.is_dir() else root.parent
    return {"root": str(root), "name": root.name, "sims": [build_sim(p) for p in inps]}


# --------------------------------------------------------------------------- #
# Terminal
# --------------------------------------------------------------------------- #
def _his_rows(his, grp="stations", var="point_zs"):
    G = (his or {}).get("groups", {}).get(grp)
    if not G or var not in G["series"]:
        return []
    S = G["series"][var]
    times = his.get("_times") or []
    rows = []
    for j, name in enumerate(G["names"]):
        col = S["_data"][j]
        fin = [(v, t) for v, t in zip(col, times) if v is not None]
        vmax, tmax = max(fin, key=lambda x: x[0]) if fin else (None, None)
        rows.append((name, vmax, tmax, S["min"][j], j))
    return rows


def show_sim(s, full=False):
    h1(f"SFINCS MODEL: {s['name']}")
    row("Folder", s["path"])
    row("Input file", s["inp"])
    h2("Summary")
    for k, v in s["summary"].items():
        row(k, v)
    gi = s["grid"]
    h2("Grid")
    row("Type", gi["type"])
    if gi.get("bbox"):
        b = gi["bbox"]
        row("Origin (x0, y0)", f"{g(gi['x0'], 10)}, {g(gi['y0'], 10)}")
        row("Extent", f"{g(gi['extent'][0])} x {g(gi['extent'][1])} m; x {g(b[0], 10)} .. {g(b[1], 10)}, y {g(b[2], 10)} .. {g(b[3], 10)}")
    c = s["cells"]
    if c.get("mask"):
        row("Mask", ", ".join(f"{k} {v}" for k, v in c["mask"].items()))
    for k, st in c["stats"].items():
        row(f"{st['label']} ({k})", f"{g(st['min'])} .. {g(st['max'])} {st['unit']}, mean {g(st['mean'])}")
    if s["subgrid"]:
        sg = s["subgrid"]
        row("Subgrid", f"{sg['file']} ({sg['format']}), {sg.get('levels', '?')} levels, {sg.get('z points', '?')} z / {sg.get('uv points', '?')} uv points")
        for k, st in sg.get("stats", {}).items():
            row(f"  {k}", f"{g(st['min'])} .. {g(st['max'])}, mean {g(st['mean'])}", indent=4)
    h2("Time")
    for k, v in s["times"].items():
        row(k, _dur(v) if k == "duration_s" else v)
    h2("Processes")
    for k, v in s["processes"].items():
        row(k, v)
    if s["physics"]:
        h2("Physics")
        for k, v in s["physics"].items():
            row(k, v)
    h2("Numerics / output")
    for k, v in {**s["numerics"], **s["output_settings"]}.items():
        row(k, v)
    h2("Input files")
    text_table(["Key", "File", "Role", "kB"], [[f["key"], f["file"], f["role"], g(f["size_kb"], 7) if f["exists"] else "MISSING"] for f in s["files"]],
               indent=4, maxw=40)
    fo = s["forcing"]
    if fo:
        h2("Boundaries and forcing")
        if fo.get("bnd"):
            row("Boundary points", len(fo["bnd"]))
        for key in ("bzsfile", "bzifile", "disfile", "prcfile", "precipfile", "wndfile"):
            if key in fo:
                t = fo[key]
                row(key, f"{t['rows']} times x {t['columns']} columns, t {g(t['t0'])} .. {g(t['t1'])} s, values {g(t.get('min'))} .. {g(t.get('max'))}")
        if fo.get("src"):
            row("Discharge points", len(fo["src"]))
        for key in ("spwfile", "amufile", "amvfile", "ampfile", "amprfile"):
            if key in fo:
                row(key, f"{fo[key].get('frames')} frames {fo[key].get('first_time', '')} .. {fo[key].get('last_time', '')}")
    for key, m in s["meteo_nc"].items():
        row(key, f"{m['file']}: {m.get('times', '?')} times {' .. '.join(m.get('time_range', []))}, grid {m.get('grid', '?')}")
        for v, st in m.get("series", {}).items():
            row(f"  {v}", f"max {g(st['max'])} {st['units']}, peak grid-mean {g(st['peak_mean'])} {st['units']}", indent=4)
    st = s["structures"]
    if st:
        h2("Observation points and structures")
        if st.get("obs"):
            row("Observation points", ", ".join(o["name"] for o in st["obs"]))
        for key, lab in (("crs", "Cross-sections"), ("thd", "Thin dams"), ("weir", "Weirs")):
            if st.get(key):
                row(lab, ", ".join(f"{p['name']} ({len(p['points'])} pts)" for p in st[key]))
        if st.get("drn"):
            row("Drainage structures", len(st["drn"]))
    o = s["outputs"]
    if o.get("map") or o.get("his"):
        h2("Results")
        m = o.get("map")
        if m:
            row(m["file"], f"{m['format']}, {m.get('times', 0)} map times {' .. '.join(m.get('time_range', []))}" if m.get("read") else f"{m['format']} (not read)")
            for k, v in (m.get("map_stats") or {}).items():
                row(f"  {k}", f"{g(v['min'])} .. {g(v['max'])} {v['units']}" + (f", wet area {g(v['wet_area_km2'], 5)} km²" if v.get("wet_area_km2") else ""),
                    indent=4)
        hs = o.get("his")
        if hs:
            row(hs["file"], f"{hs['format']}, {hs.get('times', 0)} times" if hs.get("read") else f"{hs['format']} (not read)")
            rows = _his_rows(hs)
            if rows:
                text_table(["Station", "Max zs (m)", "Time of max"], [[r[0], g(r[1]), _tstr(r[2])] for r in rows], indent=4, maxw=30)
            G = hs.get("groups", {}).get("crosssections")
            if G and "crosssection_discharge" in G["series"]:
                S = G["series"]["crosssection_discharge"]
                text_table(["Cross-section", "Max Q (m3/s)", "Min Q (m3/s)"], [[n, g(S["max"][j]), g(S["min"][j])] for j, n in enumerate(G["names"])],
                           indent=4, maxw=30)
    for lg in s["logs"]:
        h2(f"Log: {lg['file']}" + (f" (same as {', '.join(lg['same_as'])})" if lg["same_as"] else ""))
        row("Version", lg.get("version"))
        row("Build date", lg.get("build_date"))
        row("Active z / uv points", f"{lg.get('active_z', '')} / {lg.get('active_uv', '')}")
        row("Threads", lg.get("threads"))
        row("Progress", f"{lg['progress']}%" if lg.get("progress") is not None else None)
        row("Finished", "yes" if lg["finished"] else "no")
        row("Average time step (s)", lg.get("average_dt"))
        row("Info messages", len(lg.get("info", [])) or None)
        if full:
            for x in lg.get("info", []):
                print(f"      {x}")
        for t in lg["timing"]:
            row(f"  {t['item']}", f"{g(t['seconds'])} s" + (f" ({g(t['percent'])}%)" if t["percent"] is not None else ""), indent=4)
        for e in lg["errors"] + lg["warnings"]:
            print(f"    ! {e}")
    if full:
        h2("All sfincs.inp keys")
        for k, v in s["params"].items():
            row(k, v, indent=4)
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
svg.map .dom{fill:none;stroke:var(--ink);stroke-width:1;stroke-dasharray:4 3}
svg.map .lbl{font-size:10px;paint-order:stroke;stroke:var(--panel);stroke-width:3px;stroke-linejoin:round}
svg.map image{image-rendering:pixelated}
.cbar{display:flex;align-items:center;gap:8px;font-size:12px;color:var(--muted);margin:2px 0 10px;flex-wrap:wrap}
.cbar i{display:inline-block;width:220px;height:10px;border-radius:2px}
.maps{display:grid;grid-template-columns:repeat(auto-fit,minmax(460px,1fr));gap:4px 22px}
"""


def _hex(c):
    return tuple(int(c[k:k + 2], 16) for k in (1, 3, 5))


def _lut(steps, n=256):
    out = []
    for i in range(n):
        x = i / (n - 1) * (len(steps) - 1)
        k = min(int(x), len(steps) - 2)
        f = x - k
        a, b = _hex(steps[k]), _hex(steps[k + 1])
        out.append(tuple(round(a[j] * (1 - f) + b[j] * f) for j in range(3)))
    return out


def _png(w, h, raw: bytes) -> str:
    def chunk(t, d):
        return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    png = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 6, 0, 0, 0))
           + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))
    return base64.b64encode(png).decode()


def _raster(gi, colour) -> tuple[str, int]:
    """PNG (base64) of the regular grid: colour(i) -> (r, g, b) or None for cell index i = n * mmax + m."""
    mmax, nmax = gi["mmax"], gi["nmax"]
    s = max(1, math.ceil(max(mmax, nmax) / MAX_PX))
    W, H = (mmax + s - 1) // s, (nmax + s - 1) // s
    raw = bytearray()
    clear = b"\x00\x00\x00\x00"
    for r in range(H):
        n = nmax - 1 - r * s
        base = n * mmax
        raw.append(0)
        line = bytearray()
        for c in range(W):
            col = colour(base + c * s)
            line += clear if col is None else bytes((col[0], col[1], col[2], 255))
        raw += line
    return _png(W, H, bytes(raw)), s


def _scale_fn(vals, steps, lo=None, hi=None, below=None):
    """colour function and its range for a value grid; ``below`` draws values under it in the dry colour."""
    if lo is None or hi is None:
        plo, phi = _pct([v for v in vals if v is not None and (below is None or v >= below)])
        lo = plo if lo is None else lo
        hi = phi if hi is None else hi
    if lo is None:
        return None, None, None
    if hi <= lo:
        hi = lo + (abs(lo) * 0.1 or 1.0)
    lut = _lut(steps)
    span = hi - lo

    def colour(i):
        v = vals[i]
        if v is None:
            return None
        if below is not None and v < below:
            return DRY
        k = int((v - lo) / span * 255)
        return lut[0 if k < 0 else 255 if k > 255 else k]
    return colour, lo, hi


def _overlays(s, F) -> tuple[list, list]:
    o, leg = [], []
    fo, st = s["forcing"], s["structures"]
    if fo.get("bnd"):
        o += [f'<circle cx="{F.X(p["x"]):.1f}" cy="{F.Y(p["y"]):.1f}" r="2.6" fill="{SERIES[1]}"><title>boundary point {_e(p["name"])}</title></circle>'
              for p in fo["bnd"]]
        leg.append((f"background:{SERIES[1]}", f"water level boundary points ({len(fo['bnd'])})", "dot"))
    if fo.get("src"):
        for p in fo["src"]:
            x, y = F.X(p["x"]), F.Y(p["y"])
            o.append(f'<path d="M{x:.1f},{y - 5:.1f} L{x + 4.5:.1f},{y + 3:.1f} L{x - 4.5:.1f},{y + 3:.1f} Z" fill="{SERIES[5]}">'
                     f'<title>discharge point {_e(p["name"])}</title></path>')
        leg.append((f"background:{SERIES[5]}", f"discharge points ({len(fo['src'])})", "dot"))
    for key, col, w, lab, dash in (("thd", "#3d3d3d", 2, "thin dams", ""), ("weir", SERIES[7], 3, "weirs", ""),
                                   ("crs", SERIES[2], 2.4, "cross-sections", "5 3")):
        pls = st.get(key) or []
        for pl in pls:
            pts = [(p[0], p[1]) for p in pl["points"] if len(p) >= 2]
            if len(pts) >= 2:
                extra = f", z {g(pl['points'][0][2])} m" if key == "weir" and len(pl["points"][0]) > 2 else ""
                o.append(f'<polyline points="{F.pts(pts)}" fill="none" stroke="{col}" stroke-width="{w}"'
                         f'{f" stroke-dasharray={chr(34)}{dash}{chr(34)}" if dash else ""}><title>{lab[:-1]} {_e(pl["name"])}{extra}</title></polyline>')
                if key == "crs":
                    o.append(f'<text x="{F.X(pts[-1][0]) + 4:.1f}" y="{F.Y(pts[-1][1]) + 4:.1f}" class="lbl" fill="{col}">{_e(pl["name"])}</text>')
        if pls:
            leg.append((f"border-color:{col}", f"{lab} ({len(pls)})", "ln"))
    for d in st.get("drn") or []:
        o.append(f'<line x1="{F.X(d["sink"][0]):.1f}" y1="{F.Y(d["sink"][1]):.1f}" x2="{F.X(d["source"][0]):.1f}" y2="{F.Y(d["source"][1]):.1f}" '
                 f'stroke="{SERIES[4]}" stroke-width="2.4"><title>drainage structure type {d["type"]}</title></line>')
    if st.get("drn"):
        leg.append((f"border-color:{SERIES[4]}", f"drainage structures ({len(st['drn'])})", "ln"))
    if st.get("obs"):
        for p in st["obs"]:
            x, y = F.X(p["x"]), F.Y(p["y"])
            o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{SERIES[6]}" stroke="#fff" stroke-width="1"><title>{_e(p["name"])}</title></circle>'
                     f'<text x="{x + 6:.1f}" y="{y - 5:.1f}" class="lbl">{_e(p["name"])}</text>')
        leg.append((f"background:{SERIES[6]}", f"observation points ({len(st['obs'])})", "dot"))
    return o, leg


def _frame(s, w=760, hmax=620):
    gi = s["grid"]
    pts = list(gi.get("corners") or [])
    fo, st = s["forcing"], s["structures"]
    pts += [(p["x"], p["y"]) for p in (fo.get("bnd") or []) + (fo.get("src") or []) + (st.get("obs") or [])]
    for key in ("crs", "thd", "weir"):
        pts += [(p[0], p[1]) for pl in st.get(key) or [] for p in pl["points"] if len(p) >= 2]
    return MapFrame(pts, w=w, hmax=hmax, pad=0.02) if pts else None


def _legend(items) -> str:
    out = ['<div class="legend">']
    for style, label, kind in items:
        out.append(f'<span><i class="{kind}" style="{style}"></i>{_e(label)}</span>')
    return "".join(out) + "</div>"


def map_svg(s, colour=None, overlays=True, extra=None) -> str:
    gi = s["grid"]
    F = _frame(s)
    if F is None or not F.ok:
        return ""
    o = []
    if colour is not None and gi.get("mmax") and gi["type"] == "regular":
        png, _ = _raster(gi, colour)
        Wp, Hp = gi["extent"][0] * F.sc, gi["extent"][1] * F.sc
        o.append(f'<image href="data:image/png;base64,{png}" x="0" y="{-Hp:.2f}" width="{Wp:.2f}" height="{Hp:.2f}" preserveAspectRatio="none" '
                 f'transform="translate({F.X(gi["x0"]):.2f},{F.Y(gi["y0"]):.2f}) rotate({-(gi.get("rotation") or 0):g})"/>')
    if extra:
        o += extra(F)
    if gi.get("corners"):
        o.append(f'<polygon points="{F.pts(gi["corners"])}" class="dom"><title>grid extent {gi["mmax"]} x {gi["nmax"]}</title></polygon>')
    leg = []
    if overlays:
        ov, leg = _overlays(s, F)
        o += ov
    return F.svg(o) + (_legend(leg) if leg else "")


def _cbar(lo, hi, steps, label, unit, note=""):
    grad = ",".join(steps)
    return (f'<div class="cbar"><span>{g(lo)}</span><i style="background:linear-gradient(90deg,{grad})"></i><span>{g(hi)} {_e(unit)}</span>'
            f'<span>{_e(label)}{(" · " + _e(note)) if note else ""}</span></div>')


def _maps_html(s) -> str:
    gi, c = s["grid"], s["cells"]
    if gi["type"] != "regular" or not gi.get("mmax"):
        return ""
    out = []
    mask = c.get("_mask")
    if mask is not None:
        mcol = {1: ACTIVE, 2: _hex(SERIES[1]), 3: _hex(SERIES[3])}

        def colour(i):
            return mcol.get(mask[i])
        legs = [(f"background:rgb{ACTIVE}", f"active cells ({c['mask']['active']})", "bx")]
        if c["mask"]["water level boundary"]:
            legs.append((f"background:{SERIES[1]}", f"water level boundary cells, msk = 2 ({c['mask']['water level boundary']})", "bx"))
        if c["mask"]["outflow boundary"]:
            legs.append((f"background:{SERIES[3]}", f"outflow boundary cells, msk = 3 ({c['mask']['outflow boundary']})", "bx"))
        out.append(("Model domain (mask)", _legend(legs) + map_svg(s, colour), True))
    m = (s["outputs"].get("map") or {}).get("_maps", {})
    bed = m.get("zb"), "zb in sfincs_map.nc"
    if bed[0] is None and c["_grids"].get("depfile"):
        bed = c["_grids"]["depfile"], f"depfile {s['params'].get('depfile')}"
    if bed[0] is None and (s["subgrid"] or {}).get("_zmin"):
        bed = s["subgrid"]["_zmin"], "subgrid z_zmin (lowest level in each cell)"
    if bed[0] is not None:
        col, lo, hi = _scale_fn(bed[0], SEQ_LAND)
        if col:
            out.append(("Bed level", map_svg(s, col) + _cbar(lo, hi, SEQ_LAND, "bed level", "m", f"{bed[1]}; colours span the 1st-99th percentile"), True))
    depth = m.get("hmax") or m.get("_depth")
    if depth:
        vals = [v for v in depth if v is not None and v >= WET]
        if vals:
            col, lo, hi = _scale_fn(depth, SEQ, lo=WET, below=WET)
            out.append(("Maximum water depth", map_svg(s, col) + _cbar(lo, hi, SEQ, "maximum depth", "m",
                                                                       f"{'hmax' if m.get('hmax') else 'zsmax - zb'}; grey: below {WET} m (dry)"), True))
    for key, steps, label, unit, conv in (("zsmax", SEQ, "Maximum water level", "m", None), ("vmax", SEQ, "Maximum velocity", "m/s", None),
                                          ("cumprcp", SEQ_RAIN, "Cumulative precipitation", "mm", 1000.0),
                                          ("cuminf", SEQ_RAIN, "Cumulative infiltration", "mm", 1000.0),
                                          ("t_zsmax", SEQ, "Time of maximum water level", "h after tstart", "t")):
        vals = m.get(key)
        if not vals:
            continue
        if conv == "t":
            t0 = ((s["_tstart"] - s["_tref"]).total_seconds() if s["_tstart"] and s["_tref"] else 0.0)
            vals = [(v - t0) / 3600 if v is not None else None for v in vals]
            if depth:
                vals = [v if d is not None and d >= WET else None for v, d in zip(vals, depth)]
        elif conv:
            vals = [v * conv if v is not None else None for v in vals]
        col, lo, hi = _scale_fn(vals, steps)
        if col:
            out.append((label, map_svg(s, col, overlays=False) + _cbar(lo, hi, steps, label.lower(), unit), False))
    for key in ("qinffile", "manningfile", "scsfile", "ksfile", "smaxfile", "f0file"):
        vals = c["_grids"].get(key)
        if vals:
            st = c["stats"][key]
            col, lo, hi = _scale_fn(vals, SEQ_RAIN if key != "manningfile" else SEQ_LAND)
            if col:
                out.append((f"{st['label']} ({key})", map_svg(s, col, overlays=False)
                            + _cbar(lo, hi, SEQ_RAIN if key != "manningfile" else SEQ_LAND, st["label"].lower(), st["unit"], st["file"]), False))
    rain = next((r for r in s["meteo_nc"].values() if r.get("_x") and r.get("series")), None)
    if rain:
        v, ser = next(iter(rain["series"].items()))
        xs, ys, tot = rain["_x"], rain["_y"], ser["_frame_sum"]
        times = rain.get("_times") or []
        dth = ((times[1] - times[0]).total_seconds() / 3600) if len(times) > 1 else 1.0
        per_h = "/h" in ser["units"] or "hr" in ser["units"] or "h-1" in ser["units"]
        tot = [t * dth if per_h else t for t in tot]
        fin = [t for t in tot if t]
        if fin and len(xs) > 1 and len(ys) > 1:
            lo, hi = 0.0, max(fin)
            lut = _lut(SEQ_RAIN)
            hx, hy = abs(xs[1] - xs[0]) / 2, abs(ys[1] - ys[0]) / 2

            def cells(F):
                o = []
                for j, y in enumerate(ys):
                    for i, x in enumerate(xs):
                        t = tot[j * len(xs) + i]
                        r, g_, b = lut[min(255, int(t / hi * 255))] if hi else lut[0]
                        o.append(f'<rect x="{F.X(x - hx):.1f}" y="{F.Y(y + hy):.1f}" width="{2 * hx * F.sc:.1f}" height="{2 * hy * F.sc:.1f}" '
                                 f'fill="rgb({r},{g_},{b})" fill-opacity=".85"><title>{g(t)} mm</title></rect>')
                return o
            out.append((f"Total rainfall of the forcing ({rain['file']})", map_svg(s, None, overlays=True, extra=cells)
                        + _cbar(lo, hi, SEQ_RAIN, f"total {v} over the forcing period", "mm" if per_h else ser["units"],
                                f"{rain.get('grid', '')} cells; hover a cell for its total"), False))
    if not out:
        return ""
    return "".join(_blk(_e(t), b, open_=o) for t, b, o in out)


def _lines(series, *a, **k) -> str:
    """svg_lines, with the legend as HTML above the chart when there are many series (it would not fit inside)."""
    series = [x for x in series if x[2] and x[3] and any(v is not None for v in x[3])]
    if len(series) <= 3:
        return svg_lines(series, *a, **k)
    return _legend([(f"border-color:{c}", lab, "ln") for lab, c, _, _ in series]) + svg_lines(series, *a, legend=False, **k)


def _xfmt(tref):
    def f(h):
        try:
            return (tref + dt.timedelta(hours=h)).strftime("%m-%d %H:%M")
        except (OverflowError, ValueError):
            return g(h)
    return f


def _hours(s, times):
    tref = s["_tref"] or (times[0] if times else None)
    return [(t - tref).total_seconds() / 3600 for t in times], tref


def _series_rows(rows, labels, unit, s, ylabel):
    if not rows or len(rows[0]) < 2:
        return ""
    tref = s["_tref"]
    t = [r[0] / 3600 for r in rows]
    ncol = len(rows[0]) - 1
    cols = [[r[k] if k < len(r) else None for r in rows] for k in range(1, ncol + 1)]
    note = ""
    uniq = []
    for k, col in enumerate(cols):
        if not any(col == u[1] for u in uniq):
            uniq.append((k, col))
    if len(uniq) == 1 and ncol > 1:
        series = [(f"all {ncol} {labels}", SERIES[0], t, uniq[0][1])]
        note = f"All {ncol} {labels} have the same series."
    else:
        series = [(f"{labels[:-1]} {k + 1}", SERIES[i % 8], t, col) for i, (k, col) in enumerate(uniq[:8])]
        if len(uniq) > 8:
            note = f"First 8 of {len(uniq)} distinct series shown."
    xf = _xfmt(tref) if tref else None
    return (_lines(series, f"time (from tref {_tstr(tref)})" if tref else "hours after tref", ylabel, h=210, xfmt=xf)
            + f'<p class="muted">{len(rows)} times, {g(rows[0][0])} .. {g(rows[-1][0])} s after tref. {_e(note)}</p>')


def _forcing_html(s) -> str:
    fo = s["forcing"]
    out = []
    if fo.get("bnd"):
        out.append(_blk(f"Water level boundary points ({_e(s['params'].get('bndfile'))})",
                        _table(["#", "x", "y"], [[k + 1, g(p["x"], 10), g(p["y"], 10)] for k, p in enumerate(fo["bnd"])]),
                        f"{len(fo['bnd'])} points", open_=len(fo["bnd"]) <= 8))
    for key, lab, unit in (("bzsfile", "water level (m)", "m"), ("bzifile", "IG water level (m)", "m")):
        if key in fo:
            out.append(f"<h4>{key} {_e(s['params'][key])}</h4>" + _series_rows(fo[key]["_rows"], "boundary points", unit, s, lab))
    if fo.get("src"):
        out.append("<h4>Point discharges</h4>" + _table(["#", "Name", "x", "y"], [[k + 1, _e(p["name"]), g(p["x"], 10), g(p["y"], 10)]
                                                                               for k, p in enumerate(fo["src"])]))
    if "disfile" in fo:
        out.append(f"<h4>disfile {_e(s['params']['disfile'])}</h4>" + _series_rows(fo["disfile"]["_rows"], "discharge points", "m3/s", s, "Q (m3/s)"))
    for key in ("prcfile", "precipfile"):
        if key in fo:
            out.append(f"<h4>{key} {_e(s['params'][key])}</h4>" + _series_rows([r[:2] for r in fo[key]["_rows"]], "series", "mm/h", s,
                                                                              "precipitation (mm/h)"))
    if "wndfile" in fo:
        out.append(f"<h4>wndfile {_e(s['params']['wndfile'])}</h4>" + _series_rows([r[:2] for r in fo["wndfile"]["_rows"]], "series", "m/s", s,
                                                                                  "wind speed (m/s)"))
    for key in ("spwfile", "amufile", "amvfile", "ampfile", "amprfile"):
        if key in fo:
            d = fo[key]
            out.append(f"<h4>{key} {_e(s['params'][key])}</h4>" + _kv([("Time frames", d.get("frames")), ("First / last time",
                                                                      f"{d.get('first_time', '')} / {d.get('last_time', '')}")] + list(d.get("header", {}).items())))
    for key, m in s["meteo_nc"].items():
        body = _two([("File", f"{m['file']} ({m['format']})"), ("Role", FILE_KEYS.get(key)), ("Times", m.get("times")),
                     ("Period", " → ".join(m.get("time_range", []))), ("Grid", m.get("grid")),
                     ("Resolution", g(m.get("resolution")) if m.get("resolution") else None)])
        times = m.get("_times") or []
        for v, st in m.get("series", {}).items():
            h, tref = _hours(s, times)
            body += (f"<h4>{_e(v)} ({_e(st['units'])}) over the forcing grid</h4>"
                     + _lines([("grid maximum", SERIES[1], h, st["_max"]), ("grid mean", SERIES[0], h, st["_mean"])],
                                 f"time (from tref {_tstr(tref)})", st["units"], h=210, xfmt=_xfmt(tref) if tref else None, ymin=0 if (st["max"] or 0) >= 0 else None)
                     + f'<p class="muted">Peak: {g(st["max"])} {_e(st["units"])} in one cell; {g(st["peak_mean"])} {_e(st["units"])} as grid mean.</p>')
        body += _table(["Variable", "Dimensions", "Units", "Long name"], [[_e(x["name"]), _e(x["dims"]), _e(x["units"]), _e(x["long_name"])]
                                                                        for x in m["vars"]], sortable=False)
        out.append(_blk(f"{_e(key)} · {_e(m['file'])}", body, FILE_KEYS.get(key, "")))
    return "".join(out)


def _structures_html(s) -> str:
    st = s["structures"]
    out = []
    if st.get("obs"):
        out.append("<h4>Observation points</h4>" + _table(["#", "Name", "x", "y"], [[k + 1, _e(p["name"]), g(p["x"], 10), g(p["y"], 10)]
                                                                                 for k, p in enumerate(st["obs"])]))
    for key, lab in (("crs", "Cross-sections"), ("thd", "Thin dams"), ("weir", "Weirs")):
        pls = st.get(key)
        if not pls:
            continue
        rows = []
        for pl in pls:
            P = pl["points"]
            ln = sum(math.hypot(P[k + 1][0] - P[k][0], P[k + 1][1] - P[k][1]) for k in range(len(P) - 1) if len(P[k]) > 1 and len(P[k + 1]) > 1)
            extra = ""
            if key == "weir" and P and len(P[0]) >= 4:
                zs = [p[2] for p in P]
                extra = f"crest {g(min(zs))} .. {g(max(zs))} m, Cd {g(P[0][3])}"
            rows.append([_e(pl["name"]), len(P), g(ln), _e(extra)])
        out.append(f"<h4>{lab}</h4>" + _table(["Name", "Points", "Length (m)", "Details"], rows))
    if st.get("drn"):
        out.append("<h4>Drainage structures</h4>" + _table(["#", "Sink (x, y)", "Source (x, y)", "Type", "Parameters"],
                                                          [[k + 1, f"{g(d['sink'][0], 10)}, {g(d['sink'][1], 10)}", f"{g(d['source'][0], 10)}, {g(d['source'][1], 10)}",
                                                            d["type"], _e(" ".join(g(x) for x in d["params"]))] for k, d in enumerate(st["drn"])]))
    return "".join(out)


def _results_html(s) -> str:
    o = s["outputs"]
    out = []
    m = o.get("map")
    if m:
        kv = [("File", f"{m['file']} ({m['format']})"), ("Map times", m.get("times")), ("Period", " → ".join(m.get("time_range", []))),
              ("Run time (s)", g(m.get("total_runtime"))), ("Average time step (s)", g(m.get("average_dt"))),
              ("Status", {0: "0 (no error)"}.get(m.get("status"), g(m.get("status"))))]
        body = _two(kv)
        if not m.get("read"):
            body += '<p class="warn">Not read - NetCDF-4 files need the netCDF4 package (pip install netCDF4).</p>'
        if m.get("map_stats"):
            body += "<h4>Maps</h4>" + _table(["Variable", "Long name", "Units", "Min", "Mean", "Max", "Cells", "Wet area (km²)"],
                                             [[_e(k), _e(v["long_name"]), _e(v["units"]), g(v["min"]), g(v["mean"]), g(v["max"]), v["count"],
                                               g(v.get("wet_area_km2"), 5) if v.get("wet_area_km2") else ""] for k, v in m["map_stats"].items()])
        if m.get("vars"):
            body += _blk("Variables", _table(["Variable", "Dimensions", "Units", "Long name"], [[_e(x["name"]), _e(x["dims"]), _e(x["units"]),
                                                                                              _e(x["long_name"])] for x in m["vars"]]), f"{len(m['vars'])}", open_=False)
        out.append(_blk(f"Map output · {_e(m['file'])}", body))
    hs = o.get("his")
    if hs:
        body = _two([("File", f"{hs['file']} ({hs['format']})"), ("Times", hs.get("times")), ("Period", " → ".join(hs.get("time_range", [])))])
        if not hs.get("read"):
            body += '<p class="warn">Not read - NetCDF-4 files need the netCDF4 package (pip install netCDF4).</p>'
        times = hs.get("_times") or []
        h, tref = _hours(s, times)
        xf = _xfmt(tref) if tref else None
        xl = f"time (from tref {_tstr(tref)})"
        for grp, G in (hs.get("groups") or {}).items():
            for var, S in G["series"].items():
                series = [(G["names"][j], SERIES[j % 8], h, S["_data"][j]) for j in range(min(8, len(G["names"])))]
                more = f" First 8 of {len(G['names'])} shown." if len(G["names"]) > 8 else ""
                body += (f"<h4>{_e(S['long_name'] or var)} ({_e(S['units'])}) · {_e(var)}</h4>"
                         + _lines(series, xl, S["units"], h=240, xfmt=xf) + (f'<p class="muted">{_e(more)}</p>' if more else ""))
            rows = []
            zs = G["series"].get("point_zs")
            zb = G["static"].get("point_zb")
            xkey = next((k for k in ("station_x", "point_x", "structure_x") if k in G["static"] and k.replace("_x", "_y") in G["static"]), None)
            skip = {"station_x", "station_y", "point_x", "point_y", "structure_x", "structure_y", "station_id", "point_zb"}
            extra = [k for k in G["static"] if k not in skip]
            signed = [v for v, S in G["series"].items() if any(m is not None and m < 0 for m in S["min"])]
            for j, name in enumerate(G["names"]):
                r = [_e(name)]
                if xkey:
                    r += [g(G["static"][xkey][j], 10), g(G["static"][xkey.replace("_x", "_y")][j], 10)]
                if zb is not None:
                    r.append(g(zb[j]))
                r += [g(G["static"][k][j]) for k in extra]
                for var, S in G["series"].items():
                    r.append(g(S["max"][j]))
                    if var in signed:
                        r.append(g(S["min"][j]))
                if zs and zb is not None:
                    mx = zs["max"][j]
                    r.append(g(mx - zb[j]) if mx is not None and zb[j] is not None else "")
                rows.append(r)
            heads = ["Name"] + (["x", "y"] if xkey else []) + (["Bed level (m)"] if zb is not None else []) + extra
            for v in G["series"]:
                heads += [f"max {v}"] + ([f"min {v}"] if v in signed else [])
            if zs and zb is not None:
                heads.append("max depth (m)")
            if G["series"] or len(heads) > 1:
                body += f"<h4>{_e(grp)}</h4>" + _table(heads, rows)
        out.append(_blk(f"Point output · {_e(hs['file'])}", body))
    if o.get("binary"):
        out.append(f"<p>Binary output: {_e(', '.join(o['binary']))}</p>")
    if o.get("restart"):
        out.append(f"<p>Restart files: {_e(', '.join(o['restart']))}</p>")
    return "".join(out)


def _logs_html(s) -> str:
    out = []
    for lg in s["logs"]:
        kv = [("Version", lg.get("version")), ("Build date", lg.get("build_date")), ("Active z points", lg.get("active_z")),
              ("Active u/v points", lg.get("active_uv")), ("Threads", lg.get("threads")),
              ("Progress", f"{lg['progress']}%" if lg.get("progress") is not None else None), ("Finished", "yes" if lg["finished"] else "no"),
              ("Total time (s)", g(lg.get("total_s"))), ("Average time step (s)", g(lg.get("average_dt"))),
              ("Same content as", ", ".join(lg["same_as"]))]
        body = _two(kv)
        parts = [t for t in lg["timing"] if t["item"].startswith("Time in") and t["item"] not in ("Time in simulation",)]
        if parts:
            body += "<h4>Computation time by part</h4>" + svg_bars([t["item"].replace("Time in ", "") for t in parts], [t["seconds"] for t in parts],
                                                                   "s", colour=SERIES[0])
        if lg["errors"] or lg["warnings"]:
            body += '<ul class="warns">' + "".join(f"<li>{_e(x)}</li>" for x in lg["errors"] + lg["warnings"]) + "</ul>"
        if lg.get("info"):
            body += "<h4>Info messages</h4><ul>" + "".join(f"<li>{_e(x)}</li>" for x in lg["info"][:80]) + "</ul>"
        out.append(_blk(f"Log · {_e(lg['file'])}", body, lg.get("version", ""), open_=lg is s["logs"][0]))
    for sc in s["scripts"]:
        out.append(_blk(f"Run script · {_e(sc['file'])}", f'<pre class="log">{_e(sc["text"])}</pre>', open_=False))
    return "".join(out)


def _sim_html(s, si) -> tuple[str, list]:
    present, out = [], []

    def add(bid, title, body, note="", open_=True):
        if body:
            present.append((bid, title))
            out.append(_blk(title, body, note, open_=open_, bid=bid))

    sm, gi, c = s["summary"], s["grid"], s["cells"]
    tiles = [(f"{gi['mmax']} × {gi['nmax']}" if gi.get("mmax") else "quadtree", "grid cells"),
             (g(gi["dx"]) + " m" if gi.get("dx") else None, "cell size"), (sm.get("Active cells"), "active cells"),
             (sm.get("Active area (km²)"), "active area (km²)"), (sm.get("Duration", "").split(" (")[0] or None, "simulated"),
             (sm.get("SFINCS version", "").split(" ")[0] if sm.get("SFINCS version") else None, "SFINCS version"), (sm.get("State"), "state")]
    add(f"s{si}-sum", "Summary", '<div class="stats">' + "".join(f'<div class="stat"><b>{_e(v)}</b><span>{_e(k)}</span></div>'
                                                               for v, k in tiles if v not in (None, "")) + "</div>" + _two(list(sm.items())))
    add(f"s{si}-map", "Maps", _maps_html(s))
    # grid
    gb = [_two([("Type", gi["type"]), ("mmax × nmax", f"{gi['mmax']} × {gi['nmax']}" if gi.get("mmax") else None),
                ("dx × dy (m)", f"{g(gi['dx'])} × {g(gi['dy'])}" if gi.get("dx") else None), ("Origin x0, y0", f"{g(gi['x0'], 10)}, {g(gi['y0'], 10)}"),
                ("Rotation (°)", g(gi.get("rotation"))), ("EPSG", g(gi.get("epsg"))), ("Geographic", "yes" if gi["crsgeo"] else None),
                ("Extent (m)", f"{g(gi['extent'][0])} × {g(gi['extent'][1])}" if gi.get("extent") else None),
                ("Bounding box", "x {} .. {}, y {} .. {}".format(*(g(v, 10) for v in gi["bbox"])) if gi.get("bbox") else None),
                ("Input format", c.get("format"))])]
    if c.get("mask"):
        gb.append("<h4>Mask</h4>" + _kv([(k, f"{v} ({100 * v / gi['cells']:.1f}%)") for k, v in c["mask"].items()]))
    if c["stats"]:
        gb.append("<h4>Per-cell inputs</h4>" + _table(["File key", "File", "Quantity", "Unit", "Min", "Mean", "Max", "Cells"],
                                                     [[_e(k), _e(v["file"]), _e(v["label"]), _e(v["unit"]), g(v["min"]), g(v["mean"]), g(v["max"]), v["count"]]
                                                      for k, v in c["stats"].items()]))
    sg = s["subgrid"]
    if sg:
        gb.append("<h4>Subgrid tables</h4>" + _two([("File", f"{sg['file']} ({sg['format']})"), ("Levels", sg.get("levels")),
                                                     ("z points", sg.get("z points")), ("u/v points", sg.get("uv points"))]))
        if sg.get("stats"):
            gb.append(_table(["Variable", "Min", "Mean", "Max", "Count"], [[_e(k), g(v["min"]), g(v["mean"]), g(v["max"]), v["count"]]
                                                                          for k, v in sg["stats"].items()], sortable=False))
    add(f"s{si}-grid", "Grid", "".join(gb))
    t = s["times"]
    tb = _two([("Reference time (tref)", t["tref"]), ("Start (tstart)", t["tstart"]), ("Stop (tstop)", t["tstop"]), ("Duration", _dur(t["duration_s"])),
               ("Spin-up (s)", g(t.get("tspinup")))] + [(PARAM_DOC.get(k, k) + f" ({k})", g(v)) for k, v in t.items()
                                                       if k not in ("tref", "tstart", "tstop", "duration_s", "tspinup")])
    add(f"s{si}-time", "Time", tb)
    pb = _two(list(s["processes"].items()))
    if s["infiltration"]:
        pb += f"<p>Infiltration method: <b>{_e(s['infiltration'])}</b></p>"
    for lab, d in (("Physics", s["physics"]), ("Numerics", s["numerics"]), ("Output", s["output_settings"])):
        if d:
            pb += f"<h4>{lab}</h4>" + _table(["Key", "Value", "Meaning"], [[_e(k), _e(v), _e(PARAM_DOC.get(k, ""))] for k, v in d.items()], sortable=False)
    add(f"s{si}-phys", "Processes and settings", pb)
    add(f"s{si}-inp", "Input files", _table(["Key", "File", "Role", "Size (kB)"], [[_e(f["key"]), _e(f["file"]), _e(f["role"]),
                                                                                   g(f["size_kb"], 7) if f["exists"] else ("<b class=warn>missing</b>", "")]
                                                                                  for f in s["files"]]), f"{len(s['files'])} files")
    add(f"s{si}-bc", "Boundaries and forcing", _forcing_html(s))
    add(f"s{si}-str", "Observation points and structures", _structures_html(s))
    add(f"s{si}-res", "Results", _results_html(s))
    add(f"s{si}-log", "Log and run scripts", _logs_html(s), f"{len(s['logs'])} log(s)")
    add(f"s{si}-par", "All sfincs.inp keys", '<input class="pfilter" placeholder="filter keys / values…" '
        'style="width:100%;max-width:420px;padding:6px 10px;border:1px solid var(--line);border-radius:6px;'
        'background:var(--panel);color:var(--ink);margin:4px 0 6px">'
        + _table(["Key", "Value", "Meaning"], [[_e(k), f'<span class="wrap">{_e(v)}</span>', _e(PARAM_DOC.get(k, FILE_KEYS.get(k, "")))]
                                              for k, v in s["params"].items()]), f"{len(s['params'])} keys", open_=False)
    add(f"s{si}-files", "Files in the model folder", "<p>" + _e(", ".join(s["folder_items"])) + "</p>", f"{len(s['folder_items'])}", open_=False)
    return "".join(out), present


def render_html(cfg) -> str:
    nav, body = [], []
    for i, s in enumerate(cfg["sims"]):
        badge = f'<span class="badge o">{_e(s["summary"]["State"])}</span>'
        if s["summary"].get("SFINCS version"):
            badge = f'<span class="badge">{_e(s["summary"]["SFINCS version"].split(" ")[0])}</span> ' + badge
        if s["warnings"]:
            badge += f' <span class="badge w">{len(s["warnings"])} warning(s)</span>'
        sec = [f'<section id="s{i}"><h2>{_e(s["name"])} {badge}</h2><p class="muted"><code>{_e(s["path"])}</code></p>']
        if s["warnings"]:
            sec.append('<ul class="warns">' + "".join(f"<li>{_e(w)}</li>" for w in s["warnings"]) + "</ul>")
        h, present = _sim_html(s, i)
        sec.append(h + "</section>")
        body.append("".join(sec))
        nav.append(f'<a href="#s{i}"><b>{_e(s["name"])}</b></a>')
        nav += [f'<a class="sub" href="#{b}">{_e(t)}</a>' for b, t in present]
    s0 = cfg["sims"][0]
    sub = f'{len(cfg["sims"])} models' if len(cfg["sims"]) > 1 else " · ".join(
        str(x) for x in (s0["summary"].get("Grid"), s0["summary"].get("Simulation")) if x)
    return page("SFINCS", "sfvue", s0["name"] if len(cfg["sims"]) == 1 else cfg["name"], sub, nav, body, cfg["root"], EXTRA_CSS)


def write_html(cfg, out: Path, open_browser=True):
    return write_page(render_html(cfg), out, open_browser)


# --------------------------------------------------------------------------- #
def main(argv=None, prog=None):
    ap = argparse.ArgumentParser(prog=prog, description="Show the configuration of a SFINCS model.")
    ap.add_argument("model", help="model folder (with sfincs.inp), the sfincs.inp file, or a folder holding several models")
    ap.add_argument("--sim", dest="only", metavar="NAME", help="when several models are found, show only this one (folder name)")
    ap.add_argument("--all", action="store_true", help="terminal: every sfincs.inp key")
    ap.add_argument("--json", metavar="FILE", help="also write the configuration to a JSON file")
    ap.add_argument("--html", nargs="?", const="", metavar="FILE",
                    help="write the configuration as a webpage and open it in the browser, instead of printing it "
                         "(default file: <model>_config.html in the model folder)")
    ap.add_argument("--no-browser", action="store_true", help="with --html, write the page but don't open it")
    a = ap.parse_args(argv)

    cfg = build_config(a.model, a.only)
    if a.html is None:
        show(cfg, a.all)
    else:
        s0 = cfg["sims"][0]
        out = Path(a.html) if a.html else (Path(s0["path"]) / f"{Path(s0['path']).name}_config.html" if len(cfg["sims"]) == 1
                                           else Path(cfg["root"]) / f"{cfg['name']}_config.html")
        write_html(cfg, out, open_browser=not a.no_browser)
    if a.json:
        Path(a.json).write_text(json.dumps(strip_private(cfg), indent=2, default=str), encoding="utf-8")
        print(f"Configuration written to {a.json}")


if __name__ == "__main__":
    main()
