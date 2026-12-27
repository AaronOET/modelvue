"""Bathymetry (or any elevation raster) from a file: GeoTIFF, ESRI ASCII grid, NetCDF or regular XYZ, and its values on another grid."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ._netcdf import open_nc

SUFFIXES = (".tif", ".tiff", ".asc", ".nc", ".xyz", ".txt", ".csv")
Z_NAMES = ("elevation", "z", "depth", "bathymetry", "bathy", "topo", "altitude", "bed_level", "bedlevel", "zb", "dep", "band1")
X_NAMES, Y_NAMES = ("x", "lon", "longitude", "easting"), ("y", "lat", "latitude", "northing")


class RasterError(ValueError):
    pass


class Raster:
    """z[row, col] in metres, positive up; the centre of a cell is at x = c + a col + b row, y = f + d col + e row."""

    def __init__(self, name, z, affine, crs=None):
        self.name, self.crs = name, crs             # crs: what pyproj understands, None when the file does not say
        self.z = np.asarray(z, np.float32)
        self.affine = tuple(float(v) for v in affine)
        a, b, _, d, e, _ = self.affine
        if self.z.ndim != 2 or min(self.z.shape) < 2:
            raise RasterError(f"{name} holds no two-dimensional grid of values")
        if not np.isfinite(self.affine).all() or a * e - b * d == 0:
            raise RasterError(f"{name} has no usable position")
        if not np.isfinite(self.z).any():
            raise RasterError(f"{name} holds no values")

    def pixels(self, x, y):
        a, b, c, d, e, f = self.affine
        x, y, det = np.asarray(x, float) - c, np.asarray(y, float) - f, a * e - b * d
        return (e * x - b * y) / det, (a * y - d * x) / det

    def sample(self, col, row, step=1.0):
        """Values at fractional columns and rows ``step`` cells apart: averaged when they skip cells, else bilinear; NaN outside."""
        z, k = self.z, max(1, int(step))
        ny, nx = z.shape
        inside = (col >= -0.5) & (col <= nx - 0.5) & (row >= -0.5) & (row <= ny - 0.5)
        if not inside.any():
            return np.full(np.shape(col), np.nan, np.float32)
        # only the part asked for, a whole number of blocks
        c0, r0 = (max(0, int(v[inside].min()) - k) // k * k for v in (col, row))
        c1, r1 = min(nx, int(col[inside].max()) + k + 2), min(ny, int(row[inside].max()) + k + 2)
        z = z[r0:r1, c0:c1]
        col, row = col - c0, row - r0
        if k > 1:
            pad = [(0, -n % k) for n in z.shape]
            z = np.pad(z, pad, constant_values=np.nan)
            blocks = z.reshape(z.shape[0] // k, k, z.shape[1] // k, k)
            n = np.isfinite(blocks).sum((1, 3))
            with np.errstate(invalid="ignore", divide="ignore"):
                z = np.where(n > 0, np.nansum(blocks, (1, 3), dtype=np.float64) / n, np.nan)
            col, row = (col + 0.5) / k - 0.5, (row + 0.5) / k - 0.5
        col, row = np.where(inside, col, 0), np.where(inside, row, 0)
        i, j = np.floor(row).astype(int), np.floor(col).astype(int)
        total = weight = 0.0
        for di in (0, 1):
            for dj in (0, 1):
                w = np.abs(1 - di - (row - i)) * np.abs(1 - dj - (col - j))
                v = z[np.clip(i + di, 0, z.shape[0] - 1), np.clip(j + dj, 0, z.shape[1] - 1)]
                ok = np.isfinite(v)
                total, weight = total + np.where(ok, v, 0) * w, weight + ok * w
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(inside & (weight >= 0.5 - 1e-9), total / weight, np.nan).astype(np.float32)


def read_raster(path, epsg=None) -> Raster:
    """epsg: coordinate system of the file, when it does not say so itself (or says it wrongly)."""
    path = Path(path)
    if not path.is_file():
        raise RasterError(f"{path} does not exist" if not path.exists() else f"{path} is not a file")
    kind = path.suffix.lower()
    if kind not in SUFFIXES:
        raise RasterError(f"{path.name}: bathymetry is read from {', '.join(SUFFIXES)} files")
    try:
        r = {".tif": _tiff, ".tiff": _tiff, ".asc": _asc, ".nc": _netcdf}.get(kind, _xyz)(path)
    except RasterError:
        raise
    except (OSError, EOFError, ValueError, KeyError, IndexError, TypeError) as e:
        raise RasterError(f"{path.name} could not be read: {e}") from e
    if epsg:
        r.crs = epsg
    return r


def _prj(path):
    f = path.with_suffix(".prj")
    return f.read_text(errors="replace").strip() or None if f.is_file() else None


def _tiff(path):
    try:
        import tifffile
    except ImportError:
        raise RasterError(f"{path.name}: reading GeoTIFF needs tifffile (pip install tifffile imagecodecs)")
    with tifffile.TiffFile(path) as t:
        page = t.pages[0]
        tag = {k: page.tags[k].value for k in (33550, 33922, 34264, 34735, 42113) if k in page.tags}
        try:
            z = page.asarray()
        except (ValueError, ImportError) as e:                  # a compression that needs imagecodecs
            z = _gdal(path)
            if z is None:
                raise RasterError(f"{path.name} could not be unpacked: {e}. Try pip install imagecodecs") from e
        if z.ndim == 3:
            z = z[0] if page.planarconfig == 2 else z[..., 0]
    z = z.astype(np.float32 if z.dtype.kind == "f" and z.dtype.itemsize <= 4 else np.float64)
    if 42113 in tag:
        try:
            z[np.isclose(z, float(str(tag[42113]).strip("\0 ")), rtol=1e-6)] = np.nan
        except ValueError:
            pass
    z[np.abs(z) > 1e6] = np.nan
    keys = tag.get(34735) or ()
    keys = {keys[i]: keys[i + 3] for i in range(4, len(keys) - 3, 4) if keys[i + 1] == 0}
    if 34264 in tag:
        m = tag[34264]
        a, b, c, d, e, f = m[0], m[1], m[3], m[4], m[5], m[7]
    elif 33550 in tag and 33922 in tag:
        (sx, sy), (i, j, _, x, y) = tag[33550][:2], tag[33922][:5]
        a, b, c, d, e, f = sx, 0, x - i * sx, 0, -sy, y + j * sy
    else:
        a, b, c, d, e, f = _world(path)
        keys[1025] = 2
    if keys.get(1025, 1) != 2:                                  # positions are of cell corners
        c, f = c + (a + b) / 2, f + (d + e) / 2
    code = next((keys[k] for k in (3072, 2048) if 0 < keys.get(k, 0) < 32767), None)
    return Raster(path.name, z, (a, b, c, d, e, f), code or _prj(path))


def _world(path):
    for s in (".tfw", ".tifw", ".wld"):
        f = path.with_suffix(s)
        if f.is_file():
            a, d, b, e, c, y = (float(v) for v in f.read_text().split()[:6])
            return a, b, c, d, e, y
    raise RasterError(f"{path.name} is not a GeoTIFF: it gives no position, and there is no .tfw file beside it")


def _gdal(path):
    try:
        from osgeo import gdal
        gdal.UseExceptions()
        data = gdal.Open(str(path))             # to be kept while its band is read
        return data.GetRasterBand(1).ReadAsArray()
    except (ImportError, RuntimeError, AttributeError):
        return None


def _asc(path):
    head = {}
    with open(path, errors="replace") as f:
        while True:
            at = f.tell()
            words = f.readline().split()
            if len(words) == 2 and words[0][0].isalpha() and words[0].lower() != "nan":
                head[words[0].lower()] = float(words[1])
            else:
                f.seek(at)
                break
        z = np.array(f.read().split(), np.float64)
    try:
        nx, ny = int(head["ncols"]), int(head["nrows"])
        dx, dy = (head["cellsize"],) * 2 if "cellsize" in head else (head["dx"], head["dy"])
        x = head["xllcenter"] if "xllcenter" in head else head["xllcorner"] + dx / 2
        y = head["yllcenter"] if "yllcenter" in head else head["yllcorner"] + dy / 2
    except KeyError as e:
        raise RasterError(f"{path.name} is not an ESRI ASCII grid (no {e.args[0]})")
    if len(z) != nx * ny:
        raise RasterError(f"{path.name} holds {len(z):,} values instead of {nx} x {ny}")
    z[z == head.get("nodata_value", -9999)] = np.nan
    return Raster(path.name, z.reshape(ny, nx), (dx, 0, x, 0, -dy, y + (ny - 1) * dy), _prj(path))


def _axis(v, what, name):
    v = np.asarray(v, float)
    step = (v[-1] - v[0]) / max(len(v) - 1, 1)
    if len(v) < 2 or not step or np.abs(v - (v[0] + step * np.arange(len(v)))).max() > 0.1 * abs(step):
        raise RasterError(f"{name}: the {what} are not evenly spaced")
    return v[0], step


def _netcdf(path):
    with open_nc(path) as nc:
        def find(names, standard):
            one = [k for k, v in nc.vars.items() if len(nc.shape(k)) == 1]
            return (next((k for k in one if str(nc.att(k, "standard_name", "")).lower() in standard), None)
                    or next((k for n in names for k in one if k.lower() == n), None))
        xn, yn = find(X_NAMES, ("projection_x_coordinate", "longitude")), find(Y_NAMES, ("projection_y_coordinate", "latitude"))
        if not xn or not yn:
            raise RasterError(f"{path.name} has no x and y (or lon and lat) coordinates")
        want = [nc.vars[yn]["dims"][0], nc.vars[xn]["dims"][0]]
        grids = [k for k in nc.vars if len(nc.shape(k)) >= 2 and sorted(nc.vars[k]["dims"][-2:], key=str) == sorted(want, key=str)
                 and all(n == 1 for n in nc.shape(k)[:-2])]
        zn = next((k for n in Z_NAMES for k in grids if k.lower() == n), None) or (grids[0] if len(grids) == 1 else None)
        if not zn:
            raise RasterError(f"{path.name}: " + (f"which of {', '.join(grids)} is the bathymetry? Keep one of them, or name it 'elevation'"
                                                  if grids else "no variable on its x and y coordinates"))
        z = np.asarray(nc.read(zn), np.float64).reshape(nc.shape(zn)[-2:])
        if nc.vars[zn]["dims"][-2:] != want:
            z = z.T
        for key in ("_FillValue", "missing_value"):
            fill = nc.att(zn, key)
            if fill is not None:
                z[z == float(np.ravel(fill)[0])] = np.nan
        scale, offset = (float(np.ravel(nc.att(zn, k, v))[0]) for k, v in (("scale_factor", 1), ("add_offset", 0)))
        z = z * scale + offset
        z[np.abs(z) > 1e6] = np.nan
        if str(nc.att(zn, "positive", "")).lower() == "down":
            z = -z
        (x0, dx), (y0, dy) = _axis(nc.read(xn), "x coordinates", path.name), _axis(nc.read(yn), "y coordinates", path.name)
        crs = None
        for k in [str(nc.att(zn, "grid_mapping", "")), "crs", "spatial_ref"]:
            if k in nc.vars:
                crs = crs or nc.att(k, "crs_wkt") or nc.att(k, "spatial_ref") or nc.att(k, "epsg_code") or nc.att(k, "epsg")
        if crs is not None and not isinstance(crs, str):
            crs = int(np.ravel(crs)[0])
        if not crs and (xn.lower() in ("lon", "longitude") or str(nc.att(xn, "units", "")).lower().startswith("degree")):
            crs = 4326
    return Raster(path.name, z, (dx, 0, x0, 0, dy, y0), crs)


def _xyz(path):
    rows = []
    with open(path, errors="replace") as f:
        for line in f:
            try:
                rows.append([float(v) for v in line.replace(",", " ").replace(";", " ").split()[:3]])
            except ValueError:
                if len(rows):
                    raise RasterError(f"{path.name}: not three numbers in '{line.strip()[:40]}'")
    rows = [r for r in rows if len(r) == 3]
    if len(rows) < 4:
        raise RasterError(f"{path.name} does not hold lines of x y z")
    x, y, v = np.array(rows).T
    ux, uy = np.unique(x), np.unique(y)
    if len(ux) * len(uy) > 4 * len(v) + 100:
        raise RasterError(f"{path.name}: the points are not on a regular grid; make a grid of them first (GeoTIFF or .asc)")
    dx, dy = np.diff(ux).min(), np.diff(uy).min()
    nx, ny = int(round((ux[-1] - ux[0]) / dx)) + 1, int(round((uy[-1] - uy[0]) / dy)) + 1
    col, row = (x - ux[0]) / dx, (y - uy[0]) / dy
    if nx * ny > 4 * len(v) + 100 or max(np.abs(col - np.rint(col)).max(), np.abs(row - np.rint(row)).max()) > 0.1:
        raise RasterError(f"{path.name}: the points are not on a regular grid; make a grid of them first (GeoTIFF or .asc)")
    z = np.full((ny, nx), np.nan)
    z[np.rint(row).astype(int), np.rint(col).astype(int)] = np.where((np.abs(v) > 1e6) | (v == -9999), np.nan, v)
    return Raster(path.name, z, (dx, 0, ux[0], 0, dy, uy[0]), _prj(path))
