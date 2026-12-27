"""Still pictures of a scene for the HTML report.  Needs only numpy: no VTK, no display.

Faces are drawn with a depth buffer at twice the final size and then averaged down, so the
size of the picture does not depend on the size of the mesh.
"""
from __future__ import annotations

import numpy as np

SCALE = 2                       # supersampling
CHUNK = 3_000_000               # pixels handled at once
EDGE = np.array([38, 49, 60.0])
ISO = np.array([[-1, 1, 0], [-1, -1, 2], [1, 1, 1]]) / np.sqrt([[2], [6], [3]])   # right, up, to the viewer
LIGHT = np.array([0.45, 0.2, 0.87])      # in ISO axes, off-centre so the sides of a box differ


def _rgb(c):
    return np.array([int(c[k:k + 2], 16) for k in (1, 3, 5)], float)


def _spans(start, count):
    """start[i], start[i]+1 ... (count[i] values) for all i, and the row i of each value."""
    row = np.repeat(np.arange(len(count)), count)
    first = np.cumsum(count) - count
    return start[row] + np.arange(len(row)) - first[row], row


class Canvas:
    def __init__(self, scene, width=900, max_height=640):
        self.flat = scene.flat
        self.axes = np.eye(3) if scene.flat else ISO
        lo, hi = scene.bounds
        box = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
        q = box @ self.axes.T
        a, b = q.min(0), q.max(0)
        span = np.maximum(b - a, 1e-9 * (scene.size or 1.0))
        pad = 12
        self.zoom = min((width - 2 * pad) / span[0], (max_height - 2 * pad) / span[1]) * SCALE
        self.w = max(int(span[0] * self.zoom / SCALE) + 2 * pad, 40) * SCALE
        self.h = max(int(span[1] * self.zoom / SCALE) + 2 * pad, 40) * SCALE
        self.mid = (a + b) / 2
        self.z = np.full(self.w * self.h, -np.inf)
        self.rgb = np.zeros((self.w * self.h, 3))

    def project(self, points):
        q = (points @ self.axes.T - self.mid) * self.zoom
        return np.column_stack([q[:, 0] + self.w / 2, self.h / 2 - q[:, 1], q[:, 2]])

    def _put(self, at, z, rgb):
        """Write pixels, nearest first; rgb is one colour or one per pixel."""
        ok = z > self.z[at]
        at, z = at[ok], z[ok]
        order = np.argsort(z, kind="stable")
        at = at[order]
        self.z[at] = z[order]                   # the last write wins: the nearest
        self.rgb[at] = rgb[ok][order] if rgb.ndim == 2 else rgb

    def faces(self, p, size, nodes, color):
        """p: projected points; polygons as sizes and nodes; color is one for all, or RGB rows."""
        first = np.cumsum(size) - size
        # flat shading, from the area vector of each polygon
        nxt = np.arange(len(nodes)) + 1
        nxt[first + size - 1] = first
        o = np.repeat(p[nodes[first]], size, axis=0)
        normal = np.add.reduceat(np.cross(p[nodes] - o, p[nodes[nxt]] - o), first, axis=0)
        length = np.linalg.norm(normal, axis=1)
        if self.flat:
            shade = np.ones(len(size))
        else:
            shade = 0.5 + 0.5 * np.abs(normal @ LIGHT) / np.where(length == 0, 1, length)
        rgb = np.minimum(shade[:, None] * (_rgb(color) if isinstance(color, str) else color), 255)

        k, face = _spans(np.ones(len(size), np.int64), size - 2)            # triangle fan
        tri = np.stack([nodes[first[face]], nodes[first[face] + k], nodes[first[face] + k + 1]], axis=1)
        self._triangles(p[tri], rgb[face])
        big = np.abs(normal[:, 2]) / 2 > (4 * SCALE) ** 2      # outline only what is large enough to see
        if big.any():
            e = big[np.repeat(np.arange(len(size)), size)]
            self.edges(p[nodes[e]], p[nodes[nxt[e]]])

    def _triangles(self, t, rgb):
        y = t[:, :, 1]
        top = np.clip(np.ceil(y.min(1) - 0.5), 0, self.h).astype(np.int64)
        end = np.clip(np.ceil(y.max(1) - 0.5), 0, self.h).astype(np.int64)
        det = ((t[:, 1, 0] - t[:, 0, 0]) * (t[:, 2, 1] - t[:, 0, 1])
               - (t[:, 2, 0] - t[:, 0, 0]) * (t[:, 1, 1] - t[:, 0, 1]))
        use = np.flatnonzero((end > top) & (np.abs(det) > 1e-9))
        t, rgb, top, end, det = t[use], rgb[use], top[use], end[use], det[use]
        d1, d2 = t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]
        zx = (d1[:, 2] * d2[:, 1] - d2[:, 2] * d1[:, 1]) / det          # depth is a plane over the picture
        zy = (d2[:, 2] * d1[:, 0] - d1[:, 2] * d2[:, 0]) / det
        cost = np.cumsum(np.abs(det) / 2 + (end - top))
        cuts = np.searchsorted(cost, np.arange(CHUNK, cost[-1], CHUNK)) if len(cost) else []
        for part in np.split(np.arange(len(t)), cuts):
            if not len(part):
                continue
            line, i = _spans(top[part], (end - top)[part])              # one row per scan line
            i = part[i]
            yc = line + 0.5
            left, right = np.full(len(i), np.inf), np.full(len(i), -np.inf)
            for a, b in ((0, 1), (1, 2), (2, 0)):
                ya, yb = t[i, a, 1], t[i, b, 1]
                hit = (np.minimum(ya, yb) <= yc) & (yc <= np.maximum(ya, yb)) & (ya != yb)
                with np.errstate(divide="ignore", invalid="ignore"):
                    x = t[i, a, 0] + (yc - ya) / (yb - ya) * (t[i, b, 0] - t[i, a, 0])
                left = np.where(hit, np.minimum(left, x), left)
                right = np.where(hit, np.maximum(right, x), right)
            ok = right >= left
            i, line, yc, left, right = i[ok], line[ok], yc[ok], left[ok], right[ok]
            x0 = np.clip(np.ceil(left - 0.5), 0, self.w).astype(np.int64)
            x1 = np.clip(np.ceil(right - 0.5), 0, self.w).astype(np.int64)
            x, row = _spans(x0, np.maximum(x1 - x0, 0))
            i, line, yc = i[row], line[row], yc[row]
            z = t[i, 0, 2] + zx[i] * (x + 0.5 - t[i, 0, 0]) + zy[i] * (yc - t[i, 0, 1])
            self._put(line * self.w + x, z, rgb[i])

    def _samples(self, a, b):
        """Pixels along the segments a-b: x, y (whole numbers) and depth."""
        n = np.maximum(np.ceil(np.abs(b - a)[:, :2].max(1)), 1).astype(np.int64) + 1
        k, i = _spans(np.zeros(len(n), np.int64), n)
        q = a[i] + (k / (n[i] - 1))[:, None] * (b[i] - a[i])
        x, y = np.floor(q[:, 0]).astype(np.int64), np.floor(q[:, 1]).astype(np.int64)
        ok = (x >= 0) & (x < self.w) & (y >= 0) & (y < self.h)
        return x[ok], y[ok], q[ok, 2]

    def edges(self, a, b):
        """Thin dark lines where they are not hidden, kept until finish()."""
        self.__dict__.setdefault("_edges", []).append((a, b))

    def lines(self, a, b, color, width=3):
        x, y, z = self._samples(a, b)
        self.dots(x, y, z, color, width)

    def dots(self, x, y, z, color, width):
        r = width * SCALE // 2
        for dx in range(-r, r + 1):
            for dy in range(-r, r + 1):
                if dx * dx + dy * dy <= r * r:
                    u, v = x + dx, y + dy
                    ok = (u >= 0) & (u < self.w) & (v >= 0) & (v < self.h)
                    self._put(v[ok] * self.w + u[ok], z[ok] + 4 * SCALE, _rgb(color))

    def finish(self):
        """RGBA bytes with a PNG filter byte before each row, and the size."""
        near = 2.0 * SCALE                      # depth tolerance, in pixels
        for a, b in self.__dict__.pop("_edges", []):
            for s in range(0, len(a), 200_000):
                x, y, z = self._samples(a[s:s + 200_000], b[s:s + 200_000])
                at = y * self.w + x
                at = np.unique(at[(z >= self.z[at] - near) & np.isfinite(self.z[at])])
                self.rgb[at] = 0.35 * self.rgb[at] + 0.65 * EDGE
        w, h = self.w // SCALE, self.h // SCALE
        shown = np.isfinite(self.z).astype(float)

        def small(v):
            return v.reshape(h, SCALE, w, SCALE).sum((1, 3))
        n = small(shown)
        out = np.zeros((h, w, 4))
        for c in range(3):
            out[:, :, c] = small(self.rgb[:, c] * shown) / np.maximum(n, 1)
        out[:, :, 3] = 255 * n / SCALE ** 2
        rows = np.zeros((h, 1 + 4 * w), np.uint8)
        rows[:, 1:] = np.rint(out).astype(np.uint8).reshape(h, -1)
        return rows.tobytes(), w, h


def draw(scene, width=900, max_height=640, colors=None):
    """-> (raw PNG rows, width, height, keys of the parts drawn) of what the scene now shows.

    ``colors``: RGB (0-255) per element, instead of the colours of the parts."""
    canvas = Canvas(scene, width, max_height)
    seen = []
    projected = {}
    for y in scene.layers():
        points = scene.arrays(y.shape, y.source)[0]
        if id(points) not in projected:
            projected[id(points)] = canvas.project(points)
        p = projected[id(points)]
        color = scene.parts[y.key].color
        if y.key not in seen:
            seen.append(y.key)
        if y.shape == "points":
            q = p[y.ids]
            canvas.dots(np.floor(q[:, 0]).astype(np.int64), np.floor(q[:, 1]).astype(np.int64), q[:, 2], color, 6)
            continue
        size, nodes = scene.polygons(y.shape, y.ids, y.source)
        if y.shape == "lines":
            last = np.zeros(len(nodes), bool)
            last[np.cumsum(size) - 1] = True
            a = np.flatnonzero(~last)
            canvas.lines(p[nodes[a]], p[nodes[a + 1]], color)
        else:
            if colors is not None and y.owners is not None:
                color = colors[y.owners]
            ok = size >= 3
            if not ok.all():
                nodes, size = nodes[np.repeat(ok, size)], size[ok]
                color = color if isinstance(color, str) else color[ok]
            if len(size):
                canvas.faces(p, size, nodes, color)
    return (*canvas.finish(), seen)
