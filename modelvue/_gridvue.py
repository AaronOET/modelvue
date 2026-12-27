"""Viewer of horizontal model grids behind d3d4msh, dfm12msh, dfm23msh and sfmsh: scene, terminal, HTML report, window, command line.

The window and the still pictures are those of ansmsh; a tool only brings its reader.
"""
from __future__ import annotations

import argparse
import base64
import datetime as dt
import json
import os
import sys
import zlib
from pathlib import Path

import numpy as np

from ._common import _blk, _e, _table, _two, h1, h2, row, strip_private
from ._dflowfm import RAMP_BED
from ._gridmesh import AREA, ASPECT, BED, ORTHO, SIZE, SMOOTH, SMOOTH_M, SMOOTH_N, MeshError
from ._raster import RasterError, read_raster
from ._relief import MAX_PIXELS, PAL, RELIEF_JS, palette, picture, steps
from ._report import g, legend, page, png_base64, svg_bars, text_table, write_page
from .ansmsh.projects import Item, _natural
from .ansmsh.scenes import CELL_COLORS, FACE_COLORS, REGION_COLORS, Layer, Part, Scene

UNREADABLE = (MeshError, OSError, EOFError, ValueError, KeyError, IndexError)
BEST = {ORTHO: 0, SMOOTH: 1, SMOOTH_M: 1, SMOOTH_N: 1, ASPECT: 1}
BINS = {ORTHO: (0, 0.005, 0.01, 0.02, 0.04, 0.1, 0.2, 0.5), SMOOTH: (1, 1.1, 1.2, 1.5, 2, 3, 5), ASPECT: (1, 1.2, 1.5, 2, 3, 5, 10)}
BINS[SMOOTH_M] = BINS[SMOOTH_N] = BINS[SMOOTH]
SKIP = {"output", "dflowfmoutput", "__pycache__"}


# --------------------------------------------------------------------------- #
class GridScene(Scene):
    """A flat map: cells below, lines and points on top."""

    word = "cell"
    solid_kind = "cells"
    flat = True
    pick_points = True

    def __init__(self, mesh):
        pale = mesh.zone_colors or CELL_COLORS
        cells = [Part(("cells", i), name, kind, int((mesh.cell_zone == i).sum()), pale[i % len(pale)], name)
                 for i, (name, kind) in enumerate(mesh.zones) if mesh.n_cells]
        groups = {"Cells": cells}
        for i, f in enumerate(mesh.features):
            colors = REGION_COLORS if f.group == "Open boundaries" else FACE_COLORS
            groups.setdefault(f.group, []).append(
                Part(("feature", i), f.name or "(no name)", f.type, f.count, f.color or colors[i % len(colors)], f.tip or f.name))
        # the view fits the grid; a land boundary may be much larger
        xy = [mesh.xy[mesh.nodes]] if mesh.n_cells else []
        shown = [f for f in mesh.features if f.group == "1D network" or not mesh.n_cells]
        xy += [v.reshape(-1, 2) for f in shown for v in (f.points, f.segments) if v is not None]
        xy = np.concatenate(xy) if xy else np.zeros((1, 2))
        xy = xy[np.isfinite(xy).all(1)]
        self.bounds = np.r_[xy.min(0), 0.0], np.r_[xy.max(0), 0.0]
        super().__init__(mesh, list(groups.items()))
        for i, f in enumerate(mesh.features):
            self.on[("feature", i)] = f.on
        self.n_solid = len(cells)
        self.metrics = mesh.metrics
        self.unit = mesh.unit
        self.program = mesh.program
        self.title = mesh.title
        self.counts = f"{mesh.n_cells:,} cells, {mesh.n_points:,} nodes" if mesh.n_cells else "1D network only"
        self._arrays = {}

    element_part = property(lambda s: s.mesh.cell_zone)
    centroids = property(lambda s: s.mesh.centroids)

    def prepare(self):
        self.mesh.centroids

    def warning(self):
        w = self.mesh.warnings
        return f"Warning: {w[0]}" + (f"  (and {len(w) - 1} more, see --info)" if len(w) > 1 else "") if w else ""

    def metric_title(self, name):
        unit = {BED: "m", SIZE: "m", AREA: "m²"}.get(name) or self.mesh.units.get(name)
        return f"{name} ({unit})" if unit else name

    def cmap(self, name):
        return "viridis" if name in (BED, SIZE, AREA) or name in self.mesh.units else "viridis_r"

    def worst_range(self, name):
        found = super().worst_range(name)
        if not found or name not in self.mesh.guide:
            return found
        lo, hi = found
        return (self.mesh.guide[name], hi) if hi > self.mesh.guide[name] else (lo, hi)

    def limits(self, name):
        found = super().limits(name)
        if found and name in BEST:                      # start at the best value; nearly perfect grids stay one colour
            return float(BEST[name]), max(found[1], self.mesh.guide.get(name, BEST[name] + 0.2))
        return found

    # ---- drawing -------------------------------------------------------
    def _flat(self, xy, up=0.0):
        return np.column_stack([xy, np.full(len(xy), up)])

    def arrays(self, shape, source=""):
        """The same objects every time: the pictures are projected once per array."""
        if source not in self._arrays:
            m = self.mesh
            if source == "":
                made = self._flat(m.xy), m.offsets, m.nodes
            elif source == "edges":
                made = self.arrays("faces")[0], np.arange(len(m.edges[0]) + 1) * 2, m.edges[0].ravel()
            else:
                f = m.features[int(source[1:])]
                xy = f.points if f.segments is None else f.segments.reshape(-1, 2)
                up = 0.0 if f.points is None else 2e-3 * self.size      # points stay visible on a line
                made = self._flat(xy, up), np.arange(len(xy) // 2 + 1) * 2, np.arange(len(xy))
            self._arrays[source] = made
        return self._arrays[source]

    def layers(self, first=None):
        m, keep = self.mesh, self.kept() if self.mesh.n_cells else None
        ids = np.arange(m.n_cells) if keep is None else np.flatnonzero(keep)
        for i in range(self.n_solid):
            sel = ids[m.cell_zone[ids] == i]
            if len(sel):
                yield Layer(("cells", i), "faces", sel, sel)
        order = sorted(range(len(m.features)), key=lambda i: m.features[i].segments is None)     # points on top
        for i in order:
            f = m.features[i]
            if not self.on[("feature", i)]:
                continue
            at = f.points if f.segments is None else f.segments.mean(1)
            ok = np.isfinite(at).all(1)
            if self.cut:
                axis, pos, above = self.cut
                if axis < 2:
                    ok &= (at[:, axis] >= pos) if above else (at[:, axis] <= pos)
            if ok.any():
                yield Layer(("feature", i), "points" if f.segments is None else "lines", np.flatnonzero(ok), None, f"f{i}")

    def outline(self):
        if self.mesh.n_cells:
            yield Layer((), "lines", np.flatnonzero(self.mesh.edges[1][:, 1] < 0), None, "edges")

    def element(self, e):
        yield Layer((), "faces", np.array([e]), None)

    def describe(self, layer, k, at):
        """(cell or None, text) for a click on item k of a layer."""
        m, (kind, i) = self.mesh, layer.key
        where = "(" + ", ".join(f"{v:.8g}" for v in at[:2]) + ")"
        one = int(layer.ids[k])
        if kind == "feature":
            f = m.features[i]
            label = f.label(one)
            return None, f"{f.name}{': ' + label if label and label != f.name else ''}  ({f.type})   at {where}"
        text = f"{m.zones[i][0]}, {m.cell_name(one)}   at {where}"
        for name in self.metrics:
            text += f"   {self.metric_title(name)[0].lower()}{self.metric_title(name)[1:]} {m.metric(name)[one]:.4g}"
        return one, text


# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #
def _bins(q):
    e = q["edges"]
    return [(f"{g(a)} - {g(b)}" if b is not None else f"above {g(a)}", n) for a, b, n in zip(e, [*e[1:], None], q["histogram"])]


def describe_mesh(mesh, scene) -> dict:
    lo, hi = (v[:2].tolist() for v in scene.bounds)
    quality = []
    for name in mesh.metrics:
        v = mesh.metric(name)
        v = v[np.isfinite(v)]
        if not len(v):
            continue
        q = {"name": scene.metric_title(name), "min": float(v.min()), "mean": float(v.mean()), "max": float(v.max()), "best": BEST.get(name)}
        if name in mesh.guide:
            q["advised"] = mesh.guide[name]
            q["above"] = int((v > mesh.guide[name]).sum())
        if name in BINS:
            q["edges"] = list(BINS[name])
            q["histogram"] = np.histogram(v, [*BINS[name][:-1], BINS[name][-1], np.inf])[0].tolist()
        quality.append(q)
    warnings = list(mesh.warnings)
    if mesh.n_cells and (mesh.metric(AREA) <= 0).any():
        warnings.append(f"{int((mesh.metric(AREA) <= 0).sum()):,} cells have no area")
    return {"program": mesh.program, "title": mesh.title, "nodes": mesh.n_points, "elements": mesh.n_cells,
            "edges": len(mesh.edges[0]) if mesh.n_cells else 0, "shapes": mesh.shape_counts(), "unit": mesh.unit,
            "bounds": {"min": lo, "max": hi}, "size": [b - a for a, b in zip(lo, hi)],
            "facts": {k: v for k, v in mesh.facts if v}, "bed_source": mesh.bed_source if mesh.bed is not None else "",
            "layers": dict(mesh.layers),
            "parts": [{"group": t, "name": p.name, "type": p.type, "count": p.count} for t, parts in scene.groups for p in parts],
            "quality": quality, "warnings": warnings}


def _size(c):
    return " x ".join(g(v, 6) for v in c["size"]) + f" {c['unit']}"


def _shapes(c):
    return ", ".join(f"{v:,} {k}{'' if v == 1 else 's'}" for k, v in c["shapes"].items())


def _quality_rows(c):
    return [[q["name"], g(q["min"]), g(q["mean"]), g(q["max"]), g(q["best"]), f"<= {g(q['advised'])}" if "advised" in q else "",
             f"{q['above']:,}" if "above" in q else ""] for q in c["quality"]]


def _quality_head(c):
    """Without the columns about best and advised values when nothing has them."""
    head = ["Per cell", "Min", "Mean", "Max", "Best", "Advised", "Cells above"]
    return head if any(q["best"] is not None or "advised" in q for q in c["quality"]) else head[:4]


CSS = """
figure.mesh{margin:8px 0 18px} figure.mesh img{max-width:100%;height:auto;display:block;background:#fff;border:1px solid var(--line);border-radius:6px}
figure.mesh figcaption{color:var(--muted);font-size:12px;margin-bottom:4px}
.scale{display:flex;align-items:center;gap:8px;font-size:12px;margin:-8px 0 14px} .scale i{display:block;width:240px;height:12px;border-radius:3px}
"""

# pictures one can zoom (wheel, buttons, double click, pinch) and drag about; the grid is drawn again in the
# browser for each view, from its cells, lines and points carried in the page, so it stays sharp at any zoom
FIX = 256                       # positions are sent in 1/256 of a picture pixel
ZOOM_CSS = """
.zoom{position:relative;overflow:hidden;max-width:100%;background:#fff;border:1px solid var(--line);border-radius:6px;
  cursor:grab;touch-action:none;user-select:none}
.zoom.drag{cursor:grabbing} .zoom:fullscreen{max-width:none;width:100vw!important;height:100vh;aspect-ratio:auto;border:0;border-radius:0}
figure.mesh .zoom img{position:absolute;left:0;top:0;width:100%;height:100%;max-width:none;border:0;border-radius:0;transform-origin:0 0}
.zoom canvas{position:absolute;left:0;top:0;width:100%;height:100%;transform-origin:0 0;display:none}
.zbar{position:absolute;top:6px;right:6px;display:flex;gap:3px;opacity:.55;transition:opacity .15s;z-index:2}
.zoom:hover .zbar,.zoom:focus-within .zbar{opacity:1}
.zbar button{width:26px;height:26px;padding:0;font:600 14px/24px system-ui,sans-serif;color:#222;background:#fffe;border:1px solid #bbb;
  border-radius:4px;cursor:pointer} .zbar button:hover{background:#eef3ff}
.zbar span{align-self:center;min-width:42px;padding:0 4px;font:11px system-ui,sans-serif;color:#333;background:#fffd;border-radius:3px;text-align:center}
.zhint{position:absolute;inset:0;display:flex;align-items:center;justify-content:center;background:#0008;color:#fff;font-size:15px;
  opacity:0;pointer-events:none;transition:opacity .25s;z-index:3} .zhint.on{opacity:1}
.zmap,.zosm{position:absolute;bottom:0;z-index:2;font:11px/20px system-ui,sans-serif;color:#222;background:#fffd;padding:1px 8px;cursor:default}
.zmap{left:0;display:flex;gap:10px;align-items:center;border-radius:0 4px 0 0} .zmap label{display:flex;gap:4px;align-items:center;cursor:pointer}
.zmap input{margin:0} .zmap select{font:inherit;color:inherit;background:#fff;border:1px solid #bbb;border-radius:3px;padding:0}
.zosm i{display:inline-block;width:140px;height:9px;margin:0 5px;vertical-align:-1px;border:1px solid #999} .zmap input[type=range]{width:80px} .zosm{right:0;border-radius:4px 0 0 0} .zosm a{color:#0645ad}
"""
MAP_HTML = ('<div class="zmap zui"><label>Map <select title="Map below the cells">@@CHOICE@@</select></label>@@RELIEF@@'
            '<label>Cells <input type="range" min="0" max="100" value="70" title="Opacity of the cells"></label></div>'
            '@@SCALE@@<div class="zosm zui street" style="display:none"><span></span><a href="https://openfreemap.org" target="_blank" rel="noopener">OpenFreeMap</a> '
            '&copy; <a href="https://www.openmaptiles.org/" target="_blank" rel="noopener">OpenMapTiles</a> Data from '
            '<a href="https://www.openstreetmap.org/copyright" target="_blank" rel="noopener">OpenStreetMap</a></div>')
# tile.openstreetmap.org refuses pages opened from disk (they send no Referer); OpenFreeMap serves the same data without that rule
MAP_STYLE = "https://tiles.openfreemap.org/styles/bright"
MAP_LIB = "https://unpkg.com/maplibre-gl@5.24.2/dist/maplibre-gl.js"
MAP_SRI = "sha384-X6kbdejl82fAIaiA17OIV7LfhWyT6rQvwuUjE6h1+vcrMM+DMjVkzy6lgHDrNksF"
ZOOM_JS = """<script>
(()=>{
const FIX=@@FIX@@, MAX=200, geo={};
const bytes=b=>{const t=atob(b),a=new Uint8Array(t.length);for(let i=0;i<t.length;i++)a[i]=t.charCodeAt(i);return a;};
const inflate=b=>new Response(new Blob([bytes(b)]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
const ints=async(b,step)=>{const a=new Int32Array(await inflate(b));if(step)for(let i=step;i<a.length;i++)a[i]+=a[i-step];return a;};
const load=id=>geo[id]||(geo[id]=(async()=>{        // cells, lines and points of one grid, shared by its pictures
  const d=JSON.parse(document.getElementById(id).textContent);
  d.pts=await Promise.all(d.pts.map(p=>ints(p,2)));
  for(const L of d.layers){L.nodes=await ints(L.nodes,1);if(L.own)L.own=await ints(L.own,1);
    if(L.size){const n=await ints(L.size,0),o=new Int32Array(n.length+1);for(let i=0;i<n.length;i++)o[i+1]=o[i]+n[i];L.off=o;}}
  if(d.deep)await deepen(d.deep);
  d.vals=d.vals.map(v=>({b:v}));
  return d;})());
const values=async(d,i)=>{if(i<0)return null;const v=d.vals[i];if(!v.a)v.a=new Uint8Array(await inflate(v.b));return v.a;};

// OpenStreetMap below the cells, drawn by one hidden MapLibre map for all pictures.  d.osm holds polynomials between picture
// pixels and Web Mercator, so that the map can be laid under the grid in the coordinates of the model.
const MAP={base:'@@BASE@@',cells:.7,bad:false,relief:true},boxes=[];
const poly=(c,u,v)=>{let t=0,k=0;for(let i=0;i<=3;i++)for(let j=0;i+j<=3;j++)t+=c[k++]*u**i*v**j;return t;};
let map=null,busy=null,guard=0;const queue=[];
const fail=()=>{MAP.bad=true;queue.length=0;busy=null;boxes.forEach(b=>b.note());};
const library=()=>new Promise((ok,no)=>{const e=document.createElement('script');e.src='@@LIB@@';e.integrity='@@SRI@@';e.crossOrigin='anonymous';
  e.onload=ok;e.onerror=no;document.head.append(e);});
let start=null;const ready=()=>start||(start=library().then(()=>new Promise((ok,no)=>{
  const at=document.createElement('div');at.style.cssText='position:fixed;left:-20000px;top:0;width:400px;height:300px';document.body.append(at);
  map=new maplibregl.Map({container:at,style:'@@STYLE@@',interactive:false,attributionControl:false,fadeDuration:0,maxZoom:24,
    pixelRatio:window.devicePixelRatio||1,trackResize:false});
  map.once('load',ok);map.on('error',e=>{if(!map.isStyleLoaded())no(e.error);else console.warn('modelvue map:',e.error);});
  map.on('render',()=>{if(busy)busy.put();});map.on('idle',()=>{if(busy)next();});})));
const next=()=>{clearTimeout(guard);busy=queue.pop()||null;if(busy){guard=setTimeout(next,15000);busy.aim();map.triggerRepaint();}};
const ask=job=>{for(let i=queue.length;i--;)if(queue[i].box===job.box)queue.splice(i,1);               // the newest view goes first
  queue.push(job);ready().then(()=>{if(!busy||busy.box===job.box)next();}).catch(e=>{console.warn('modelvue map:',e);fail();});};
// Map of one view.  aim: turn and size the hidden map to cover it; put: copy it to the picture in patches, each at its place in the model
// Bathymetry of the user, a picture in the page: d.deep.box is its place in picture pixels
@@RELIEF@@
async function deepen(q){q.map=makeRelief(q,new Uint16Array(await inflate(q.data)));q.data=null;}
function deepDraw(cv,q,W,H,s,x,y,v){const r=window.devicePixelRatio||1,k=s*v.fit*r,b=q.box;
  cv.width=Math.max(1,Math.round(W*r));cv.height=Math.max(1,Math.round(H*r));
  drawRelief(q.map,cv,(x+s*v.ox)*r+k*b[0],(y+s*v.oy)*r+k*b[1],k*(b[2]-b[0])/q.w,k*(b[3]-b[1])/q.h,MAP.relief);}
function mapJob(box,cv,o,W,H,s,x,y,v,pw,ph,fresh,placed){
  const r=window.devicePixelRatio||1;
  const world=(X,Y)=>{const a=(((X-x)/s-v.ox)/v.fit)/pw-.5,b=(((Y-y)/s-v.oy)/v.fit)/ph-.5;return[o.c[0]+o.r*poly(o.to[0],a,b),o.c[1]+o.r*poly(o.to[1],a,b)];};
  const place=(X,Y)=>{const a=(X-o.c[0])/o.r,b=(Y-o.c[1])/o.r;
    return[(x+s*(v.ox+v.fit*pw*(poly(o.from[0],a,b)+.5)))*r,(y+s*(v.oy+v.fit*ph*(poly(o.from[1],a,b)+.5)))*r];};
  const c=world(W/2,H/2),e=world(W/2+1,H/2),f=world(W/2,H/2+1),ex=e[0]-c[0],ey=e[1]-c[1],fx=f[0]-c[0],fy=f[1]-c[1];
  const th=Math.atan2(ey,ex),co=Math.cos(th),si=Math.sin(th),zoom=Math.max(0,Math.min(24,Math.log2(1/Math.sqrt(Math.abs(ex*fy-ey*fx))/512))),S=512*2**zoom;
  let w=0,h=0;for(let i=0;i<=4;i++)for(let j=0;j<=4;j++){const q=world(W*i/4,H*j/4),a=(q[0]-c[0])*S,b=(q[1]-c[1])*S;
    w=Math.max(w,Math.abs(a*co+b*si));h=Math.max(h,Math.abs(b*co-a*si));}
  w=2*Math.ceil(w+2);h=2*Math.ceil(h+2);
  return{box,aim(){const at=map.getContainer();at.style.width=w+'px';at.style.height=h+'px';map.resize();
      map.jumpTo({center:[c[0]*360-180,Math.atan(Math.sinh(Math.PI*(1-2*c[1])))*180/Math.PI],zoom,bearing:th*180/Math.PI});},
    put(){if(!fresh())return;const src=map.getCanvas(),kx=src.width/w,ky=src.height/h,N=8,cw=Math.max(1,Math.round(W*r)),ch=Math.max(1,Math.round(H*r));
      cv.width=cw;cv.height=ch;const g=cv.getContext('2d');
      const at=(i,j)=>{const a=(i/N-.5)*w,b=(j/N-.5)*h;return place(c[0]+(a*co-b*si)/S,c[1]+(a*si+b*co)/S);};
      const dw=src.width/N,dh=src.height/N;
      for(let i=0;i<N;i++)for(let j=0;j<N;j++){const a=at(i,j),b=at(i+1,j),d=at(i,j+1);
        g.setTransform((b[0]-a[0])/dw,(b[1]-a[1])/dw,(d[0]-a[0])/dh,(d[1]-a[1])/dh,a[0],a[1]);
        const mx=i<N-1?1:0,my=j<N-1?1:0;g.drawImage(src,i*dw,j*dh,dw+mx,dh+my,0,0,dw+mx,dh+my);}           // a pixel of overlap: no seams
      placed();}};
}

const rgba=h=>(255<<24|parseInt(h.slice(5,7),16)<<16|parseInt(h.slice(3,5),16)<<8|parseInt(h.slice(1,3),16))>>>0;
// Draw the view; a picture pixel p is shown at x + s * (ox + fit * p).  Cells are filled pixel by pixel: canvas paths
// take minutes for 200,000 of them.
function paint(cv,d,vals,W,H,s,x,y,v,see){        // see: opacity of the cells over a map, or 0 without a map
  const r=window.devicePixelRatio||1,cw=Math.max(1,Math.round(W*r)),ch=Math.max(1,Math.round(H*r));
  if(cv.width!==cw||cv.height!==ch){cv.width=cw;cv.height=ch;}
  const c=cv.getContext('2d'),im=c.createImageData(cw,ch),px=new Uint32Array(im.data.buffer).fill(see?0:0xffffffff),line=new Uint8Array(cw*ch);
  const k=s*v.fit/FIX*r,bx=(x+s*v.ox)*r,by=(y+s*v.oy)*r,big=36*r*r;
  const P=d.pts.map(p=>{const q=new Float32Array(p.length);for(let i=0;i<p.length;i+=2){q[i]=bx+k*p[i];q[i+1]=by+k*p[i+1];}return q;});
  const mark=(ax,ay,ex,ey)=>{let t0=0,t1=1;const dx=ex-ax,dy=ey-ay;         // an outline, cut to the view
    for(const[p,q]of[[-dx,ax],[dx,cw-1-ax],[-dy,ay],[dy,ch-1-ay]]){if(p===0){if(q<0)return;}
      else{const t=q/p;if(p<0){if(t>t0)t0=t;}else if(t<t1)t1=t;}}
    if(t0>t1)return;
    const m=Math.max(1,Math.ceil(Math.max(Math.abs(dx),Math.abs(dy))*(t1-t0)));
    for(let i=0;i<=m;i++){const t=t0+(t1-t0)*i/m;line[Math.max(0,Math.floor(ay+t*dy))*cw+Math.max(0,Math.floor(ax+t*dx))]=1;}};
  const pal=d.rgba||(d.rgba=d.pal.map(rgba)),veil=see?Math.round(255*see):255,thin=h=>(h&0xffffff|veil<<24)>>>0;
  for(const L of d.layers){if(L.s!=='faces')continue;
    const q=P[L.p],n=L.nodes,off=L.off,own=vals&&L.own,one=rgba(L.c);
    for(let f=0;f<off.length-1;f++){const a=off[f],b=off[f+1];let x0=1e30,x1=-1e30,y0=1e30,y1=-1e30;
      for(let j=a;j<b;j++){const u=q[2*n[j]],w=q[2*n[j]+1];if(u<x0)x0=u;if(u>x1)x1=u;if(w<y0)y0=w;if(w>y1)y1=w;}
      if(x1<0||y1<0||x0>cw||y0>ch)continue;
      const col=thin(own?pal[vals[own[f]]]:one),e=(x1-x0)*(y1-y0)>big;
      const top=Math.max(0,Math.ceil(y0-.5)),end=Math.min(ch,Math.ceil(y1-.5));
      for(let row=top;row<end;row++){const yc=row+.5;let l=1e30,g=-1e30;
        for(let j=a;j<b;j++){const i=2*n[j],m=2*n[j+1<b?j+1:a],ya=q[i+1],yb=q[m+1];
          if(ya===yb||(ya<yc)===(yb<yc))continue;
          const u=q[i]+(yc-ya)/(yb-ya)*(q[m]-q[i]);if(u<l)l=u;if(u>g)g=u;}
        const i0=Math.max(0,Math.ceil(l-.5)),i1=Math.min(cw,Math.ceil(g-.5));
        if(i1>i0)px.fill(col,row*cw+i0,row*cw+i1);}
      if(e)for(let j=a;j<b;j++){const i=2*n[j],m=2*n[j+1<b?j+1:a];mark(q[i],q[i+1],q[m],q[m+1]);}}}
  for(let i=0,o=im.data;i<line.length;i++)if(line[i]){o[4*i]=.35*o[4*i]+24.7;o[4*i+1]=.35*o[4*i+1]+31.9;o[4*i+2]=.35*o[4*i+2]+39;o[4*i+3]=.35*o[4*i+3]+165.75;}
  c.putImageData(im,0,0);
  for(const L of d.layers){if(L.s==='faces')continue;
    const q=P[L.p],n=L.nodes,off=L.off,R=(L.s==='lines'?1.5:3)*r;let t=new Path2D(),m=0;
    c.fillStyle=c.strokeStyle=L.c;c.lineWidth=2*R;c.lineCap=c.lineJoin='round';
    const put=()=>{if(L.s==='lines')c.stroke(t);else c.fill(t);t=new Path2D();m=0;};
    if(L.s==='lines')for(let f=0;f<off.length-1;f++)for(let j=off[f];j<off[f+1]-1;j++){
      const i=2*n[j],e=2*n[j+1],u=q[i],w=q[i+1],g=q[e],h=q[e+1];
      if(Math.max(u,g)<-R||Math.max(w,h)<-R||Math.min(u,g)>cw+R||Math.min(w,h)>ch+R)continue;
      t.moveTo(u,w);t.lineTo(g,h);if(++m===300)put();}
    else for(const i of n){const u=q[2*i],w=q[2*i+1];if(u<-R||w<-R||u>cw+R||w>ch+R)continue;
      t.moveTo(u+R,w);t.arc(u,w,R,0,2*Math.PI);if(++m===300)put();}
    put();}
}

document.querySelectorAll('.zoom').forEach(box=>{
  const img=box.querySelector('img'),cv=box.querySelector('canvas.cells'),mv=box.querySelector('canvas.map'),lab=box.querySelector('.zbar span'),hint=box.querySelector('.zhint');
  const pw=+img.getAttribute('width'),ph=+img.getAttribute('height');
  let s=1,x=0,y=0,drag=null,timer,later,d=null,vals=null,done=null,shown=null;const pts=new Map();
  const view=()=>{const W=box.clientWidth,H=box.clientHeight,fit=Math.min(W/pw,H/ph);return{W,H,fit,ox:(W-pw*fit)/2,oy:(H-ph*fit)/2};};
  // this picture's map: the choice made, or the streets where it has no bathymetry
  const base=()=>!d||MAP.base==='none'?'':MAP.base==='bathymetry'&&d.deep?'bathymetry':d.osm?'streets':'';
  const osm=()=>base()==='streets';
  const tiles=()=>{const v=view();if(!done||!v.W||!osm())return;note();if(MAP.bad)return;const now=done;
    ask(mapJob(box,mv,d.osm,v.W,v.H,now.s,now.x,now.y,v,pw,ph,()=>done===now&&osm(),()=>{shown=now;const k=s/now.s;mv.style.transform=`translate(${x-k*now.x}px,${y-k*now.y}px) scale(${k})`;}));};
  const note=()=>{box.querySelectorAll('.zosm span').forEach(e=>e.textContent=MAP.bad?'The map could not be loaded. ':'');};
  const draw=()=>{const v=view();if(!d||!v.W)return;const m=base();
    mv.style.display=m?'block':'none';img.style.visibility=m?'hidden':'';
    box.querySelectorAll('.zosm').forEach(e=>e.style.display=m&&e.classList.contains(m==='streets'?'street':'deep')?'':'none');
    const pick=box.querySelector('.zmap select');if(pick)pick.value=m||'none';
    box.querySelectorAll('.zmap .relief').forEach(e=>e.style.display=m==='bathymetry'?'':'none');
    if(!m&&s*v.fit*(window.devicePixelRatio||1)<1.05){done=null;cv.style.display='none';return;}       // the picture itself is sharp enough
    paint(cv,d,vals,v.W,v.H,s,x,y,v,m?MAP.cells:0);done={s,x,y};cv.style.transform='';cv.style.display='block';
    if(m==='bathymetry'){deepDraw(mv,d.deep,v.W,v.H,s,x,y,v);mv.style.transform='';shown=done;}else if(m)tiles();};
  boxes.push({draw,note});
  const show=()=>{const v=view();if(!v.W)return;
    s=Math.min(MAX,Math.max(1,s));x=Math.min(0,Math.max(v.W-v.W*s,x));y=Math.min(0,Math.max(v.H-v.H*s,y));
    Object.assign(img.style,{left:v.ox+'px',top:v.oy+'px',width:pw*v.fit+'px',height:ph*v.fit+'px',
      transform:`translate(${x+(s-1)*v.ox}px,${y+(s-1)*v.oy}px) scale(${s})`});
    lab.textContent=Math.round(s*100)+'%';
    if(!d)return;
    if(done){const k=s/done.s;cv.style.transform=`translate(${x-k*done.x}px,${y-k*done.y}px) scale(${k})`;}
    if(shown){const k=s/shown.s;mv.style.transform=`translate(${x-k*shown.x}px,${y-k*shown.y}px) scale(${k})`;}   // the last drawing, until drawn again
    clearTimeout(later);later=setTimeout(draw,120);};
  const at=(f,cx,cy)=>{const r=box.getBoundingClientRect(),px=cx-r.left,py=cy-r.top,n=Math.min(MAX,Math.max(1,s*f));
    x=px-(px-x)*n/s;y=py-(py-y)*n/s;s=n;show();};
  const mid=()=>{const r=box.getBoundingClientRect();return[r.left+r.width/2,r.top+r.height/2];};
  box.addEventListener('wheel',e=>{
    if(!(e.ctrlKey||e.metaKey||s>1)){hint.classList.add('on');clearTimeout(timer);timer=setTimeout(()=>hint.classList.remove('on'),900);return;}
    e.preventDefault();at(Math.exp(-e.deltaY*(e.deltaMode?0.05:0.0015)),e.clientX,e.clientY);},{passive:false});
  box.addEventListener('dblclick',e=>{if(e.target.closest('.zui'))return;at(e.shiftKey?0.5:2,e.clientX,e.clientY);});
  box.addEventListener('pointerdown',e=>{if(e.target.closest('.zui'))return;box.setPointerCapture(e.pointerId);
    pts.set(e.pointerId,[e.clientX,e.clientY]);drag=[e.clientX,e.clientY];box.classList.add('drag');});
  box.addEventListener('pointermove',e=>{if(!pts.has(e.pointerId))return;
    if(pts.size===2){const[a,b]=[...pts.values()],d0=Math.hypot(a[0]-b[0],a[1]-b[1]);pts.set(e.pointerId,[e.clientX,e.clientY]);
      const[c,q]=[...pts.values()],d1=Math.hypot(c[0]-q[0],c[1]-q[1]);if(d0>0)at(d1/d0,(c[0]+q[0])/2,(c[1]+q[1])/2);return;}
    pts.set(e.pointerId,[e.clientX,e.clientY]);x+=e.clientX-drag[0];y+=e.clientY-drag[1];drag=[e.clientX,e.clientY];show();});
  const up=e=>{pts.delete(e.pointerId);const p=[...pts.values()][0];drag=p?[...p]:null;if(!pts.size)box.classList.remove('drag');};
  box.addEventListener('pointerup',up);box.addEventListener('pointercancel',up);
  box.querySelectorAll('.zbar button').forEach(b=>b.addEventListener('click',()=>{const k=b.dataset.z;
    if(k==='in')at(1.6,...mid());else if(k==='out')at(1/1.6,...mid());else if(k==='fit'){s=1;x=y=0;show();}
    else if(document.fullscreenElement)document.exitFullscreen();else box.requestFullscreen&&box.requestFullscreen();}));
  box.querySelectorAll('.zmap input,.zmap select').forEach(e=>e.addEventListener('input',()=>{           // one setting for all pictures
    if(e.tagName==='SELECT')MAP.base=e.value;else if(e.type==='checkbox')MAP.relief=e.checked;else MAP.cells=Math.max(.01,+e.value/100);
    document.querySelectorAll('.zmap input').forEach(o=>{if(o.type==='checkbox'){o.checked=MAP.relief;return;}o.value=Math.round(100*MAP.cells);o.disabled=MAP.base==='none';});
    boxes.forEach(b=>b.draw());}));
  box.addEventListener('fullscreenchange',()=>{s=1;x=y=0;show();});
  new ResizeObserver(show).observe(box);
  if(box.dataset.g&&window.DecompressionStream)       // otherwise the picture is only enlarged
    new IntersectionObserver((es,o)=>{if(!es.some(e=>e.isIntersecting))return;o.disconnect();
      load(box.dataset.g).then(async g=>{vals=await values(g,+box.dataset.v);d=g;show();}).catch(e=>console.warn('modelvue zoom:',e));},
      {rootMargin:'300px'}).observe(box);
  show();});
})();
</script>""".replace("@@FIX@@", str(FIX)).replace("@@RELIEF@@", RELIEF_JS).replace("@@LIB@@", MAP_LIB).replace("@@SRI@@", MAP_SRI).replace("@@STYLE@@", MAP_STYLE)


def _ints(a, step=0):
    """Whole numbers, as differences ``step`` apart when step > 0, packed for the page: base64 of zlib of int32."""
    a = np.asarray(a, np.int64)
    if step and len(a) > step:
        a = np.concatenate([a[:step], a[step:] - a[:-step]])
    return base64.b64encode(zlib.compress(a.astype("<i4").tobytes(), 6)).decode("ascii")


def _bytes(a):
    return base64.b64encode(zlib.compress(np.asarray(a, np.uint8).tobytes(), 6)).decode("ascii")


def _epsg(mesh):
    try:
        return int(float(getattr(mesh, "epsg", None) or 0)) or (4326 if getattr(mesh, "spherical", False) else 0)
    except ValueError:
        return 0


def osm_fit(mesh, mid, z, w, h):
    """-> (what the page needs to lay OpenStreetMap under a w x h picture, or None; why not).

    x = mid + (p - w / 2) / z is the model position of a picture pixel.  The projection is sent as cubic polynomials both
    ways between the picture and Web Mercator (the world being 0..1): exact to far below a pixel for a model area."""
    epsg = _epsg(mesh)
    if not epsg:
        return None, "the model gives no EPSG code"
    try:
        from pyproj import Transformer
        from pyproj.exceptions import ProjError
    except ImportError:
        return None, "it needs pyproj (pip install pyproj)"
    a, b = (v.ravel() for v in np.meshgrid(np.linspace(-1.5, 1.5, 31), np.linspace(-1.5, 1.5, 31)))     # with room for a full screen
    try:
        x, y = Transformer.from_crs(epsg, 3857, always_xy=True).transform(mid[0] + a * w / z, mid[1] - b * h / z)
    except ProjError as e:
        return None, f"EPSG:{epsg} cannot be converted ({e})"
    size = 2 * np.pi * 6378137.0
    x, y = np.asarray(x) / size + 0.5, 0.5 - np.asarray(y) / size
    ok = np.isfinite(x) & np.isfinite(y)
    seen = ok & (np.abs(a) <= 0.5) & (np.abs(b) <= 0.5)
    if ok.sum() < 100 or not seen.any():
        return None, f"the grid lies outside the area of EPSG:{epsg}"
    c = [float(x[seen].mean()), float(y[seen].mean())]
    r = float(max(np.ptp(x[seen]), np.ptp(y[seen]))) or 1.0
    u, v = (x - c[0]) / r, (y - c[1]) / r

    def cubic(p, q):
        return np.column_stack([p ** i * q ** j for i in range(4) for j in range(4 - i)])
    to = np.linalg.lstsq(cubic(a[ok], b[ok]), np.column_stack([u, v])[ok], rcond=None)[0]
    back = np.linalg.lstsq(cubic(u[ok], v[ok]), np.column_stack([a, b])[ok], rcond=None)[0]
    off = np.abs(cubic(u[seen], v[seen]) @ back - np.column_stack([a, b])[seen]) * (w, h)
    if off.max() > 1:
        return None, "the grid covers too large a part of the world"
    return {"c": c, "r": r, "to": to.T.tolist(), "from": back.T.tolist()}, ""


def bathymetry_image(raster, mesh, lo, hi, room=1.0, most=MAX_PIXELS):
    """-> (the part of a Raster on and around the model area lo..hi, as colour numbers from the top row down, or None; why not).

    These are the cells of the file itself when it is in the coordinates of the model and not larger than ``most`` cells in all;
    otherwise it is resampled to those coordinates, as fine as the file allows.
    room: how much more than the area in the shape of a wide or high screen is wanted."""
    epsg, crs = _epsg(mesh), raster.crs
    turn = None
    if crs and epsg and str(crs) != str(epsg):
        try:
            from pyproj import CRS, Transformer
            from pyproj.exceptions import ProjError
        except ImportError:
            return None, "converting its coordinates needs pyproj (pip install pyproj)"
        try:
            if not CRS.from_user_input(crs).equals(CRS.from_epsg(epsg), ignore_axis_order=True):
                turn = Transformer.from_crs(epsg, crs, always_xy=True)
        except ProjError as e:
            return None, f"its coordinates cannot be converted ({e})"

    def pixels(ax, ay):
        x, y = np.meshgrid(ax, ay)
        if turn:
            x, y = turn.transform(x, y)
        col, row = raster.pixels(x, y)
        ok = np.isfinite(col) & np.isfinite(row)
        return np.where(ok, col, -9e9), np.where(ok, row, -9e9)
    lo, hi = np.asarray(lo, float)[:2], np.asarray(hi, float)[:2]
    (mx, my), (w, h) = (lo + hi) / 2, np.maximum(hi - lo, 1e-9 * max(*(hi - lo), 1e-9))
    wide, tall = room * max(w, 2.0 * h), room * max(h, w / 1.5)
    ax, ay = np.linspace(mx - wide / 2, mx + wide / 2, 401), np.linspace(my + tall / 2, my - tall / 2, 401)
    col, row = pixels(ax, ay)
    ny, nx = raster.z.shape
    seen = (col >= -0.5) & (col <= nx - 0.5) & (row >= -0.5) & (row <= ny - 0.5)
    if not seen[np.ix_((ay >= lo[1]) & (ay <= hi[1]), (ax >= lo[0]) & (ax <= hi[0]))].any():
        return None, "it does not cover the grid" + ("" if crs else "; the file does not give its coordinate system, "
                                                     "so that of the model was assumed (--bathy-epsg sets it)")
    i, j = np.flatnonzero(seen.any(1)), np.flatnonzero(seen.any(0))
    y1, y0, x0, x1 = ay[max(i[0] - 1, 0)], ay[min(i[-1] + 1, 400)], ax[max(j[0] - 1, 0)], ax[min(j[-1] + 1, 400)]
    a, b, c, d, e, f = raster.affine
    if turn is None and b == d == 0:                                        # its own cells, if they are not too many
        i, j = (np.sort(np.rint(v).astype(int)) for v in raster.pixels(np.array([x0, x1]), np.array([y0, y1])))
        i, j = np.clip(i + (0, 1), 0, raster.z.shape[1]), np.clip(j + (0, 1), 0, raster.z.shape[0])
        v = raster.z[j[0]:j[1], i[0]:i[1]][::1 if e < 0 else -1, ::1 if a > 0 else -1]
        if min(v.shape) > 1 and v.size <= most:
            x0, x1 = sorted(c + a * (i - 0.5))
            y0, y1 = sorted(f + e * (j - 0.5))
            return _bathymetry(raster.name, mesh, v, x0, y0, x1, y1)
    side, pair = max(x1 - x0, y1 - y0), seen[:, 1:] & seen[:, :-1]
    n = 1                                                                   # cells of the file along the long side
    if pair.any():
        n += int(np.hypot(*(np.diff(v, axis=1)[pair].mean() for v in (col, row))) / (ax[1] - ax[0]) * side)
    t = max(side / max(300, n), np.sqrt((x1 - x0) * (y1 - y0) / most))
    nx, ny = max(2, int(np.ceil((x1 - x0) / t))), max(2, int(np.ceil((y1 - y0) / t)))
    # the conversion is smooth: interpolated between the 401 x 401 points above, which is exact without one
    u = np.clip((x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx - ax[0]) / (ax[1] - ax[0]), 0, 400)
    a = np.minimum(u.astype(int), 399)
    col, row = (c[:, a] * (1 - (u - a)) + c[:, a + 1] * (u - a) for c in (col, row))
    u = np.clip((ay[0] - y1 + (np.arange(ny) + 0.5) * (y1 - y0) / ny) / (ay[0] - ay[1]), 0, 400)
    a = np.minimum(u.astype(int), 399)
    v, some = np.empty((ny, nx), np.float32), max(1, 1_000_000 // nx)
    for k in range(0, ny, some):                                            # in strips: less memory
        b, f = a[k:k + some], (u - a)[k:k + some, None]
        v[k:k + some] = raster.sample(*(c[b] * (1 - f) + c[b + 1] * f for c in (col, row)), n * t / side)
    return _bathymetry(raster.name, mesh, v, x0, y0, x1, y1)


def _bathymetry(name, mesh, v, x0, y0, x1, y1):
    ok = np.isfinite(v)
    if not ok.any():
        return None, "it has no values around the grid"
    low, high = (float(q) for q in np.percentile(v[ok], (2, 98)))
    if not high > low:
        low, high = float(v[ok].min()) - 0.5, float(v[ok].max()) + 0.5
    digits = 3 - int(np.floor(np.log10(high - low)))                     # no -0.0000165 beside 147
    low, high = round(low, digits) + 0.0, round(high, digits) + 0.0
    metres = np.array([1.0, 1.0])
    if getattr(mesh, "spherical", False):
        metres = 111320.0 * np.array([np.cos(np.radians(np.clip((y0 + y1) / 2, -89, 89))), 1.0])
    return {"box": [float(q) for q in (x0, y0, x1, y1)], "z": v, "cell": float(x1 - x0) / v.shape[1], "res": [float(q) for q in metres * ((x1 - x0) / v.shape[1], (y1 - y0) / v.shape[0])],
            "name": name, "low": low, "high": high}, ""


def bathymetry_page(q, pack):
    """A bathymetry_image() for the script of a page; pack(array of <u2) -> text."""
    data, base, step = steps(q["z"])
    return {**{k: v for k, v in q.items() if k != "z"}, "w": data.shape[1], "h": data.shape[0], "base": base, "step": step,
            "pal": PAL, "data": pack(data)}


def bathymetry_fit(raster, mesh, mid, z, w, h, most=MAX_PIXELS):
    """bathymetry_image() for a w x h picture of the report, placed in its pixels and packed."""
    half = np.array([w, h]) / 2 / z
    q, why = bathymetry_image(raster, mesh, mid[:2] - half, mid[:2] + half, most=most)
    if q:
        (x0, y0, x1, y1), q = q["box"], bathymetry_page(q, lambda a: base64.b64encode(zlib.compress(a.tobytes(), 6)).decode("ascii"))
        box = [(x0 - mid[0]) * z + w / 2, h / 2 - (y1 - mid[1]) * z, (x1 - mid[0]) * z + w / 2, h / 2 - (y0 - mid[1]) * z]
        q["box"] = [round(float(v), 3) for v in box]
    return q, why


def map_html(vec, start):
    """Choice of map, opacity of the cells and the source of the map, for one picture."""
    q = vec["deep"]
    if not vec["osm"] and not q:
        return ""
    scale = ""
    if q:
        stops = ",".join(PAL[int(round(t * 254 / 12))] for t in range(13))
        scale = (f'<div class="zosm zui deep" style="display:none">{_e(q["name"])}: {g(q["low"], 3)}'
                 f'<i style="background:linear-gradient(90deg,{stops})"></i>{g(q["high"], 3)} m</div>')
    names = (["streets"] if vec["osm"] else []) + (["bathymetry"] if q else []) + ["none"]
    choice = "".join(f'<option value="{k}"{" selected" if k == start else ""}>{k.capitalize()}</option>' for k in names)
    relief = '<label class="relief"><input type="checkbox" checked>Relief shading</label>' if q else ""
    return MAP_HTML.replace("@@CHOICE@@", choice).replace("@@RELIEF@@", relief).replace("@@SCALE@@", scale)


def vector_scene(scene, w, h, width=900, max_height=640, bathymetry=None, most=MAX_PIXELS):
    """What draw() puts in a w x h picture, as cells, lines and points in picture pixels, for the browser to draw at any zoom."""
    lo, hi = scene.bounds
    span = np.maximum(hi - lo, 1e-9 * (scene.size or 1.0))
    z = min((width - 24) / span[0], (max_height - 24) / span[1])         # as ansmsh.picture.Canvas
    mid = (lo + hi) / 2
    pts, index, layers = [], {}, []
    for y in scene.layers():
        points = scene.arrays(y.shape, y.source)[0]
        if id(points) not in index:
            q = np.column_stack([(points[:, 0] - mid[0]) * z + w / 2, h / 2 - (points[:, 1] - mid[1]) * z])
            q = np.clip(np.rint(np.nan_to_num(q) * FIX), -2 ** 30, 2 ** 30)
            index[id(points)] = len(pts)
            pts.append(_ints(q.ravel(), 2))
        layer = {"s": y.shape, "p": index[id(points)], "c": scene.parts[y.key].color}
        if y.shape == "points":
            layer["nodes"] = _ints(y.ids, 1)
        else:
            size, nodes = scene.polygons(y.shape, y.ids, y.source)
            own = y.owners if y.shape == "faces" else None
            ok = size >= (3 if y.shape == "faces" else 2)
            if not ok.all():
                nodes, size = nodes[np.repeat(ok, size)], size[ok]
                own = None if own is None else own[ok]
            if not len(size):
                continue
            layer.update(size=_ints(size), nodes=_ints(nodes, 1), own=None if own is None else _ints(own, 1))
        layers.append(layer)
    osm, why = osm_fit(scene.mesh, mid, z, w, h)
    deep, dry = bathymetry_fit(bathymetry, scene.mesh, mid, z, w, h, most) if bathymetry else (None, "")
    return {"pts": pts, "layers": layers, "vals": [], "osm": osm, "why": why, "deep": deep, "dry": dry}


class Viewer:
    """One tool: its name, reader and texts, and everything a modelvue tool offers."""

    def __init__(self, tool, title, read, pick, suffixes, about, path_help, quality_note="", values_title="Grid quality", render_map=None,
                 zoom=False):
        self.tool, self.app, self.read_mesh, self.pick = tool, title, read, pick
        self.suffixes, self.about, self.path_help, self.quality_note = suffixes, about, path_help, quality_note
        self.values_title, self.render_map = values_title, render_map      # render_map(mesh) -> page, for --map
        self.bathymetry = None  # Raster below the cells of the window
        self.zoom = zoom        # HTML pictures one can zoom and drag, drawn again by the browser at each zoom
        # what the window asks for
        self.errors = (MeshError, ValueError, KeyError, IndexError)
        self.filter = f"Models and grids ({' '.join('*' + s for s in suffixes)});;All files (*)"

    # ---- files ---------------------------------------------------------
    def is_project(self, path):
        return Path(path).suffix.lower() == ".dsproj" and ".dsproj" in self.suffixes

    def listing(self, path) -> Item:
        """The models below a folder or in a .dsproj, as a tree."""
        path = Path(path)
        if self.is_project(path):
            data = path.with_name(path.name + "_data")
            item = (self._folder(data) if data.is_dir() else None) or Item(path.stem)
            children = item.children or [Item("no model in this project", kind="note", tip=f"{data} holds no .mdu file")]
            return Item(path.stem, tip=str(path), children=children, kind="project")
        return self._folder(path) or Item(path.name, tip=str(path))

    def _folder(self, path):
        try:
            entries = sorted(os.scandir(path), key=lambda e: _natural(e.name))
        except OSError:
            return None
        item = Item(path.name or str(path), tip=str(path))
        for f in self.pick([path / e.name for e in entries if e.is_file()]):
            item.children.append(Item(f.name, f, str(f), kind="mesh"))
        for e in entries:
            low = e.name.lower()
            if e.is_dir() and low not in SKIP and not low.startswith(("dfm_output", ".", "~", "$")):
                sub = self._folder(Path(e.path))
                if sub and sub.children:
                    if len(sub.children) == 1:                  # skip needless levels
                        only = sub.children[0]
                        folder = "" if low == "input" else sub.name.replace(".dsproj_data", ".dsproj")
                        only.name = " / ".join(filter(None, (folder, only.name)))
                        sub = only
                    item.children.append(sub)
        return item

    def open_scene(self, path) -> GridScene:
        scene = GridScene(self.read_mesh(path))
        scene.prepare()
        return scene

    def _find(self, arg):
        p = Path(arg).expanduser().resolve()
        if not p.exists():
            sys.exit(f"Path not found: {p}")
        if p.is_file() and not self.is_project(p):
            return p, [(p.name, p)], []
        found, notes = [], []

        def walk(item, trail):
            if item.kind == "mesh":
                found.append((" / ".join([*trail, item.name]), item.path))
            elif item.kind == "note":
                notes.append(f"{item.name}. {item.tip}")
            for c in item.children:
                walk(c, [*trail, item.name] if item.kind == "folder" else trail)
        for c in self.listing(p).children:
            walk(c, [])
        if not found:
            sys.exit("\n".join([f"No {self.app}s found in {p}", *notes]))
        return p, found, notes

    # ---- configuration -------------------------------------------------
    def build_config(self, arg: str, only: str | None = None) -> dict:
        """Read one model or grid, or every one of a folder. ``only`` keeps those with this text in their name or path."""
        root, found, notes = self._find(arg)
        if only:
            t = only.lower()
            base = root if root.is_dir() else root.parent
            found = [(n, p) for n, p in found if t in n.lower() or t in str(p.relative_to(base)).lower()]
            if not found:
                sys.exit(f"No grid matches {only!r} in {root}")
        meshes = []
        for name, path in found:
            st = path.stat()
            c = {"name": name, "path": str(path), "size_kb": round(st.st_size / 1024, 1),
                 "modified": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M")}
            try:
                scene = self.open_scene(path)
            except UNREADABLE as e:
                if len(found) == 1:
                    sys.exit(f"{path} could not be read: {e}")
                meshes.append({**c, "error": str(e), "warnings": [f"could not be read: {e}"]})
                continue
            c.update(describe_mesh(scene.mesh, scene))
            if len(found) == 1:
                c["name"] = scene.mesh.label or name
                c["_scene"] = scene         # for the pictures; with several, they are read again to save memory
            meshes.append(c)
        return {"root": str(root), "name": root.name if root.is_dir() else root.stem, "meshes": meshes, "notes": notes}

    # ---- terminal ------------------------------------------------------
    def show(self, cfg, full=False):
        for c in cfg["meshes"]:
            self._show_mesh(c, full)
        for n in cfg["notes"]:
            print(f"  {n}")
        print()

    def _show_mesh(self, c, full):
        h1(f"{self.app.upper()}: {c['name']}")
        row("File", c["path"])
        row("Saved", f"{c['modified']}, {c['size_kb']:,} kB")
        if "error" in c:
            print(f"  ! could not be read: {c['error']}")
            return
        for k, v in c["facts"].items():
            row(k, v)
        if c["elements"]:
            row("Cells", f"{c['elements']:,}  ({_shapes(c)})")
            row("Nodes / edges", f"{c['nodes']:,} / {c['edges']:,}")
        row("Size", _size(c))
        for k, ax in enumerate("xy"):
            row(ax, f"{g(c['bounds']['min'][k], 9)} .. {g(c['bounds']['max'][k], 9)} {c['unit']}")
        row("Bed level from", c["bed_source"])
        for k, v in c["layers"].items():
            row(k, v)
        h2("On the map")
        text_table(["Group", "Name", "Type", "Count"], [[p["group"], p["name"], p["type"], f"{p['count']:,}"] for p in c["parts"]],
                   maxw=40, limit=None if full else 25)
        if c["quality"]:
            h2(self.values_title)
            text_table(_quality_head(c), _quality_rows(c), maxw=26)
        if full:
            for q in c["quality"]:
                if "histogram" in q:
                    h2(f"{q['name']} (cells per range)")
                    total = sum(q["histogram"]) or 1
                    text_table(["Range", "Cells", "%"], [[lab, f"{n:,}", g(100 * n / total)] for lab, n in _bins(q)])
        for w in c["warnings"]:
            print(f"  ! {w}")

    # ---- HTML ----------------------------------------------------------
    def _pictures(self, c, si=0, bathymetry=None, most=MAX_PIXELS):
        from .ansmsh.picture import draw
        try:
            scene = c["_scene"] if "_scene" in c else self.open_scene(c["path"])
        except UNREADABLE as e:                 # moved or changed since the configuration was built
            return f'<p class="warn">No picture: {_e(e)}</p>'

        vec = {}

        def figure(caption, values=None, **kw):
            raw, w, h, keys = draw(scene, **kw)
            img = (f'<img width="{w}" height="{h}" alt="{_e(caption)}" draggable="false" '
                   f'src="data:image/png;base64,{png_base64(w, h, raw)}">')
            if self.zoom:
                if not vec:
                    vec.update(vector_scene(scene, w, h, bathymetry=bathymetry, most=most))
                if values is not None:
                    vec["vals"].append(_bytes(values))
                img = (f'<div class="zoom" data-g="zg{si}" data-v="{len(vec["vals"]) - 1 if values is not None else -1}" '
                       f'style="width:{w}px;aspect-ratio:{w}/{h}">{img}<canvas class="map"></canvas><canvas class="cells"></canvas>{map_html(vec, "bathymetry" if bathymetry else "streets")}<div class="zbar zui">'
                       '<span>100%</span><button type="button" data-z="in" title="Zoom in">+</button>'
                       '<button type="button" data-z="out" title="Zoom out">&minus;</button>'
                       '<button type="button" data-z="fit" title="Show all (or double click to zoom in, shift + double click to zoom out)">&#8634;</button>'
                       '<button type="button" data-z="full" title="Full screen">&#x26F6;</button></div>'
                       '<div class="zhint">Ctrl + wheel to zoom, drag to move</div></div>')
            return f'<figure class="mesh"><figcaption>{_e(caption)}</figcaption>{img}</figure>', [scene.parts[k] for k in keys]
        img, seen = figure("Grid with boundaries, structures and observation points")
        out = img + legend([(f"background:{p.color}", p.name, "bx") for p in seen[:24]]
                           + ([("", f"and {len(seen) - 24} more", "bx")] if len(seen) > 24 else []))
        for name in scene.metrics:
            v = scene.metric(name)
            low, high = np.nanmin(v), np.nanmax(v)
            if name not in scene.mesh.pictures or not high - low > 1e-6 * max(abs(high), abs(low), 1e-3):
                continue                                # all cells alike: nothing to see
            lim = scene.limits(name)
            t = np.clip((v - lim[0]) / (lim[1] - lim[0]), 0, 1)
            at, rgb = np.array([s[0] for s in RAMP_BED]), np.array([s[1] for s in RAMP_BED], float)
            colors = np.where(np.isnan(t)[:, None], 225.0, np.column_stack([np.interp(np.nan_to_num(t), at, rgb[:, k]) for k in range(3)]))
            img, _ = figure(scene.metric_title(name), np.where(np.isnan(t), 255, np.rint(np.nan_to_num(t) * 254)), colors=colors)
            stops = ",".join(f"rgb{c_} {100 * s:g}%" for s, c_ in RAMP_BED)
            out += img + f'<div class="scale">{g(lim[0])}<i style="background:linear-gradient(90deg,{stops})"></i>{g(lim[1])}</div>'
        if vec:
            at, rgb = np.array([s[0] for s in RAMP_BED]), np.array([s[1] for s in RAMP_BED], float)
            ramp = np.column_stack([np.interp(np.arange(255) / 254, at, rgb[:, k]) for k in range(3)])
            vec["pal"] = ["#%02x%02x%02x" % tuple(int(round(v)) for v in c_) for c_ in ramp] + ["#e1e1e1"]
            why, dry = vec.pop("why"), vec.pop("dry")
            if dry:
                c["_dry"] = dry
                out += f'<p class="warn">{_e(bathymetry.name)} is not shown: {_e(dry)}.</p>'
            if why:
                out += f'<p class="muted">No OpenStreetMap background: {_e(why)}.</p>'
            out += f'<script type="application/json" id="zg{si}">{json.dumps(vec, separators=(",", ":"))}</script>'
        return out

    def _mesh_html(self, c, si, bathymetry=None, most=MAX_PIXELS):
        present, out = [], []

        def add(bid, title, body, note=""):
            if body:
                present.append((f"m{si}-{bid}", title))
                out.append(_blk(title, body, note, bid=f"m{si}-{bid}"))
        tiles = [(f"{c['elements']:,}", "cells"), (f"{c['nodes']:,}", "nodes")] if c["elements"] else []
        tiles += [(f"{p['count']:,}", p["name"].lower()) for p in c["parts"] if p["name"] in ("Branches", "1D mesh nodes")]
        links = sum(p["count"] for p in c["parts"] if p["group"] == "1D2D links")
        tiles += [(f"{links:,}", "1D2D links")] if links else []
        tiles += [(g(q["max"], 3), f"highest {q['name'].lower()}") for q in c["quality"] if "advised" in q]
        pairs = [*c["facts"].items(), ("Cells", _shapes(c)), ("Edges", f"{c['edges']:,}" if c["edges"] else None), ("Size", _size(c))]
        pairs += [(ax, f"{g(c['bounds']['min'][k], 9)} .. {g(c['bounds']['max'][k], 9)} {c['unit']}") for k, ax in enumerate("xy")]
        pairs += [("Bed level from", c["bed_source"]), *c["layers"].items(), ("Saved", c["modified"])]
        add("sum", "Summary", '<div class="stats">' + "".join(f'<div class="stat"><b>{_e(v)}</b><span>{_e(k)}</span></div>' for v, k in tiles)
            + "</div>" + _two([(k, v) for k, v in pairs if v]))
        add("pic", "Pictures", self._pictures(c, si, bathymetry, most))
        add("parts", "On the map", _table(["Group", "Name", "Type", "Count"], [[_e(p["group"]), _e(p["name"]), _e(p["type"]), f"{p['count']:,}"]
                                                                                for p in c["parts"]]), str(len(c["parts"])))
        if c["quality"]:
            head = _quality_head(c)
            body = _table(head, [[_e(v) for v in r[:len(head)]] for r in _quality_rows(c)], sortable=False)
            for q in c["quality"]:
                if "histogram" in q:
                    body += f"<h4>{_e(q['name'])}, cells per range</h4>" + svg_bars(*zip(*_bins(q)))
            add("quality", self.values_title, body + (f'<p class="muted">{_e(self.quality_note)}</p>' if self.quality_note else ""))
        return "".join(out), present

    def render_html(self, cfg, bathymetry=None) -> str:
        """bathymetry: file (or a Raster) to lay below the cells, for a viewer with zoom."""
        if bathymetry is not None and not hasattr(bathymetry, "sample"):
            bathymetry = read_raster(bathymetry)
        nav, body = [], []
        for i, c in enumerate(cfg["meshes"]):
            badge = f'<span class="badge">{_e(c["program"])}</span>' if "program" in c else '<span class="badge w">not read</span>'
            sec = f'<section id="m{i}"><h2>{_e(c["name"])} {badge}</h2><p class="muted"><code>{_e(c["path"])}</code></p>'
            if c["warnings"]:
                sec += '<ul class="warns">' + "".join(f"<li>{_e(w)}</li>" for w in c["warnings"]) + "</ul>"
            h, present = self._mesh_html(c, i, bathymetry, MAX_PIXELS // len(cfg["meshes"])) if "error" not in c else ("", [])
            body.append(sec + h + "</section>")
            nav.append(f'<a href="#m{i}"><b>{_e(c["name"])}</b></a>')
            nav += [f'<a class="sub" href="#{b}">{_e(t)}</a>' for b, t in present]
        if cfg["notes"]:
            body.append("<section><h2>Without a grid</h2><ul>" + "".join(f"<li>{_e(n)}</li>" for n in cfg["notes"]) + "</ul></section>")
        one = cfg["meshes"][0] if len(cfg["meshes"]) == 1 else None
        sub = f"{one['elements']:,} cells, {one['nodes']:,} nodes" if one else f"{len(cfg['meshes'])} grids"
        if self.zoom:
            body.append(ZOOM_JS.replace("@@BASE@@", "bathymetry" if bathymetry else "streets"))
        return page(self.app, self.tool, one["name"] if one else cfg["name"], sub, nav, body, cfg["root"], CSS + (ZOOM_CSS if self.zoom else ""))

    def write_html(self, cfg, out: Path, open_browser=True, bathymetry=None):
        return write_page(self.render_html(cfg, bathymetry), out, open_browser)

    def default_html(self, root) -> Path:
        """<name>_grid.html beside the model, or in the folder."""
        root = Path(root)
        return root / f"{root.name}_grid.html" if root.is_dir() else root.with_name(f"{root.stem}_grid.html")

    def write_map(self, cfg, out="", open_browser=True, bathymetry=None):
        """Zoomable map of one grid (default file: <name>_mesh.html beside it), over a bathymetry file or Raster."""
        c = cfg["meshes"][0]
        if len(cfg["meshes"]) > 1:
            sys.exit(f"--map shows one grid and {len(cfg['meshes'])} were found. Choose one with --mesh NAME, e.g. --mesh \"{c['name']}\"")
        path = Path(c["path"])
        extra = {}
        if bathymetry is not None:
            raster = bathymetry if hasattr(bathymetry, "sample") else read_raster(bathymetry)
            extra["bathymetry"], why = self.underlay(c["_scene"], raster)
            if why:
                print(f"Bathymetry not shown for {c['name']}: {why}", file=sys.stderr)
        html = self.render_map(c["_scene"].mesh, **extra)
        return write_page(html, Path(out) if out else path.with_name(f"{path.stem}_mesh.html"), open_browser)

    # ---- window and command line ----------------------------------------
    read_bathymetry, bathymetry_picture, palette = staticmethod(read_raster), staticmethod(picture), staticmethod(palette)

    def underlay(self, scene, raster):
        """-> (bathymetry_image() with room around the grid, or None; why not), for the window and --map."""
        return bathymetry_image(raster, scene.mesh, *scene.bounds, room=1.3)

    def view(self, path=".", bathymetry=None):
        """Open the interactive window, over a bathymetry file or Raster if given; returns when it is closed."""
        if bathymetry is not None:
            if not self.zoom:
                raise ValueError(f"{self.tool} shows no bathymetry")
            bathymetry = bathymetry if hasattr(bathymetry, "sample") else read_raster(bathymetry)
        self.bathymetry = bathymetry
        try:
            from .ansmsh.window import run
            return run(path, self)
        except ImportError as e:                # also qtpy's "no Qt bindings could be found"
            sys.exit(f'The grid window could not start: {e}\n'
                     'It needs pyvista, pyvistaqt, qtpy and PySide6:  pip install "modelvue[mesh]"\n'
                     'If they are installed, see whether Qt itself loads:  python -c "import PySide6.QtCore"\n'
                     f'{self.tool} --info and {self.tool} --html work without the window.')

    def main(self, argv=None, prog=None):
        ap = argparse.ArgumentParser(prog=prog or self.tool, description=self.about)
        ap.add_argument("path", nargs="?", default=".", help=self.path_help)
        ap.add_argument("--info", action="store_true", help="print the grid details instead of opening the window")
        ap.add_argument("--mesh", dest="only", metavar="NAME", help="without the window: keep those with this text in their name or path")
        ap.add_argument("--all", action="store_true", help="print every part and the quality distribution (implies --info)")
        ap.add_argument("--json", metavar="FILE", help="write the configuration to a JSON file (implies --info)")
        ap.add_argument("--html", nargs="?", const="", metavar="FILE",
                        help="write a webpage with pictures and open it in the browser, instead of the window "
                             "(default file: <name>_grid.html beside the model)")
        if self.render_map:
            ap.add_argument("--map", nargs="?", const="", metavar="FILE",
                            help="write a zoomable map of every cell and open it in the browser, instead of the window "
                                 "(default file: <name>_mesh.html beside the model)")
        if self.zoom:
            ap.add_argument("--bathy", metavar="FILE", help="lay this bathymetry below the cells, in the window, --html or --map "
                            "(GeoTIFF, ESRI ASCII grid, NetCDF or regular XYZ; elevations in m, positive up)")
            ap.add_argument("--bathy-epsg", type=int, metavar="CODE",
                            help="coordinate system of the bathymetry when the file does not give it (default: that of the model)")
        ap.add_argument("--no-browser", action="store_true", help=f"with --html{' or --map' if self.render_map else ''}, write the page but don't open it")
        a = ap.parse_args(argv)
        to_map, bathymetry = getattr(a, "map", None), getattr(a, "bathy", None)
        if bathymetry:
            if a.html is None and to_map is None and (a.info or a.all or a.only or a.json):
                ap.error("--bathy goes with the window, --html or --map")
            try:
                bathymetry = read_raster(bathymetry, a.bathy_epsg)
            except RasterError as e:
                sys.exit(f"Bathymetry: {e}")
        if not (a.info or a.all or a.only or a.json or a.html is not None or to_map is not None):
            if not Path(a.path).exists():
                ap.error(f"{a.path} does not exist")
            return self.view(a.path, bathymetry) if bathymetry else self.view(a.path)
        if hasattr(sys.stdout, "reconfigure"):
            sys.stdout.reconfigure(errors="replace")        # names and units on a non-Unicode console
        cfg = self.build_config(a.path, a.only)
        if to_map is not None:
            self.write_map(cfg, to_map, open_browser=not a.no_browser, bathymetry=bathymetry)
        if a.html is None:
            if to_map is None or a.info or a.all:
                self.show(cfg, a.all)
        else:
            self.write_html(cfg, Path(a.html) if a.html else self.default_html(cfg["root"]), open_browser=not a.no_browser,
                            bathymetry=bathymetry)
            for c in cfg["meshes"]:
                if "_dry" in c:
                    print(f"Bathymetry not shown for {c['name']}: {c['_dry']}", file=sys.stderr)
        if a.json:
            Path(a.json).write_text(json.dumps(strip_private(cfg), indent=2, default=str), encoding="utf-8")
            print(f"Configuration written to {a.json}")
