"""Zoomable browser map of a SFINCS grid (``sfmsh --map``): one self-contained page that works offline. Needs numpy.

The page draws the cells on a canvas from the arrays that render() packs into it.
"""
from __future__ import annotations

import base64
import gzip
import json

import numpy as np

from ._relief import RELIEF_JS


def _pack(a, kind):
    return base64.b64encode(gzip.compress(np.asarray(a).astype(kind).tobytes(), 9, mtime=0)).decode()


def render(name, grid, level, n, m, mask, fields, on_map, deep=None) -> str:
    """``level``, ``n``, ``m`` count from 0; ``fields``: (label, unit, values); ``on_map``: (key, label, kind, colour, items)."""
    data = {"name": name, "grid": grid, "cells": [_pack(level, "u1"), _pack(n, "<i4"), _pack(m, "<i4"), _pack(mask, "u1")],
            "fields": [{"label": label, "unit": unit, "data": _pack(np.round(v, 4), "<f4")} for label, unit, v in fields],
            "layers": [{"key": key, "label": label, "kind": kind, "color": color,
                        "items": [{"name": t, "xy": [[float(x), float(y)] for x, y in xy]} for t, xy in items]}
                       for key, label, kind, color, items in on_map]}
    if deep:                            # bathymetry below the cells, from _gridvue.bathymetry_image()
        from ._gridvue import bathymetry_page
        x0, y0, x1, y1 = deep["box"]
        data["deep"] = {**bathymetry_page(deep, lambda a: _pack(a, "<u2")),
                        "box": [x0 - grid["x0"], y0 - grid["y0"], x1 - grid["x0"], y1 - grid["y0"]]}
    return PAGE.replace("/*RELIEF*/", RELIEF_JS if deep else "", 1).replace("/*DATA*/null", json.dumps(data, ensure_ascii=False).replace("</", "<\\/"), 1)


PAGE = r'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<script>(function(){var t;try{t=localStorage.getItem('modelvue-theme')}catch(e){}document.documentElement.dataset.theme=t==='dark'?'dark':'light'})()</script>
<title>SFINCS mesh</title>
<style>
:root{--bg:#f6f7f9;--panel:#fff;--ink:#1d2433;--muted:#667085;--line:#e4e7ec;--acc:#1e5aa8;--accs:#e6eef9;--bar:#1e5aa8;--warn:#b42318}
:root[data-theme=dark]{color-scheme:dark;--bg:#0f1318;--panel:#171c23;--ink:#e6e9ef;--muted:#98a2b3;--line:#2a313b;--acc:#8fb4ec;--accs:#18243a;--bar:#173a6b;--warn:#f97066}
*{box-sizing:border-box}
body{margin:0;height:100vh;height:100dvh;display:grid;grid-template:auto 1fr/290px 1fr;font:14px/1.45 system-ui,"Segoe UI",Roboto,"Microsoft JhengHei","Noto Sans TC",sans-serif;color:var(--ink);background:var(--bg)}
header{grid-column:1/-1;background:var(--bar);color:#fff;padding:10px 18px;display:flex;gap:4px 16px;align-items:baseline;flex-wrap:wrap}
h1{margin:0;font-size:18px} header button{margin-left:auto}
header button{font:inherit;font-size:12px;padding:3px 12px;border:1px solid #ffffff8c;border-radius:14px;background:none;color:#fff;cursor:pointer}
aside{overflow:auto;background:var(--panel);border-right:1px solid var(--line);padding:4px 16px 20px}
h2{font-size:13px;color:var(--acc);margin:16px 0 6px}
#stage{position:relative;min-width:0;min-height:0;overflow:hidden}
canvas#c{position:absolute;inset:0;width:100%;height:100%;cursor:crosshair;touch-action:none;outline-offset:-3px}
canvas.drag{cursor:grabbing!important}
input,select,aside button{font:inherit;font-size:13px;color:var(--ink);background:var(--panel);border:1px solid var(--line);border-radius:6px;padding:4px 8px}
aside button,.zoom button{cursor:pointer} aside button:hover,.zoom button:hover{background:var(--accs)}
select,#goto{width:100%} .row{display:flex;gap:6px;margin:6px 0;align-items:center} .row>*{min-width:0;flex:1}
label.chk{display:flex;gap:8px;align-items:center;margin:3px 0;cursor:pointer} label.chk input{margin:0;accent-color:var(--acc)}
.sw{width:12px;height:12px;border-radius:3px;flex:none} .sw.point{border-radius:50%} .sw.line{height:3px;width:14px}
.muted{color:var(--muted);font-size:12px} #msg{color:var(--warn);font-size:12px;min-height:1.4em}
#ramp{width:100%;height:12px;border-radius:3px;display:block;margin-top:8px}
table{border-collapse:collapse;width:100%;font-size:13px} td{padding:2px 0;vertical-align:top} td:first-child{color:var(--muted);padding-right:10px} td:last-child{text-align:right;font-variant-numeric:tabular-nums}
.places button{display:block;width:100%;text-align:left;border:0;padding:3px 6px;background:none;color:var(--acc)}
.zoom{position:absolute;right:14px;top:14px;display:grid;box-shadow:0 1px 5px #0003;border-radius:8px;overflow:hidden}
.zoom button{height:36px;min-width:36px;border:0;border-bottom:1px solid var(--line);background:var(--panel);color:var(--ink);font:600 18px/1 system-ui}
.zoom button:last-child{font-size:12px;border:0}
#tip{position:absolute;pointer-events:none;background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:6px 10px;font-size:12px;box-shadow:0 2px 8px #0003;white-space:nowrap;display:none}
#tip b{display:block}
#foot{position:absolute;left:14px;bottom:12px;pointer-events:none;background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:6px 10px;font-size:12px}
#bar{height:5px;border:1.5px solid var(--ink);border-top:0;margin-top:2px}
@media(max-width:760px){body{grid-template:auto 1fr 40%/1fr} aside{order:3;border:0;border-top:1px solid var(--line)}}
</style></head><body>
<header><h1 id="title"></h1><span id="sub"></span><button id="theme" type="button">Light / dark</button></header>
<aside>
 <h2>Colour cells by</h2><select id="field" aria-label="Colour cells by"></select>
 <div id="maskkey"></div>
 <div id="scale"><canvas id="ramp" width="256" height="1"></canvas>
  <div class="row"><input id="lo" type="number" step="any" aria-label="Lowest colour value"><span class="muted" id="unit" style="text-align:center"></span><input id="hi" type="number" step="any" aria-label="Highest colour value"></div>
  <div class="row"><button id="rview" type="button">Fit to view</button><button id="rfull" type="button">Whole model</button></div>
  <div class="muted">These buttons span the middle 96% of values.</div></div>
 <div id="deep" hidden><h2>Bathymetry</h2>
  <label class="chk"><input type="checkbox" id="dshow" checked><span id="dname" style="overflow-wrap:anywhere"></span></label>
  <label class="chk"><input type="checkbox" id="drelief" checked>Relief shading</label>
  <canvas id="dramp" width="255" height="1" style="width:100%;height:12px;border-radius:3px;display:block;margin-top:6px"></canvas>
  <div class="muted" style="position:relative;height:1.5em"><span id="dlo"></span><span id="dhi" style="position:absolute;right:0"></span></div>
  <label class="row muted"><span style="flex:none">Opacity of the cells</span><input id="dcells" type="range" min="0" max="100" value="70"></label></div>
 <h2>Selected cell</h2><div id="sel"></div>
 <h2>Layers</h2>
 <label class="chk"><input type="checkbox" id="mesh" checked>Mesh lines</label>
 <label class="chk"><input type="checkbox" id="outline" checked>Edge of active area</label>
 <label class="chk"><input type="checkbox" id="names" checked>Names</label>
 <div id="layers"></div>
 <h2>Go to</h2>
 <div class="row"><select id="gokind" aria-label="Go to type" style="flex:0 0 112px"><option value="c">Cell m, n</option><option value="x">Point x, y</option></select><input id="goto" aria-label="Go to position" placeholder="380, 275"></div><div id="msg" role="status"></div>
 <div class="places" id="places"></div>
 <h2>Mesh</h2><table id="info"></table>
</aside>
<div id="stage"><canvas id="c" tabindex="0" aria-label="Mesh map. Arrow keys pan, plus and minus zoom, 0 shows the whole mesh."></canvas>
 <div class="zoom"><button id="zi" type="button" aria-label="Zoom in">+</button><button id="zo" type="button" aria-label="Zoom out">−</button><button id="zf" type="button">Fit</button></div>
 <div id="foot"><span id="barl"></span><div id="bar"></div><div id="hint" class="muted"></div></div><div id="tip"></div></div>
<script>
const D=/*DATA*/null;
/*RELIEF*/
(async()=>{
const $=i=>document.getElementById(i),G=D.grid,{mmax:M,nmax:N,dx,dy}=G,U=G.geo?'°':'m';
const MASK={1:['Active','#c3c9d3','#4b5563'],2:['Water level boundary','#eb6834','#d95926'],3:['Outflow boundary','#2a78d6','#3987e5'],4:['Wave maker','#eda100','#c98500'],5:['Downstream boundary','#1baf7a','#199e70'],6:['Neumann boundary','#e87ba4','#d55181']};
const BLUE=['#cde2fb','#9ec5f4','#6da7ec','#3987e5','#256abf','#184f95','#0d366b'];
const rgb=h=>[1,3,5].map(i=>parseInt(h.slice(i,i+2),16));
async function unpack(s){const b=Uint8Array.from(atob(s),c=>c.charCodeAt(0));return new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer()}
const [lev,cn,cm,mask]=await Promise.all(D.cells.map(unpack)).then(b=>[new Uint8Array(b[0]),new Int32Array(b[1]),new Int32Array(b[2]),new Uint8Array(b[3])]),K=mask.length;
/* refinement levels: level l has cells of dx/2^l; I = cell number + 1 at each position of that level */
const LV=Array.from({length:G.levels},(_,l)=>{const f=2**l,o={f,M:M*f,N:N*f,I:new Int32Array(M*f*N*f),img:document.createElement('canvas'),n:0};o.img.width=o.M;o.img.height=o.N;o.g=o.img.getContext('2d');return o});
for(let k=0;k<K;k++){const L=LV[lev[k]];L.I[cn[k]*L.M+cm[k]]=k+1;L.n++}
const at=(L,i,j)=>i>=0&&j>=0&&i<L.M&&j<L.N?L.I[j*L.M+i]:0, FF=LV[LV.length-1], cover=new Uint8Array(FF.M*FF.N);
for(let k=0;k<K;k++){const q=FF.f/LV[lev[k]].f;for(let b=0;b<q;b++)cover.fill(1,(cn[k]*q+b)*FF.M+cm[k]*q,(cn[k]*q+b)*FF.M+cm[k]*q+q)}
for(const f of D.fields)f.a=new Float32Array(await unpack(f.data));
const act=(i,j)=>i>=0&&j>=0&&i<FF.M&&j<FF.N&&cover[j*FF.M+i]>0, dark=()=>document.documentElement.dataset.theme==='dark';
const css=v=>getComputedStyle(document.documentElement).getPropertyValue(v).trim();

/* geometry: cell units (i,j) <-> model x,y <-> screen. x,y are kept relative to x0,y0 */
const R=G.rot*Math.PI/180,co=Math.cos(R),si=Math.sin(R);
const c2w=(i,j)=>[i*dx*co-j*dy*si,i*dx*si+j*dy*co], w2c=(x,y)=>[(x*co+y*si)/dx,(y*co-x*si)/dy];
const cv=$('c'),g=cv.getContext('2d'); let W=1,H=1,dpr=1,cx=0,cy=0,s=1,fitS=1;
const w2s=(x,y)=>[W/2+(x-cx)*s,H/2-(y-cy)*s], s2w=(X,Y)=>[cx+(X-W/2)/s,cy-(Y-H/2)/s], cellpx=()=>Math.min(dx,dy)*s;
let bb=[1/0,1/0,-1/0,-1/0];
for(let k=0;k<K;k++)for(let c=0,f=LV[lev[k]].f;c<4;c++){const q=[(cm[k]+(c&1))/f,(cn[k]+(c>>1))/f];const p=c2w(...q);bb=[Math.min(bb[0],p[0]),Math.min(bb[1],p[1]),Math.max(bb[2],p[0]),Math.max(bb[3],p[1])]}
const calcFit=()=>fitS=.94*Math.min(W/(bb[2]-bb[0]),H/(bb[3]-bb[1]));
function fit(){cx=(bb[0]+bb[2])/2;cy=(bb[1]+bb[3])/2;s=calcFit();draw()}
function zoom(k,X=W/2,Y=H/2){const[a,b]=s2w(X,Y);s=Math.min(Math.max(s*k,fitS*.4),400*FF.f/Math.min(dx,dy));cx=a-(X-W/2)/s;cy=b+(Y-H/2)/s;draw()}
function goCell(i,j,px=40){[cx,cy]=c2w(i,j);s=px/Math.min(dx,dy);draw()}

/* colours: one image per level, one image pixel per cell */
let F=null,lo=0,hi=1,LUT=[];
function lut(){const st=(dark()?[...BLUE].reverse():BLUE).map(rgb);LUT=Array.from({length:256},(_,k)=>{const t=k/255*(st.length-1),a=Math.min(t|0,st.length-2);return st[a].map((v,q)=>Math.round(v+(st[a+1][q]-v)*(t-a)))});
 const r=$('ramp').getContext('2d'),d=r.createImageData(256,1);LUT.forEach((c,k)=>d.data.set([...c,255],k*4));r.putImageData(d,0,0)}
function colour(k){if(!F)return rgb((MASK[mask[k]]||MASK[1])[dark()?2:1]);const v=F.a[k];if(v!==v)return null;return LUT[Math.max(0,Math.min(255,Math.round((v-lo)/((hi-lo)||1)*255)))]}
function paint(){const D=LV.map(L=>L.g.createImageData(L.M,L.N));for(let k=0;k<K;k++){const c=colour(k);if(c){const L=LV[lev[k]],p=(cn[k]*L.M+cm[k])*4,d=D[lev[k]].data;d[p]=c[0];d[p+1]=c[1];d[p+2]=c[2];d[p+3]=255}}LV.forEach((L,l)=>L.g.putImageData(D[l],0,0));draw()}
const mid=k=>{const f=LV[lev[k]].f;return c2w((cm[k]+.5)/f,(cn[k]+.5)/f)};
function vis(L){const c=[[0,0],[W,0],[0,H],[W,H]].map(p=>w2c(...s2w(...p))),x=c.map(p=>p[0]),y=c.map(p=>p[1]),f=L.f,k=(v,m)=>Math.max(0,Math.min(m,v));
 return[k(Math.floor(Math.min(...x)*f),L.M),k(Math.floor(Math.min(...y)*f),L.N),k(Math.ceil(Math.max(...x)*f),L.M),k(Math.ceil(Math.max(...y)*f),L.N)]}
function range(view){if(!F)return;const v=[];for(let k=0;k<K;k++){if(view){const p=w2s(...mid(k));if(p[0]<0||p[1]<0||p[0]>W||p[1]>H)continue}const q=F.a[k];if(q===q)v.push(q)}
 if(!v.length)return;const t=Float32Array.from(v).sort();lo=+t[Math.floor((t.length-1)*.02)].toFixed(3);hi=+t[Math.ceil((t.length-1)*.98)].toFixed(3);if(hi<=lo)hi=lo+.001;$('lo').value=lo;$('hi').value=+hi.toFixed(3);paint()}

/* bathymetry below the cells, drawn again for each view; while moving, the last view over a coarse picture of it all */
let deep=null,far={},view=null,sharp=0;const alpha=()=>deep&&$('dshow').checked?$('dcells').value/100:1;
if(D.deep){const q=D.deep;deep=makeRelief(q,new Uint16Array(await unpack(q.data)));q.data=null;
 const r=$('dramp').getContext('2d'),b=r.createImageData(255,1);deep.pal.forEach((v,k)=>b.data.set([...v,255],4*k));r.putImageData(b,0,0);
 const say=v=>+v.toPrecision(3)+'';$('deep').hidden=false;$('dname').textContent=q.name+(G.geo?'':` (${say(q.res[0])} m)`);$('dlo').textContent=say(q.low);$('dhi').textContent=say(q.high)+' m';
 $('drelief').onchange=()=>draw();
 $('dshow').onchange=()=>{$('dcells').disabled=$('drelief').disabled=!$('dshow').checked;draw()};$('dcells').oninput=()=>draw()}
function underlay(){const q=D.deep,[x0,y0,x1,y1]=q.box,lit=$('drelief').checked,key=[cx,cy,s,W,H,dpr,lit].join();
 if(!far[lit]){const e=far[lit]=document.createElement('canvas'),k=Math.min(1,900/Math.max(q.w,q.h));e.width=Math.ceil(q.w*k);e.height=Math.ceil(q.h*k);drawRelief(deep,e,0,0,e.width/q.w,e.height/q.h,lit)}
 const still=view&&view.key===key;if(!view||!still&&!moving){const e=view?view.e:document.createElement('canvas');e.width=cv.width;e.height=cv.height;
  const[a,b]=w2s(x0,y1),k=s*dpr;drawRelief(deep,e,a*dpr,b*dpr,k*(x1-x0)/q.w,k*(y1-y0)/q.h,lit);view={e,key,cx,cy,s,W,H,lit}}
 if(view.key!==key){const[a,b]=w2s(x0,y1),[c,d]=w2s(x1,y0);g.imageSmoothingEnabled=true;g.drawImage(far[lit],a,b,c-a,d-b);
  if(view.lit===lit){const k=s/view.s,[u,v]=w2s(view.cx,view.cy);g.drawImage(view.e,u-k*view.W/2,v-k*view.H/2,k*view.W,k*view.H)}}
 else{g.setTransform(1,0,0,1,0,0);g.drawImage(view.e,0,0);g.setTransform(dpr,0,0,dpr,0,0)}}
/* the view moves: draw() settles 120 ms after the last change of it */
let moving=false,last='';function settle(){const k=[cx,cy,s].join();if(!deep||k===last)return;const first=!last;last=k;if(first)return;moving=true;clearTimeout(sharp);sharp=setTimeout(()=>{moving=false;draw()},120)}

/* edge of the active area, in units of the finest cells */
const edge=new Path2D();
for(let i=0;i<=FF.M;i++)for(let j=0,a=-1;j<=FF.N;j++){const e=j<FF.N&&act(i-1,j)!==act(i,j);if(e&&a<0)a=j;if(!e&&a>=0){edge.moveTo(i,a);edge.lineTo(i,j);a=-1}}
for(let j=0;j<=FF.N;j++)for(let i=0,a=-1;i<=FF.M;i++){const e=i<FF.M&&act(i,j-1)!==act(i,j);if(e&&a<0)a=i;if(!e&&a>=0){edge.moveTo(a,j);edge.lineTo(i,j);a=-1}}

const on={};let sel=null,raf=0;const draw=()=>{raf=raf||requestAnimationFrame(render)};
const fmt=(v,d=3)=>v!==v?'no data':v.toLocaleString('en-US',{maximumFractionDigits:d,minimumFractionDigits:0});
function render(){raf=0;settle();const px=cellpx(),screen=()=>g.setTransform(dpr,0,0,dpr,0,0),[ox,oy]=w2s(0,0);
 const cells=L=>{const q=dpr*s/L.f;g.setTransform(dx*co*q,-dx*si*q,-dy*si*q,-dy*co*q,dpr*ox,dpr*oy)};
 screen();g.clearRect(0,0,W,H);let lines=true;
 if(deep&&$('dshow').checked)underlay();
 g.globalAlpha=alpha();
 for(const L of LV){cells(L);g.imageSmoothingEnabled=px/L.f*dpr<1;g.drawImage(L.img,0,0)}
 g.globalAlpha=1;
 for(const L of LV){const p=px/L.f;if(!L.n)continue;if(p<4){lines=false;continue}if(!$('mesh').checked)continue;const[a,b,c,d]=vis(L);cells(L);g.beginPath();
  for(let i=a;i<=c;i++)for(let j=b,q=-1;j<=d;j++){const e=j<d&&(at(L,i-1,j)||at(L,i,j));if(e&&q<0)q=j;if(!e&&q>=0){g.moveTo(i,q);g.lineTo(i,j);q=-1}}
  for(let j=b;j<=d;j++)for(let i=a,q=-1;i<=c;i++){const e=i<c&&(at(L,i,j-1)||at(L,i,j));if(e&&q<0)q=i;if(!e&&q>=0){g.moveTo(q,j);g.lineTo(i,j);q=-1}}
  g.lineWidth=(p>14?1:.6)/p;g.strokeStyle=dark()?'rgba(255,255,255,.38)':'rgba(29,36,51,.42)';g.stroke()}
 if($('outline').checked){cells(FF);g.lineWidth=(px>6?2:1)/px*FF.f;g.strokeStyle=css('--ink');g.stroke(edge)}
 screen();
 for(const L of LV){const px=cellpx()/L.f;if(px<52)continue;const[a,b,c,d]=vis(L);g.textAlign='center';g.textBaseline='middle';
  for(let j=b;j<d;j++)for(let i=a;i<c;i++){const k=at(L,i,j)-1,q=k>=0&&colour(k);if(!q)continue;const[X,Y]=w2s(...mid(k));g.fillStyle=.3*q[0]+.59*q[1]+.11*q[2]>135?'#111827':'#fff';
   g.font='12px system-ui';if(F)g.fillText(fmt(F.a[k],2),X,Y-(px>=70?8:0));if(!F||px>=70){g.font='10px system-ui';g.fillText((i+1)+', '+(j+1),X,Y+(F?9:0))}}}
 const ink=css('--ink'),halo=css('--panel'),boxes=[];
 const label=(t,X,Y)=>{if(!$('names').checked)return;g.font='600 12px system-ui,"Microsoft JhengHei"';const w=g.measureText(t).width;
  for(const[x,y]of[[X+9,Y-9],[X-9-w,Y-9],[X+9,Y+11],[X-9-w,Y+11]]){const r=[x-2,y-8,x+w+2,y+8];if(boxes.some(o=>r[0]<o[2]&&r[2]>o[0]&&r[1]<o[3]&&r[3]>o[1]))continue;boxes.push(r);g.textAlign='left';g.textBaseline='middle';g.lineWidth=4;g.lineJoin='round';g.strokeStyle=halo;g.strokeText(t,x,y);g.fillStyle=ink;g.fillText(t,x,y);return}};
 const P=p=>w2s(p[0]-G.x0,p[1]-G.y0),todo=[];
 for(const L of D.layers){if(!on[L.key])continue;for(const it of L.items){const p=it.xy.map(P);
  if(L.kind==='line'){for(const[w,q]of[[6,'#fff'],[3,L.color]]){g.beginPath();p.forEach((t,k)=>k?g.lineTo(...t):g.moveTo(...t));g.lineWidth=w;g.lineCap='round';g.lineJoin='round';g.strokeStyle=q;g.stroke()}todo.push([it.name,...p[0]])}
  else{g.beginPath();g.arc(...p[0],5,0,7);g.fillStyle=L.color;g.fill();g.lineWidth=2;g.strokeStyle="#fff";g.stroke();if(L.key!=='bndfile'||px>=4)todo.push([L.key==='bndfile'?'bnd '+it.name:it.name,...p[0]])}}}
 todo.reverse().forEach(t=>{if(t[1]>-150&&t[1]<W+150&&t[2]>-20&&t[2]<H+20)label(...t)});
 if(sel){const f=LV[sel[2]].f,q=[[0,0],[1,0],[1,1],[0,1]].map(o=>w2s(...c2w((sel[0]+o[0])/f,(sel[1]+o[1])/f)));for(const[w,k]of[[5,halo],[2.5,css('--warn')]]){g.beginPath();q.forEach((t,n)=>n?g.lineTo(...t):g.moveTo(...t));g.closePath();g.lineWidth=w;g.strokeStyle=k;g.stroke()}
  if(px/f<8){const[X,Y]=w2s(...c2w((sel[0]+.5)/f,(sel[1]+.5)/f));g.beginPath();g.arc(X,Y,11,0,7);g.lineWidth=2.5;g.stroke()}}
 const t=110/s,p=10**Math.floor(Math.log10(t)),n=[5,2,1].find(v=>v*p<=t)*p;$('bar').style.width=n*s+'px';$('barl').textContent=!G.geo&&n>=1000?n/1000+' km':+n.toPrecision(2)+' '+U;
 $('hint').textContent=$('mesh').checked&&!lines?px>=4?'Zoom in to see the smallest cells':'Zoom in to see the cells':''}

/* inspection */
/* a cell is [i, j, level], finest first; a position without an active cell gives the coarsest cell there */
const cellIn=(u,v)=>{if(!(u>=0&&v>=0&&u<M&&v<N))return null;for(let l=LV.length-1;l>=0;l--){const f=LV[l].f,i=Math.floor(u*f),j=Math.floor(v*f);if(at(LV[l],i,j)||!l)return[i,j,l]}},cellAt=(X,Y)=>cellIn(...w2c(...s2w(X,Y))),num=c=>at(LV[c[2]],c[0],c[1])-1;
function rows(i,j,l){const f=LV[l].f,k=num([i,j,l]),[x,y]=c2w((i+.5)/f,(j+.5)/f),d=G.geo?6:1,r=[['Cell m, n',(i+1)+', '+(j+1)],...(LV.length>1?[['Level',`${l+1} (${dx/f} × ${dy/f} ${U})`]]:[]),['Centre x',(x+G.x0).toFixed(d)],['Centre y',(y+G.y0).toFixed(d)],['Mask',k>=0?mask[k]+' '+(MASK[mask[k]]||['Other'])[0]:'0 Inactive']];
 if(k>=0)for(const f of D.fields)r.push([f.label,fmt(f.a[k])+(f.a[k]===f.a[k]?' '+f.unit:'')]);return r}
function table(el,r){el.replaceChildren(...r.map(q=>{const t=document.createElement('tr');q.forEach(v=>{const c=document.createElement('td');c.textContent=v;t.append(c)});return t}))}
function select(c){sel=c;const e=$('sel');e.replaceChildren();if(c){const t=document.createElement('table');table(t,rows(...c));e.append(t)}else{e.className='muted';e.textContent='Click a cell to see its values here.'}e.className=c?'':'muted';draw()}
function near(X,Y){let best=null,bd=10;for(const L of D.layers)if(on[L.key])for(const it of L.items){const p=it.xy.map(q=>w2s(q[0]-G.x0,q[1]-G.y0));for(let k=0;k<Math.max(1,p.length-1);k++){const a=p[k],b=p[k+1]||a,vx=b[0]-a[0],vy=b[1]-a[1],t=Math.max(0,Math.min(1,((X-a[0])*vx+(Y-a[1])*vy)/(vx*vx+vy*vy||1))),d=Math.hypot(X-a[0]-t*vx,Y-a[1]-t*vy);if(d<bd){bd=d;best=L.label+': '+it.name}}}return best}
function tip(X,Y){const T=$('tip'),c=cellAt(X,Y),o=near(X,Y);if(!o&&(!c||num(c)<0)){T.style.display='none';return}
 T.replaceChildren();if(o){const b=document.createElement('b');b.textContent=o;T.append(b)}
 if(c){const k=num(c),v=document.createElement('div');v.textContent='m, n: '+(c[0]+1)+', '+(c[1]+1)+(LV.length>1?' (level '+(c[2]+1)+')':'');T.append(v);if(k>=0){const u=document.createElement('div');u.textContent=F?F.label+': '+fmt(F.a[k])+(F.a[k]===F.a[k]?' '+F.unit:''):(MASK[mask[k]]||['Mask '+mask[k]])[0];T.append(u)}}
 T.style.display='block';T.style.left=Math.max(4,X+16+T.offsetWidth>W?X-T.offsetWidth-12:X+16)+'px';T.style.top=Math.max(4,Y+16+T.offsetHeight>H?Y-T.offsetHeight-12:Y+16)+'px'}

/* mouse, touch, keyboard */
const pt=new Map();let moved=0;const pos=e=>{const r=cv.getBoundingClientRect();return[e.clientX-r.left,e.clientY-r.top]};
cv.onmousedown=e=>{if(e.button===1)e.preventDefault()};   /* wheel button: no browser autoscroll */
cv.onpointerdown=e=>{if(e.button>1)return;cv.setPointerCapture(e.pointerId);moved=pt.size||e.button===1?99:0;pt.set(e.pointerId,pos(e))};
cv.onpointermove=e=>{const p=pos(e),q=pt.get(e.pointerId);if(!q){tip(...p);return}
 if(pt.size===1){moved+=Math.hypot(p[0]-q[0],p[1]-q[1]);if(moved>=4){cv.classList.add('drag');$('tip').style.display='none';cx-=(p[0]-q[0])/s;cy+=(p[1]-q[1])/s;draw()}pt.set(e.pointerId,p)}
 else if(pt.size===2){const o=[...pt].find(v=>v[0]!==e.pointerId)[1],d0=Math.hypot(q[0]-o[0],q[1]-o[1]),d1=Math.hypot(p[0]-o[0],p[1]-o[1]);cx-=(p[0]-q[0])/2/s;cy+=(p[1]-q[1])/2/s;pt.set(e.pointerId,p);zoom(d1/(d0||1),(p[0]+o[0])/2,(p[1]+o[1])/2)}};
cv.onpointerup=e=>{if(!pt.delete(e.pointerId))return;cv.classList.remove('drag');if(moved<4&&!pt.size)select(cellAt(...pos(e)))};
cv.onpointercancel=e=>{pt.delete(e.pointerId);cv.classList.remove('drag')};cv.onpointerleave=()=>$('tip').style.display='none';
cv.addEventListener('wheel',e=>{e.preventDefault();$('tip').style.display='none';zoom(Math.exp(-Math.max(-300,Math.min(300,e.deltaY*(e.deltaMode?33:1)))*.002),...pos(e))},{passive:false});
cv.onkeydown=e=>{if(e.ctrlKey||e.metaKey||e.altKey)return;const m={ArrowLeft:[-80,0],ArrowRight:[80,0],ArrowUp:[0,80],ArrowDown:[0,-80]}[e.key];if(m){cx+=m[0]/s;cy+=m[1]/s;draw()}else if(e.key==='+'||e.key==='=')zoom(1.5);else if(e.key==='-')zoom(1/1.5);else if(e.key==='0')fit();else return;e.preventDefault()};
$('zi').onclick=()=>zoom(1.6);$('zo').onclick=()=>zoom(1/1.6);$('zf').onclick=fit;

/* panel */
document.title='SFINCS mesh · '+D.name;$('title').textContent=document.title;$('sub').textContent=LV.length>1?`quadtree, cells of ${LV.map(L=>dx/L.f).join(', ')} ${U}`:`${M} × ${N} cells of ${dx} × ${dy} ${U}`;
$('field').append(new Option('Mask','-1'),...D.fields.map((f,k)=>new Option(f.label,k)));
const cnt={};mask.forEach(v=>{cnt[v]=(cnt[v]||0)+1});
function setField(){F=D.fields[+$('field').value]||null;$('scale').hidden=!F;$('maskkey').hidden=!!F;if(F){$('unit').textContent=F.unit;range(false)}else{$('maskkey').replaceChildren(...Object.keys(cnt).map(k=>{const r=document.createElement('div'),i=document.createElement('span'),m=MASK[k]||['Mask '+k,...MASK[1].slice(1)];r.className='chk';r.style.cssText='display:flex;gap:8px;align-items:center;margin-top:6px';i.className='sw';i.style.background=m[dark()?2:1];r.append(i,`${m[0]} (${fmt(cnt[k])})`);return r}));paint()}}
$('field').onchange=setField;$('rview').onclick=()=>range(true);$('rfull').onclick=()=>range(false);
for(const k of['lo','hi'])$(k).onchange=()=>{const a=parseFloat($('lo').value),b=parseFloat($('hi').value);if(b>a){lo=a;hi=b;paint()}else{$('lo').value=lo;$('hi').value=hi}};
for(const k of['mesh','outline','names'])$(k).onchange=draw;
for(const L of D.layers){on[L.key]=true;const l=document.createElement('label'),c=document.createElement('input'),i=document.createElement('span');l.className='chk';c.type='checkbox';c.checked=true;c.onchange=()=>{on[L.key]=c.checked;draw()};i.className='sw '+L.kind;i.style.background=L.color;l.append(c,i,`${L.label} (${L.items.length})`);$('layers').append(l);
 if(L.key!=='bndfile')for(const it of L.items){const b=document.createElement('button'),n=it.xy.length;b.type='button';b.textContent=it.name;b.title=L.label;b.onclick=()=>{const x=it.xy.map(p=>p[0]),y=it.xy.map(p=>p[1]),x0=Math.min(...x),x1=Math.max(...x),y0=Math.min(...y),y1=Math.max(...y);cx=(x0+x1)/2-G.x0;cy=(y0+y1)/2-G.y0;s=Math.min(40/Math.min(dx,dy),.5*Math.min(W,H)/(Math.max(x1-x0,y1-y0)||1e-9));draw()};$('places').append(b)}}
const hint=()=>{$('goto').placeholder=$('gokind').value==='c'?(LV.length>1?'m, n, level':'380, 275'):'x, y'};$('gokind').onchange=hint;hint();
$('goto').onkeydown=e=>{if(e.key!=='Enter')return;const v=$('goto').value.trim().split(/[\s,;]+/).map(Number);let c=null;const cell=$('gokind').value==='c',L=LV[(cell&&v[2]||1)-1];if((v.length===2||cell&&v.length===3)&&v.every(isFinite)&&L){if(!cell)c=cellIn(...w2c(v[0]-G.x0,v[1]-G.y0));else if(v.every(Number.isInteger)){c=at(L,v[0]-1,v[1]-1)?[v[0]-1,v[1]-1,LV.indexOf(L)]:cellIn((v[0]-.5)/L.f,(v[1]-.5)/L.f)}}
 $('msg').textContent=c?'':$('gokind').value==='c'?`Enter m, n from 1, 1 to ${M}, ${N}`+(LV.length>1?' (level 1), or m, n, level.':'.'):'Enter x, y inside the grid.';if(c){const f=LV[c[2]].f;select(c);goCell((c[0]+.5)/f,(c[1]+.5)/f,40*f)}};
const info=[['Active cells',fmt(G.cells)],['Active cell faces (u, v)',fmt(G.uv)]];if(LV.length>1)LV.forEach(L=>info.push([`Cells of ${dx/L.f} ${U}`,fmt(L.n)]));if(!G.geo)info.push(['Active area',fmt(LV.reduce((t,L)=>t+L.n/L.f**2,0)*dx*dy/1e6)+' km²']);info.push(['Origin x0, y0',G.x0+', '+G.y0],['Rotation',G.rot+'°']);if(G.epsg)info.push(['EPSG',G.epsg]);table($('info'),info);
$('theme').onclick=()=>{const t=dark()?'light':'dark';document.documentElement.dataset.theme=t;try{localStorage.setItem('modelvue-theme',t)}catch(e){}lut();if(F)paint();else setField()};
let first=true;new ResizeObserver(()=>{const r=$('stage').getBoundingClientRect(),old=fitS;W=r.width;H=r.height;dpr=window.devicePixelRatio||1;cv.width=Math.round(W*dpr);cv.height=Math.round(H*dpr);const was=Math.abs(s/old-1)<1e-6;calcFit();if(first||was){first=false;fit()}else draw()}).observe($('stage'));
lut();$('field').value=D.fields.length?'0':'-1';setField();select(null);
window.viewer={state:()=>({cx,cy,s,sel,lo,hi}),cellToScreen:(m,n,l=1)=>w2s(...c2w((m-.5)/2**(l-1),(n-.5)/2**(l-1)))};
})().catch(e=>{document.getElementById('sub').textContent='The viewer could not start: '+e.message});
</script></body></html>
'''
