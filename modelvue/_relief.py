"""Coloured and shaded heights below a grid: packing for the pages, the script that draws them there at the resolution of each view,
and the same picture for the window."""
from __future__ import annotations

import numpy as np

MAX_PIXELS = 12_000_000         # heights carried at most: size of the page, memory of the browser
STEEPER = 3.0                   # slopes are exaggerated for the light
TERRAIN = [(k / 6, c) for k, c in enumerate(((31, 95, 91), (65, 144, 107), (142, 188, 117), (224, 216, 143),        # low .. high
                                             (200, 155, 92), (143, 96, 65), (242, 235, 228)))]


def palette(n=255):
    at, rgb = np.array([s[0] for s in TERRAIN]), np.array([s[1] for s in TERRAIN], float)
    return np.column_stack([np.interp(np.linspace(0, 1, n), at, rgb[:, k]) for k in range(3)])


PAL = ["#%02x%02x%02x" % tuple(int(round(v)) for v in c) for c in palette()]


def steps(z):
    """-> (whole steps above base as differences along the rows, which pack well; base; step).  65535 is no value."""
    ok = np.isfinite(z)
    base, top = float(z[ok].min()), float(z[ok].max())
    step = max(0.01, (top - base) / 65000)
    v = np.full(z.shape, 65535, np.uint16)
    v[ok] = np.rint((z[ok].astype(np.float64) - base) / step).astype(np.uint16)
    return np.diff(v, axis=1, prepend=np.zeros((len(v), 1), np.uint16)).astype("<u2"), base, step


def light(z, dx, dy):
    """Light from the north-west on heights z (top row first): 1 on flat ground, less in the shade, more on the lit side."""
    down, right = np.gradient(z.astype(np.float32))
    p, q = STEEPER / dx * right, -STEEPER / dy * down                       # slopes to the east and the north
    with np.errstate(invalid="ignore"):
        return np.nan_to_num(np.maximum(0, 1 + (p - q) / np.sqrt(2)) / np.sqrt(1 + p * p + q * q), nan=1.0)


def picture(q, shaded=True):
    """RGBA bytes of a bathymetry_image(), top row first."""
    z = q["z"]
    ok = np.isfinite(z)
    k = np.where(ok, np.clip((np.nan_to_num(z) - q["low"]) / (q["high"] - q["low"]), 0, 1) * 254 + 0.5, 0).astype(np.uint8)
    rgb = palette().astype(np.float32)[k]
    if shaded:
        f = light(z, *q["res"])[..., None].astype(np.float32)
        rgb = np.where(f < 1, rgb * (0.25 + 0.75 * f), rgb + (255 - rgb) * (f - 1) * 0.9)
    return np.dstack([np.rint(rgb).astype(np.uint8), np.where(ok, 255, 0).astype(np.uint8)])


# makeRelief(q, steps): heights and halved copies of them.  drawRelief(): the part in view, sampled for each screen pixel, so the
# detail follows the zoom: averages when far off, and closer by the cells of the raster themselves, each in one colour so that their edges show.
RELIEF_JS = r"""
function makeRelief(q,d){const n=q.w*q.h,z=new Float32Array(n);
  for(let j=0,i=0;j<q.h;j++)for(let e=i+q.w,a=0;i<e;i++){a=(a+d[i])&65535;z[i]=a===65535?NaN:q.base+a*q.step;}
  const all=[{z,w:q.w,h:q.h}];
  for(let a=all[0];Math.max(a.w,a.h)>256;){const w=(a.w+1)>>1,h=(a.h+1)>>1,o=new Float32Array(w*h);
    for(let j=0;j<h;j++)for(let i=0;i<w;i++){let t=0,m=0;
      for(let v=2*j;v<Math.min(2*j+2,a.h);v++)for(let u=2*i;u<Math.min(2*i+2,a.w);u++){const c=a.z[v*a.w+u];if(c===c){t+=c;m++;}}
      o[j*w+i]=m?t/m:NaN;}
    all.push(a={z:o,w,h});}
  return{q,all,pal:q.pal.map(h=>[1,3,5].map(i=>parseInt(h.slice(i,i+2),16)))};}
// Cells of 1.5 pixels and more: one colour each, from its height and the slope to its neighbours; from 10 pixels on with a thin line around
function drawCells(r,cv,ox,oy,kx,ky,shaded,X0,X1,Y0,Y1){const q=r.q,z=r.all[0].z,w=q.w,h=q.h;
  const cells=(a,b,o,k,n)=>Int32Array.from({length:b-a},(_,i)=>Math.max(0,Math.min(n-1,Math.floor((a+i+.5-o)/k))));
  const I=cells(X0,X1,ox,kx,w),J=cells(Y0,Y1,oy,ky,h),i0=I[0],nx=I[I.length-1]-i0+1,row=new Uint32Array(nx),edge=new Uint32Array(nx);
  const g=cv.getContext('2d'),im=g.createImageData(X1-X0,Y1-Y0),o=new Uint32Array(im.data.buffer),span=254/(q.high-q.low);
  const px=@@STEEPER@@/q.res[0],py=@@STEEPER@@/q.res[1],lines=kx/(window.devicePixelRatio||1)>=10;
  const rgb=(u,f)=>(255<<24|Math.round(u[2]*f)<<16|Math.round(u[1]*f)<<8|Math.round(u[0]*f))>>>0;
  const slope=(a,c,b)=>a===a&&b===b?(b-a)/2:a===a?c-a:b===b?b-c:0;
  for(let y=0,last=-1;y<J.length;y++){const j=J[y],start=j!==last;
    if(start){last=j;for(let k=0;k<nx;k++){const i=i0+k,c=j*w+i,v=z[c];if(v!==v){row[k]=edge[k]=0;continue;}
      const u=r.pal[Math.max(0,Math.min(254,Math.round((v-q.low)*span)))];let t=u;
      if(shaded){const p=slope(i?z[c-1]:NaN,v,i<w-1?z[c+1]:NaN)*px,n=slope(j<h-1?z[c+w]:NaN,v,j?z[c-w]:NaN)*py,
          s=Math.max(0,1+(p-n)*Math.SQRT1_2)/Math.sqrt(1+p*p+n*n);
        t=u.map(a=>s<1?a*(.25+.75*s):a+(255-a)*(s-1)*.9);}
      row[k]=rgb(t,1);edge[k]=rgb(t,.8);}}
    const line=lines&&start&&y>0;
    for(let x=0,e=y*I.length;x<I.length;x++,e++)o[e]=(line||lines&&x>0&&I[x]!==I[x-1]?edge:row)[I[x]-i0];}
  g.putImageData(im,X0,Y0);}
// The raster pixel (i,j) begins at ox+kx*i, oy+ky*j on canvas cv, in its own pixels
function drawRelief(r,cv,ox,oy,kx,ky,shaded){const q=r.q,cw=cv.width,ch=cv.height;
  const X0=Math.max(0,Math.floor(ox)),X1=Math.min(cw,Math.ceil(ox+kx*q.w)),Y0=Math.max(0,Math.floor(oy)),Y1=Math.min(ch,Math.ceil(oy+ky*q.h));
  if(X1<=X0||Y1<=Y0)return;
  if(kx>=1.5)return drawCells(r,cv,ox,oy,kx,ky,shaded,X0,X1,Y0,Y1);
  const l=Math.max(0,Math.min(r.all.length-1,Math.floor(Math.log2(1/kx)+.01))),f=2**l,A=r.all[l],nx=X1-X0+2,ny=Y1-Y0+2;
  // four neighbours and their weights (Catmull-Rom) for each column and row, one more on every side for the slopes
  const taps=(n,at,o,k,size)=>{const I=new Int32Array(4*n),G=new Float32Array(4*n);
    for(let i=0;i<n;i++){const p=(at+i-.5-o)/k/f-.5,b=Math.floor(p),t=p-b;
      for(let m=0;m<4;m++)I[4*i+m]=Math.max(0,Math.min(size-1,b-1+m));
      G[4*i]=((2-t)*t-1)*t/2;G[4*i+1]=((3*t-5)*t*t+2)/2;G[4*i+2]=((4-3*t)*t+1)*t/2;G[4*i+3]=(t-1)*t*t/2;}
    return[I,G];};
  const[cx,gx]=taps(nx,X0,ox,kx,A.w),[cy,gy]=taps(ny,Y0,oy,ky,A.h);
  const near=(a,b,c,d,g,i)=>{const u=g[i+1]>=g[i+2]?b:c;if(u!==u)return NaN;               // beside gaps: those that have a value
    let t=0,m=0;if(b===b){t+=b*g[i+1];m+=g[i+1];}if(c===c){t+=c*g[i+2];m+=g[i+2];}return m?t/m:NaN;};
  const first=cy[0],rows=cy[4*ny-1]-first+1,mid=new Float32Array(rows*nx),z=new Float32Array(nx*ny);
  for(let j=0;j<rows;j++){const o=(first+j)*A.w,S=A.z;
    for(let i=0,k=0,e=j*nx;i<nx;i++,k+=4,e++){const a=S[o+cx[k]],b=S[o+cx[k+1]],c=S[o+cx[k+2]],d=S[o+cx[k+3]],t=a*gx[k]+b*gx[k+1]+c*gx[k+2]+d*gx[k+3];
      mid[e]=t===t?t:near(a,b,c,d,gx,k);}}
  for(let j=0,k=0,e=0;j<ny;j++,k+=4){const a=(cy[k]-first)*nx,b=(cy[k+1]-first)*nx,c=(cy[k+2]-first)*nx,d=(cy[k+3]-first)*nx,g0=gy[k],g1=gy[k+1],g2=gy[k+2],g3=gy[k+3];
    for(let i=0;i<nx;i++,e++){const t=mid[a+i]*g0+mid[b+i]*g1+mid[c+i]*g2+mid[d+i]*g3;z[e]=t===t?t:near(mid[a+i],mid[b+i],mid[c+i],mid[d+i],gy,k);}}
  const g=cv.getContext('2d'),im=g.createImageData(X1-X0,Y1-Y0),o=im.data,span=254/(q.high-q.low);
  const steep=@@STEEPER@@*Math.min(2,Math.max(1,(1/kx)**.3)),px=steep*kx/q.res[0]/2,py=steep*ky/q.res[1]/2;       // far off, slopes are averaged away
  for(let j=1,e=0;j<ny-1;j++)for(let i=1,c=j*nx+1;i<nx-1;i++,c++,e+=4){const v=z[c];if(v!==v)continue;
    const u=r.pal[Math.max(0,Math.min(254,Math.round((v-q.low)*span)))];let s=1;
    if(shaded){const p=(z[c+1]-z[c-1])*px,n=(z[c-nx]-z[c+nx])*py;s=Math.max(0,1+(p-n)*Math.SQRT1_2)/Math.sqrt(1+p*p+n*n);if(s!==s)s=1;}
    for(let k=0;k<3;k++)o[e+k]=s<1?u[k]*(.25+.75*s):u[k]+(255-u[k])*(s-1)*.9;o[e+3]=255;}
  g.putImageData(im,X0,Y0);}
""".replace("@@STEEPER@@", str(STEEPER))
