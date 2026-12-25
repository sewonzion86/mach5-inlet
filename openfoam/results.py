"""Air flow, Mach number and pressure at five stations of a finished run, with contour pictures:  python results.py base

Writes out/<name>.json, out/<name>_contours.png and out/<name>_wallp.png.
"""
import sys,json,glob,re,os,subprocess,numpy as np,pyvista as pv
FOAM=os.environ.get("FOAM_BASHRC","/usr/share/openfoam/etc/bashrc"); os.makedirs("out",exist_ok=True)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
name=sys.argv[1]; case=f"runs/{name}"; m=json.load(open(f"{case}/meta.json")); V={k:np.array(v) for k,v in m['V'].items()}
pinf,Tinf,Uinf=560.,236.9,1542.8; R=287.0;g=1.4; rinf=pinf/(R*Tinf); p0inf=pinf*(1+0.2*25)**3.5
times=sorted([float(x) for x in subprocess.run(f"ls {case}",shell=True,capture_output=True,text=True).stdout.split() if re.match(r"^[0-9.]+(e-?[0-9]+)?$",x) and float(x)>0])
def load(t):
    ts=("%g"%t)
    subprocess.run(f"source {FOAM} >/dev/null 2>&1; cd {case}; rm -rf VTK; foamToVTK -time {ts} -fields '(p T U)' >/dev/null 2>&1",shell=True,executable="/bin/bash")
    f=glob.glob(f"{case}/VTK/*/internal.vtu"); f=[x for x in f if not x.endswith("_0/internal.vtu")] or f
    me=pv.read(f[-1]).cell_data_to_point_data(); return me
th=np.radians(sum(m['ths'])); ax=np.array([np.cos(th),np.sin(th)]); nn=np.array([-np.sin(th),np.cos(th)])
def line(a,b,n=240):
    ts=np.linspace(0.002,0.998,n); P=np.array([a+(b-a)*t for t in ts]); return P,np.linalg.norm(b-a)
def station(me,a,b):
    P,Ln=line(a,b); pts=pv.PolyData(np.c_[P,np.full(len(P),0.005)]); s=pts.sample(me)
    p=s['p'];T=s['T'];U=s['U'][:,:2]; ok=s['vtkValidPointMask']>0
    rho=p/(R*T); un=U@ax; M=np.linalg.norm(U,axis=1)/np.sqrt(g*R*T); p0=p*(1+0.2*M**2)**3.5
    w=(rho*un)[ok]; dl=Ln/len(P)
    mdot=float(np.sum(w)*dl)
    mw=lambda q:float(np.sum(q[ok]*w)/np.sum(w))
    return dict(mdot=mdot,M=mw(M),p_ratio=mw(p)/pinf,p0_ratio=mw(p0)/p0inf,T=mw(T),T0=mw(T*(1+0.2*M**2)))
def run(t):
    me=load(t); out=dict(time=t)
    out['capture']=station(me,V['Rl'],V['L0'])
    out['throat_in']=station(me,V['Rm'],V['L1'])
    out['iso_mid']=station(me,(V['Rm']+V['R4'])/2,(V['L1']+V['C4'])/2)
    out['iso_exit']=station(me,V['R4'],V['C4'])
    out['outlet']=station(me,V['Ro'],V['Co'])
    ideal=rinf*Uinf*m['yl']; out['ideal_mdot']=ideal; out['capture_ratio']=out['capture']['mdot']/ideal
    return out,me
res=[];
for t in times[-3:]:
    r,me=run(t); res.append(r)
out,me=run(times[-1]); out['history']=res
json.dump(out,open(f"out/{name}.json","w"),indent=1)
x=me.points[:,0];y=me.points[:,1]; U=me['U'][:,:2]; T=me['T'];p=me['p']; rho=p/(R*T)
M=np.linalg.norm(U,axis=1)/np.sqrt(g*R*T)
import matplotlib.tri as mtri
msk=me.points[:,2]<1e-9; xs,ys=x[msk],y[msk]
tri=mtri.Triangulation(xs,ys)
def hole(xc,yc):
    L0=V['L0'];E=V['E'];Co=V['Co']; poly=np.array([V['L0'],V['L1'],V['C4'],V['Cp'],V['Ct'],V['Co'],V['E']])
    from matplotlib.path import Path
    return Path(poly).contains_points(np.c_[xc,yc])
tc=np.c_[xs[tri.triangles].mean(1),ys[tri.triangles].mean(1)]
tr=tri.triangles; el=np.max(np.hypot(xs[tr]-np.roll(xs[tr],1,1),ys[tr]-np.roll(ys[tr],1,1)),1)
tri.set_mask(hole(tc[:,0],tc[:,1])|(el>0.06))
def pan(ax_,f,title,cmap,lv,cb):
    c=ax_.tricontourf(tri,f[msk],levels=lv,cmap=cmap,extend="both"); ax_.set_title(title,fontsize=10); ax_.set_aspect("equal")
    body=[V[k] for k in('R0','R1','R2','Rl','R4','Rp','Rt','Ro')]+[np.array([V['Ro'][0],-0.05]),np.array([0,-0.05])]
    ax_.fill([b[0] for b in body],[b[1] for b in body],color="0.35",zorder=5)
    cw=[V[k] for k in('L0','L1','C4','Cp','Ct','Co','E')]
    ax_.fill([b[0] for b in cw],[b[1] for b in cw],color="0.35",zorder=5)
    ax_.set_xlim(-0.05,1.8);ax_.set_ylim(-0.02,0.95)
    plt.colorbar(c,ax=ax_,label=cb,fraction=0.025,pad=0.01)
fig,axs=plt.subplots(3,1,figsize=(11,14))
pan(axs[0],M,f"Mach number  ({name})",'turbo',np.linspace(0,5.2,53),"M")
pan(axs[1],p/pinf,"Static pressure p/p_inf",'inferno',np.linspace(0,40,81),"p/p_inf")
xi=np.linspace(-0.05,1.8,1300);yi=np.linspace(-0.02,0.95,700); XI,YI=np.meshgrid(xi,yi)
from scipy.interpolate import LinearNDInterpolator
rh=LinearNDInterpolator(np.c_[xs,ys],rho[msk],fill_value=np.nan)(XI,YI)
gy,gx=np.gradient(rh,yi,xi); gm=np.hypot(gx,gy); sch=np.exp(-12*gm/np.nanpercentile(gm,99.5))
axs[2].imshow(sch,extent=[xi[0],xi[-1],yi[0],yi[-1]],origin="lower",cmap="gray",vmin=0,vmax=1,aspect="equal"); axs[2].set_title("Numerical schlieren (density gradient)",fontsize=10)
for a in axs:
    a.set_ylabel("y [m]")
axs[2].set_xlabel("x [m]")
plt.tight_layout(); plt.savefig(f"out/{name}_contours.png",dpi=110); plt.close()
fig,ax_=plt.subplots(figsize=(9,4))
def wall(a,b,off,lab):
    P,Ln=line(a,b,300); P=P+off; pts=pv.PolyData(np.c_[P,np.full(len(P),0.005)]); s=pts.sample(me); ss=np.linspace(0,Ln,300)
    return ss,s['p']/pinf
ss,pp=wall(V['Rl'],V['Ro'],0.0006*nn,""); ax_.plot(ss,pp,label="floor (isolator+exit)",color="C0")
segs=[(V['L0'],V['L1']),(V['L1'],V['C4']),(V['C4'],V['Co'])]
X=[];PP=[];s0=0
for a_,b_ in segs:
    d_=(b_-a_)/np.linalg.norm(b_-a_); nl=np.array([-d_[1],d_[0]])
    P_,Ln_=line(a_,b_,150); P_=P_-0.0006*nl
    pts=pv.PolyData(np.c_[P_,np.full(len(P_),0.005)]); sp=pts.sample(me)['p']/pinf
    X+=list(s0+np.linspace(0,Ln_,150)); PP+=list(sp); s0+=Ln_
ax_.plot(np.array(X)*1.0,PP,label="cowl inner wall",color="C1")
ax_.axhline(m['pi'],ls="--",color="k",lw=0.8,label="inviscid p_i/p_inf = %.2f"%m['pi'])
ax_.set_xlabel("distance along duct from capture plane [m]");ax_.set_ylabel("p/p_inf");ax_.legend();ax_.grid(alpha=.3);ax_.set_title("Wall pressure, "+name)
plt.tight_layout();plt.savefig(f"out/{name}_wallp.png",dpi=110)
print(json.dumps({k:out[k] for k in('time','capture','throat_in','iso_exit','outlet','ideal_mdot','capture_ratio')},indent=1))
