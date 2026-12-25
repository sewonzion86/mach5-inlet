"""Fill the duct with air at rest and everything else with the oncoming air:  python start_field.py runs/base"""
import sys,json,re,numpy as np,subprocess,os
FOAM=os.environ.get("FOAM_BASHRC","/usr/share/openfoam/etc/bashrc")
case=sys.argv[1]; m=json.load(open(f"{case}/meta.json")); V={k:np.array(v) for k,v in m['V'].items()}
th=np.radians(sum(m['ths'])); ax=np.array([np.cos(th),np.sin(th)]); nn=np.array([-np.sin(th),np.cos(th)])
subprocess.run(f"source {FOAM} >/dev/null 2>&1; cd {case}; rm -rf VTK; foamToVTK -time 0 -fields '(p)' >/dev/null 2>&1",shell=True,executable="/bin/bash")
import pyvista as pv,glob
mesh=pv.read(glob.glob(f"{case}/VTK/*_0/internal.vtu")[0]) if glob.glob(f"{case}/VTK/*_0/internal.vtu") else pv.read(glob.glob(f"{case}/VTK/*/internal.vtu")[0])
C=mesh.cell_centers().points
rel=C[:,:2]-V['Rl']; s=rel@ax; t=rel@nn
duct=(s>0)&(t<m['hc']+0.0005)&(t>-0.001)
print("duct cells",duct.sum(),"of",len(C))
U=np.zeros((len(C),3)); U[~duct,0]=1542.8
body="\n".join("(%g %g 0)"%(u[0],u[1]) for u in U)
f=open(f"{case}/0/U").read()
f=re.sub(r"internalField\s+uniform \([^)]*\);",f"internalField nonuniform List<vector>\n{len(C)}\n(\n{body}\n);",f,count=1)
open(f"{case}/0/U","w").write(f)
