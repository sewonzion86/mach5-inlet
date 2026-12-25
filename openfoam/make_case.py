"""Mesh, boundary conditions and settings of one inlet:

    python make_case.py <name> <ramp angles> <closed part of the exit> <end time in s>
    python make_case.py base 7.6,7,9.4 0 0.008

Writes runs/<name>/ with 66,110 cells and meta.json with all corner points.
"""
import numpy as np, os, sys, json, shutil
from shocks import solve
from scipy.optimize import brentq
def P(v): return np.array(v,float)
def mk(name,ths,zeta,endT,hc=0.058,h=0.05,Liso=0.708,alpha=4.0,Hc=0.95,X0=0.1):
    s,Mi,pi,p0r=solve(ths,hc)
    x1,x2,xl,yl=s
    cum=np.radians(np.cumsum(ths)); th3=cum[2]
    n=lambda t:np.array([-np.sin(t),np.cos(t)]); ax=np.array([np.cos(th3),np.sin(th3)]); nn=n(th3)
    R0=P([0,0]); R1=P([x1,x1*np.tan(cum[0])]); R2=R1+P([x2-x1,(x2-x1)*np.tan(cum[1])])
    L0=P([xl,yl]); Rl=L0-hc*nn
    V={}
    V['A0']=P([-X0,0]);V['R0']=R0;V['R1']=R1;V['R2']=R2;V['Rl']=Rl
    U0=R0+hc*n(cum[0])
    def miter(R,ta,tb):
        nb=n(ta)+n(tb); nb/=np.linalg.norm(nb); return R+hc/np.cos((tb-ta)/2)*nb
    U1=miter(R1,cum[0],cum[1]);U2=miter(R2,cum[1],cum[2])
    V['U0']=U0;V['U1']=U1;V['U2']=U2;V['L0']=L0
    V['B0']=P([-X0,U0[1]]);V['T0']=P([-X0,Hc])
    for i,U in enumerate([U0,U1,U2,L0]): V['W%d'%i]=P([U[0],Hc])
    lc=(hc-h)/np.sin(np.radians(alpha))
    V['Rm']=Rl+lc*ax; V['L1']=L0+lc*P([np.cos(th3-np.radians(alpha)),np.sin(th3-np.radians(alpha))])
    R4=Rl+Liso*ax; C4=R4+h*nn; V['R4']=R4;V['C4']=C4
    Le1,Lt,Le2=0.10,0.03,0.15; zh=zeta*h
    V['Cp']=C4+Le1*ax; V['Rp']=R4+Le1*ax+zh*nn
    V['Ct']=V['Cp']+Lt*ax; V['Rt']=V['Rp']+Lt*ax
    V['Co']=V['Ct']+Le2*ax; V['Ro']=V['Rt']+Le2*ax-zh*nn
    V['E']=V['Co']+0.09*nn; V['TR']=P([V['E'][0]+0.06,Hc])
    names=list(V); idx={k:i for i,k in enumerate(names)}
    dz=0.01
    L=lambda a,b:np.linalg.norm(V[a]-V[b])
    d=0.005; cnt=lambda a,b:max(4,int(round(L(a,b)/d)))
    nh=40; nup=110
    Hup=Hc-L0[1]
    r=brentq(lambda r:1e-3*(r**nup-1)/(r-1)-Hup,1.0001,1.2); eup=r**(nup-1)
    gl="((0.5 0.5 3)(0.5 0.5 0.3333))"
    blocks=[]
    def B(q,n1,n2,gr="1"): blocks.append((q,n1,n2,gr))
    B(['A0','R0','U0','B0'],20,nh,"1 "+gl+" 1")
    B(['B0','U0','W0','T0'],20,nup,"1 %g 1"%eup)
    for i,(a,b) in enumerate([('R0','R1'),('R1','R2'),('R2','Rl')],1):
        ua,ub='U%d'%(i-1),('U%d'%i if i<3 else 'L0')
        n1=cnt(a,b); B([a,b,ub,ua],n1,nh,"1 "+gl+" 1")
        B([ua,ub,'W%d'%i,'W%d'%(i-1)],n1,nup,"1 %g 1"%eup)
    B(['L0','E','TR','W3'],200,nup,"1 %g 1"%eup)
    B(['Rl','Rm','L1','L0'],40,nh,"1 "+gl+" 1")
    B(['Rm','R4','C4','L1'],200,nh,"1 "+gl+" 1")
    B(['R4','Rp','Cp','C4'],34,nh,"1 "+gl+" 1")
    B(['Rp','Rt','Ct','Cp'],10,nh,"1 "+gl+" 1")
    B(['Rt','Ro','Co','Ct'],50,nh,"1 "+gl+" 1")
    face=lambda p,q:"(%d %d %d %d)"%(idx[p],idx[q],idx[q]+len(names),idx[p]+len(names))
    patches={'inlet':[('B0','A0'),('T0','B0')],'top':[('W0','T0'),('W1','W0'),('W2','W1'),('W3','W2'),('TR','W3')],
     'outTop':[('E','TR')],'outlet':[('Ro','Co')],'slipBottom':[('A0','R0')],
     'ramp':[('R0','R1'),('R1','R2'),('R2','Rl')],
     'floor':[('Rl','Rm'),('Rm','R4'),('R4','Rp'),('Rp','Rt'),('Rt','Ro')],
     'cowlIn':[('L1','L0'),('C4','L1'),('Cp','C4'),('Ct','Cp'),('Co','Ct')],'cowlOut':[('L0','E')]}
    case=f"runs/{name}"; shutil.rmtree(case,ignore_errors=True)
    for dd in("0","constant","system"): os.makedirs(f"{case}/{dd}")
    S="\n".join("  (%.8f %.8f 0)"%tuple(V[k]) for k in names)+"\n"+"\n".join("  (%.8f %.8f %g)"%(V[k][0],V[k][1],dz) for k in names)
    bl="\n".join("  hex (%s) (%d %d 1) simpleGrading (%s)"%(" ".join(str(idx[q]) for q in qd)+" "+" ".join(str(idx[q]+len(names)) for q in qd),n1,n2,gr) for qd,n1,n2,gr in blocks)
    pt=""
    for pn,ed in patches.items():
        t={"slipBottom":"symmetryPlane","ramp":"wall","floor":"wall","cowlIn":"wall","cowlOut":"wall"}.get(pn,"patch")
        pt+=f"  {pn}\n  {{\n    type {t};\n    faces\n    (\n"+"\n".join("      "+face(a,b_) for a,b_ in ed)+"\n    );\n  }\n"
    FF=lambda c,o:f"FoamFile\n{{ version 2.0; format ascii; class {c}; object {o}; }}\n"
    open(f"{case}/system/blockMeshDict","w").write(FF("dictionary","blockMeshDict")+f"convertToMeters 1;\nvertices\n(\n{S}\n);\nblocks\n(\n{bl}\n);\nedges ();\nboundary\n(\n{pt});\nmergePatchPairs ();\n")
    pinf,Tinf,Uinf=560.,236.9,1542.8
    k0=1.5*(0.001*Uinf)**2; w0=np.sqrt(k0)/(0.5477*0.01)
    def fld(cls,obj,dim,val,bc):
        return FF(cls,obj)+f"dimensions {dim};\ninternalField uniform {val};\nboundaryField\n{{\n"+bc+"}\n"
    walls=lambda s_:"".join(f"  {w} {{ {s_} }}\n" for w in("ramp","floor","cowlIn","cowlOut"))
    far=("inlet","top","outTop")
    farb=lambda s_:"".join(f"  {w} {{ {s_} }}\n" for w in far)
    sym="  slipBottom { type symmetryPlane; }\n  frontAndBack { type empty; }\n"
    outl=lambda s_:f"  outlet {{ {s_} }}\n"
    open(f"{case}/0/p","w").write(fld("volScalarField","p","[1 -1 -2 0 0 0 0]",pinf,farb(f"type freestreamPressure; supersonic true; freestreamValue uniform {pinf};")+walls("type zeroGradient;")+outl("type zeroGradient;")+sym))
    open(f"{case}/0/T","w").write(fld("volScalarField","T","[0 0 0 1 0 0 0]",Tinf,farb(f"type inletOutlet; inletValue uniform {Tinf}; value uniform {Tinf};")+walls("type zeroGradient;")+outl("type zeroGradient;")+sym))
    open(f"{case}/0/U","w").write(fld("volVectorField","U","[0 1 -1 0 0 0 0]",f"({Uinf} 0 0)",farb(f"type freestreamVelocity; freestreamValue uniform ({Uinf} 0 0);")+walls("type noSlip;")+outl("type zeroGradient;")+sym))
    open(f"{case}/0/k","w").write(fld("volScalarField","k","[0 2 -2 0 0 0 0]",k0,farb(f"type inletOutlet; inletValue uniform {k0}; value uniform {k0};")+walls(f"type kqRWallFunction; value uniform {k0};")+outl("type zeroGradient;")+sym))
    open(f"{case}/0/omega","w").write(fld("volScalarField","omega","[0 0 -1 0 0 0 0]",w0,farb(f"type inletOutlet; inletValue uniform {w0}; value uniform {w0};")+walls(f"type omegaWallFunction; value uniform {w0};")+outl("type zeroGradient;")+sym))
    open(f"{case}/0/nut","w").write(fld("volScalarField","nut","[0 2 -1 0 0 0 0]",k0/w0,farb("type calculated; value uniform 0;")+walls("type nutkWallFunction; value uniform 0;")+outl("type calculated; value uniform 0;")+sym))
    open(f"{case}/0/alphat","w").write(fld("volScalarField","alphat","[1 -1 -1 0 0 0 0]",0,farb("type calculated; value uniform 0;")+walls("type compressible::alphatWallFunction; Prt 0.85; value uniform 0;")+outl("type calculated; value uniform 0;")+sym))
    open(f"{case}/constant/thermophysicalProperties","w").write(FF("dictionary","thermophysicalProperties")+"""thermoType { type hePsiThermo; mixture pureMixture; transport sutherland; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }
mixture { specie { molWeight 28.96; } thermodynamics { Cp 1005; Hf 0; } transport { As 1.458e-6; Ts 110.4; } }
""")
    open(f"{case}/constant/turbulenceProperties","w").write(FF("dictionary","turbulenceProperties")+"simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")
    open(f"{case}/system/fvSchemes","w").write(FF("dictionary","fvSchemes")+"""fluxScheme Kurganov;
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(tauMC) Gauss linear; "div\\(phi,(k|omega)\\)" Gauss upwind; "div\\(\\(\\(rho\\*nuEff\\)\\*dev2\\(T\\(grad\\(U\\)\\)\\)\\)\\)" Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; reconstruct(rho) vanLeer; reconstruct(U) vanLeerV; reconstruct(T) vanLeer; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
""")
    open(f"{case}/system/fvSolution","w").write(FF("dictionary","fvSolution")+"""solvers { "(rho|rhoU|rhoE)" { solver diagonal; } U { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-09; relTol 0; } "(e|h)" { $U; tolerance 1e-10; relTol 0; } "(k|omega)" { $U; tolerance 1e-09; relTol 0; } }
""")
    open(f"{case}/system/controlDict","w").write(FF("dictionary","controlDict")+f"""application rhoCentralFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {endT};
deltaT 1e-8; writeControl adjustableRunTime; writeInterval {endT/4};
purgeWrite 0; writeFormat ascii; writePrecision 8; timeFormat general; timePrecision 8;
runTimeModifiable no; adjustTimeStep yes; maxCo 0.4; maxDeltaT 1e-5;
""")
    open(f"{case}/system/decomposeParDict","w").write("FoamFile{version 2.0;format ascii;class dictionary;object decomposeParDict;}\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n ( 2 1 1 ); delta 0.001; }\n")
    ncell=sum(n1*n2 for _,n1,n2,_ in blocks)
    json.dump(dict(V={k:list(map(float,v)) for k,v in V.items()},ths=ths,zeta=zeta,hc=hc,h=h,yl=float(yl),xl=float(xl),Mi=Mi,pi=pi,p0r=p0r),open(f"{case}/meta.json","w"))
    print(name,"cells",ncell,"xl,yl",xl,yl,"E",V['E'],"TR",V['TR'])
if __name__=="__main__":
    mk(sys.argv[1],[float(x) for x in sys.argv[2].split(",")],float(sys.argv[3]),float(sys.argv[4]))
