import math, os
import gmsh

ang   = [7.6, 14.6, 24.0]
dx    = [300.0, 184.0, 108.0]
dx_exp, ang_exp = 38.0, 12.1
L     = 1500.0
h     = 50.0
cowl_t, cowl_ang = 9.0, 16.5
x_cowl = 630.0
X0, YB, YT = -250.0, -250.0, 500.0

x = [0.0]; y = [0.0]
for a, d in zip(ang, dx):
    x.append(x[-1] + d); y.append(y[-1] + d * math.tan(math.radians(a)))
x.append(x[-1] + dx_exp); y.append(y[-1] + dx_exp * math.tan(math.radians(ang_exp)))
y_iso = y[-1]
body = list(zip(x, y)) + [(L, y_iso), (L, 0.0)]
y_c0 = y_iso + h
y_c1 = y_c0 + cowl_t
x_c1 = x_cowl + cowl_t / math.tan(math.radians(cowl_ang))
cowl = [(x_cowl, y_c0), (L, y_c0), (L, y_c1), (x_c1, y_c1)]

gmsh.initialize(); gmsh.model.add("inlet")
occ = gmsh.model.occ
def poly(pts):
    p = [occ.addPoint(a, b, 0) for a, b in pts]
    l = [occ.addLine(p[i], p[(i + 1) % len(p)]) for i in range(len(p))]
    return occ.addPlaneSurface([occ.addCurveLoop(l)])
box = poly([(X0, YB), (L, YB), (L, YT), (X0, YT)])
s_body, s_cowl = poly(body), poly(cowl)
out, _ = occ.cut([(2, box)], [(2, s_body), (2, s_cowl)])
occ.synchronize()
gmsh.write(os.path.join(os.path.dirname(os.path.abspath(__file__)), "inlet_2d_fluid_domain.step"))
print("fluid faces:", len(gmsh.model.getEntities(2)), "| isolator wall y =", round(y_iso, 3),
      "| cowl wall y =", round(y_c0, 3), "| cowl top y =", round(y_c1, 3), "| lip x end =", round(x_c1, 2))
for i, (a, b) in enumerate(zip(x, y)): print(f"P{i}: ({a:.3f}, {b:.3f})")
gmsh.finalize()
