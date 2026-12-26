# ANSYS Fluent set-up

Base case without perforation, after the thesis (Anna University, chapters 3 and 4). The flow domain is `inlet_2d_fluid_domain.step`, in millimetres.

| Setting | Value |
|---|---|
| Solver | density-based, implicit, two-dimensional, steady |
| Flux and gradients | Roe-FDS, least squares cell based |
| Order | second-order upwind for flow, k and omega |
| Courant number | from 0.5 up to 5 |
| Turbulence | k-omega SST first, then Transition SST |
| Air | ideal gas, cp 1006.43 J/(kg K), conductivity 0.0242 W/(m K), 28.966 kg/kmol, Sutherland viscosity (1.716e-5 kg/(m s), 273.11 K, 110.56 K) |
| Operating pressure | 0 Pa |

| Boundary | Type | Values |
|---|---|---|
| Left, top, bottom | pressure far field | 560 Pa, Mach 5, 236.9 K, turbulence intensity 5% |
| Three edges on the right | pressure outlet | 560 Pa, total temperature 1,421.4 K for flow that comes back |
| Body, ramps, cowl | wall | no slip, adiabatic |

**Mesh.** First layer 0.002 mm, 12 layers with a growth of 1.15, 0.5 mm along the wall. Largest skewness 0.856, mean 0.109.

**What to look for.** Plot the wall shear stress in the flow direction along the duct, from x = 0.63 to 1.5 m. The bubble lies between the two places where it changes its sign. The thesis found a length of about 33 mm.

**Status.** The first run had not converged after 500 iterations. No result from it should be used.
