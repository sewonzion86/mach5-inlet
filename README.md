# Three-ramp inlet at Mach 5

[![OpenFOAM v1912](https://github.com/sewonzion86/mach5-inlet/actions/workflows/openfoam.yml/badge.svg)](https://github.com/sewonzion86/mach5-inlet/actions/workflows/openfoam.yml)
[![tests](https://github.com/sewonzion86/mach5-inlet/actions/workflows/tests.yml/badge.svg)](https://github.com/sewonzion86/mach5-inlet/actions/workflows/tests.yml)

An engine that flies at five times the speed of sound has to slow and compress its air with shock waves. This project rebuilds a published two-dimensional inlet, calculates the flow in OpenFOAM, and finds out when the inlet stops working.

**[Draw in the wind tunnel and see the shock waves of this inlet](https://sewonzion86.github.io/#tunnel)**

![Mach number in the started inlet](images/mach_started.png)

## Rebuilding the shape

The published design gives the three ramp angles (7.6°, 7.0° and 9.4°) but not the ramp lengths or the position of the cowl. One condition fixes them all: the three shocks have to meet at the cowl lip.

![Shape of the inlet with the three shocks meeting at the cowl lip](images/shape.png)

`inlet_shocks.py` does this calculation:

```text
ramp   shock angle    Mach   pressure   total pressure
   1       17.2 deg    4.24      2.39        0.936
   2       26.4 deg    3.69      4.80        0.904
   3       37.5 deg    3.09     10.80        0.857
```

| At the duct entry | Hand calculation | Published design | CFD with viscosity |
|---|---:|---:|---:|
| Mach number | 3.09 | 3.09 | 2.99 |
| Pressure ratio | 10.8 | about 11 | 11.0 |

The CFD inlet captures 94% of the ideal air flow.

## When does it unstart?

Closing the exit by 20% changes nothing upstream. Closing it by 40% pushes a shock out in front of the cowl, and the air spills over. A simple limit published by Kantrowitz and Donaldson in 1945 predicts both results.

| Mach number after unstart | Starting limit |
|---|---|
| ![Mach number in the unstarted inlet](images/mach_unstarted.png) | ![Throat area against Mach number with the starting limits](images/starting_limit.png) |

## The four inlets run again on GitHub

After every change to the set-up, a GitHub server calculates all four inlets from scratch and compares them with the report. One takes 20 to 30 minutes.

| Case | Share of the ideal air flow | Mach at the duct entry | Pressure ratio | Total pressure left | Works? |
|---|---:|---:|---:|---:|---|
| `base` | 0.939 | 2.99 | 11.0 | 0.795 | yes |
| `equal`, three ramps of 8° | 0.938 | 3.00 | 10.9 | 0.792 | yes |
| `throttle20`, exit closed by 20% | 0.939 | 3.00 | 10.9 | 0.797 | yes |
| `throttle40`, exit closed by 40% | −0.184 | 0.92 | 32.7 | 0.110 | no |

These are the values of the new runs. The largest difference to the report is one unit in the last digit. A negative share means that air leaves through the front.

## Run it

```bash
pip install -r requirements.txt
python inlet_shocks.py                 # table above, ramp corners and starting limits
python -m pytest -q                    # compares with NACA Report 1135 and the published design
```

The CFD needs OpenFOAM v1912, which is part of the Ubuntu archive:

```bash
sudo apt-get install openfoam
./openfoam/run_inlet.sh base 7.6,7,9.4 0 0.008
python openfoam/compare.py base
```

## Set-up for ANSYS Fluent

`fluent/` holds the same type of inlet from the thesis in which the design was first described: the flow domain as a STEP file, the script that writes it, the [dimensions](fluent/dimensions.png) and all [settings](fluent/setup.md). I use it to study the separation bubble in the duct. That calculation has not converged yet, so there are no results from it on this page.

![Boundary conditions of the Fluent set-up](fluent/boundary_conditions.png)

## What is in this repository

| Path | Content |
|---|---|
| `inlet_shocks.py` | Shock angles, ramp corners, cowl lip and starting limits |
| `test_inlet_shocks.py` | Checks against NACA Report 1135 and the published design |
| `openfoam/make_case.py`, `run_inlet.sh` | Write the OpenFOAM case from the ramp angles and run it |
| `openfoam/results.py`, `compare.py` | Air flow, Mach number and pressures, and the comparison with the report |
| `results/cfd.csv` | The values of the report |
| `cad/three-ramp-inlet.step` | Flow domain as a CAD solid, in millimetres |
| `fluent/` | Geometry, boundary conditions and solver settings for ANSYS Fluent |
| `reports/mach5-inlet-cfd-report.pdf` | The full report |

## Limits

- Two-dimensional flow on one mesh. The runs are short, so the motion after the unstart is not resolved.

---

Sewon Zion S, B.E. Aeronautical Engineering. More projects: [github.com/sewonzion86](https://github.com/sewonzion86)
