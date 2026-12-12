# Kármán Street: CFD of Vortex Shedding Past a Circular Cylinder

I wanted to see the Kármán vortex street for myself, so I simulated 2D flow past a
circular cylinder in Ansys Fluent at four Reynolds numbers (20, 40, 100 and 200) and
checked my numbers against published results. At low Re the wake behind the cylinder
just sits there as two steady bubbles. Somewhere around Re 47 it becomes unstable and
starts shedding vortices from alternate sides, and that is what I wanted to capture
and measure.

What I measured:

- the drag coefficient C_D at all four Reynolds numbers
- the Strouhal number St = fD/U (how often vortices are shed) at Re 100 and 200
- the lift amplitude at Re 200, since the lift swings up and down with each vortex

![Vortex shedding behind the cylinder at Re 200](media/vorticity.gif)  

## Results

All four runs are on the same medium mesh (about 32,000 quad cells).

| Re | Wake | C_D (mine) | C_D (published) | St (mine) | St (published) |
|---:|---|---:|---:|---:|---:|
| 20 | steady | 2.166 | 2.045 [1] | – | – |
| 40 | steady | 1.610 | 1.522 [1] | – | – |
| 100 | vortex shedding | 1.348 | 1.35 [2] – 1.37 [3] | 0.150 | 0.164 [4] – 0.165 [3] |
| 200 | vortex shedding | 1.350 | 1.338 [5] – 1.384 [3] | 0.1995 | 0.180 [4] – 0.194 [5] |

At Re 200 the lift coefficient oscillates with an amplitude of about 0.68.

The same numbers are in [`results/my_results.csv`](results/my_results.csv).

### What I make of it

**Re 100 and 200.** Drag lands inside the published range for both. St at Re 200 is
about 3% above the highest value I found. St at Re 100 is the weak one, about 9% low.
I took the average over t = 44 to 88 s, and looking at the lift history the shedding
hadn't fully settled by then, so I think a longer run would bring it closer. I haven't
done that yet.

**Re 20 and 40.** My drag is about 6% higher than Dennis & Chang's numerical values.
My best guess is blockage: the domain is only 20 diameters wide, so the cylinder
blocks 5% of the channel and the flow has to speed up to get around it, which pushes
the drag up. Interestingly my values are close to Tritton's (1959) experiments.
Widening the domain would test this.

**Mesh.** I made coarse (16k), medium (32k) and fine (62k) meshes, but so far I've
only run the medium one. So I can't claim the results are mesh independent yet.

### Still to do

- run Re 100 on the coarse and fine meshes to check mesh independence
- a wider domain to see if the steady-case drag drops (blockage check)
- a longer Re 100 run so St is taken from fully developed shedding
- a simple dye-in-water experiment to measure the shedding frequency with a phone camera
- eventually, let the cylinder move on a spring to look at flow-induced vibration and lock-in

## How I set it up

- **Software:** Ansys Student 2026 (Fluent), 2D, laminar. Re 20 and 40 solved steady,
  Re 100 and 200 transient.
- **Non-dimensional trick:** I set D = 1 m, U = 1 m/s and density = 1 kg/m³, and
  changed only the viscosity (= 1/Re). The flow only depends on Re, so this is the
  same flow as a small rod in water, and the shedding frequency in Hz is directly
  the Strouhal number.
- **Domain:** 10 D upstream, 30 D downstream, 10 D on each side. Velocity inlet,
  pressure outlet, symmetry on the top and bottom, no-slip wall on the cylinder.
- **Mesh:** Ansys Student here didn't come with the geometry tools, so I built the mesh
  in Gmsh (`mesh/cylinder.geo`) and converted it to Fluent's format with
  `mesh/make_mesh.py`. All cells are quads, with thin cells near the cylinder wall
  and a finer box in the wake where the vortices travel.
- **Transient runs:** time step 0.02 s, second-order in time. I started with a small
  sideways velocity (0.05 m/s) so the symmetric wake would break and start
  shedding sooner instead of waiting for round-off error to do it.
- **Post-processing:** Fluent writes C_D and C_L to report files. A Python script takes
  the mean C_D, the lift amplitude, and gets the shedding frequency from an FFT of
  the lift signal.

Every Fluent setting I used is written down in [`fluent/SETUP.md`](fluent/SETUP.md).

## What's in the repo

```
mesh/cylinder.geo             geometry and mesh sizes (Gmsh)
mesh/make_mesh.py             runs Gmsh and writes a Fluent .msh file
mesh/check_fluent_mesh.py     checks a .msh file (closed cells, normals, area)
mesh/cylinder_*.msh           coarse / medium / fine meshes, ready to read into Fluent
fluent/SETUP.md               all Fluent settings
fluent/report_files/          C_D and C_L histories from Fluent (*.out)
analysis/analyse_forces.py    mean C_D, lift amplitude and St (FFT) from the report files
analysis/compare_results.py   compares my results with the published values
analysis/frames_to_video.py   turns saved Fluent frames into an MP4 / GIF
analysis/reference_data.csv   published values and where they come from
experiment/shedding_from_video.py   for the planned dye experiment (not used yet)
results/my_results.csv        my final numbers
tests/                        checks of the scripts on made-up signals
```

## References

1. Dennis, S.C.R. & Chang, G.-Z. (1970). Numerical solutions for steady flow past a circular cylinder at Reynolds numbers up to 100. *J. Fluid Mech.* 42, 471–489.
2. Henderson, R.D. (1995). Details of the drag curve near the onset of vortex shedding. *Phys. Fluids* 7, 2102.
3. Constant, E. et al. (2017). An immersed boundary method in OpenFOAM: verification and validation. *Computers & Fluids* 157.
4. Williamson, C.H.K. (1996). Vortex dynamics in the cylinder wake. *Annu. Rev. Fluid Mech.* 28, 477–539.
5. Rajani, B.N., Kandasamy, A. & Majumdar, S. (2009). Numerical simulation of laminar flow past a circular cylinder. *Appl. Math. Model.* 33, 1228–1247.

Also mentioned: Tritton, D.J. (1959). Experiments on the flow past a circular cylinder at low Reynolds numbers. *J. Fluid Mech.* 6, 547–567.

