# Vortex shedding behind a circular cylinder (Ansys Fluent)

When fluid flows past a cylinder fast enough, the wake stops being steady and
vortices start peeling off from alternate sides: the Kármán vortex street.
This project simulates that flow in Ansys Fluent at Reynolds numbers from 20
to 200 and checks the results against published data:

- **Strouhal number** St = f D / U (how often vortices are shed)
- **Drag coefficient** C_D
- a **mesh check**: the same case on three meshes, to show that the answer
  doesn't depend on the mesh

Optional extension: a simple dye-in-a-tray experiment filmed on a phone,
used to measure the shedding frequency in real water.

<!-- put your vorticity animation here: ![wake](results/wake_re100.gif) -->

## Results

_Fill in as the runs finish. `analysis/compare_results.py` prints this table._

| Re | St (mine) | St (published) | C_D (mine) | C_D (published) |
|---:|---:|---:|---:|---:|
| 20 | steady | – | | ≈ 2.05 |
| 40 | steady | – | | ≈ 1.52 |
| 100 | | ≈ 0.164 | | ≈ 1.35 |
| 200 | | ≈ 0.18–0.19 | | ≈ 1.34–1.38 |

Mesh check at Re = 100: St changed by __ % and C_D by __ % between the medium
and fine meshes.

## How it was done

- **Software:** Ansys Student 2026 (Fluent), 2D, laminar, transient.
- **Setup:** D = 1 m, U = 1 m/s, density 1 kg/m³, viscosity = 1/Re. The flow
  depends only on Re, so this is the same flow as a small rod in water.
- **Domain:** 10 D upstream, 30 D downstream, 10 D to each side.
- **Mesh:** made with Gmsh (`mesh/cylinder.geo`) and converted to Fluent's
  format by `mesh/make_mesh.py`. The cells are all quadrilaterals, with thin
  boundary-layer cells on the cylinder and a finer box in the wake. There are
  three levels: coarse (16k cells), medium (32k) and fine (62k).
- All settings are listed in [`fluent/SETUP.md`](fluent/SETUP.md).

## Repository

```
mesh/cylinder.geo             geometry + mesh sizes (Gmsh)
mesh/make_mesh.py             runs Gmsh and writes a Fluent .msh file
mesh/check_fluent_mesh.py     sanity check of a .msh file (closed cells, normals, area)
mesh/cylinder_*.msh           ready-made coarse / medium / fine meshes
fluent/SETUP.md               every Fluent setting used
fluent/report_files/          Cd and Cl histories written by Fluent (*.out)
analysis/analyse_forces.py    mean Cd, lift amplitude and St (by FFT) from one report file
analysis/compare_results.py   comparison with published data + the mesh check
analysis/reference_data.csv   published values and their sources
experiment/shedding_from_video.py   (optional) shedding frequency from a phone video
results/                      plots and my_results.csv
tests/                        checks of the scripts on made-up data
```

## Running the analysis

```bash
pip install -r requirements.txt
python analysis/analyse_forces.py fluent/report_files/re100_medium.out
# copy the printed St and Cd into results/my_results.csv, then:
python analysis/compare_results.py
```

## References

- Williamson, C.H.K. (1996). Vortex dynamics in the cylinder wake. *Annu. Rev. Fluid Mech.* 28, 477–539.
- Williamson, C.H.K. (1988). Defining a universal and continuous Strouhal–Reynolds number relationship for the laminar vortex shedding of a circular cylinder. *Phys. Fluids* 31, 2742.
- Dennis, S.C.R. & Chang, G.-Z. (1970). Numerical solutions for steady flow past a circular cylinder at Reynolds numbers up to 100. *J. Fluid Mech.* 42, 471–489.
- Henderson, R.D. (1995). Details of the drag curve near the onset of vortex shedding. *Phys. Fluids* 7, 2102.

## Acknowledgements

I wrote the analysis scripts with help from an AI assistant (Claude). I set
up, ran and checked the simulations and the analysis myself.

## License

MIT
