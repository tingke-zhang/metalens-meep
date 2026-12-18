# Metalens design in Meep

Design a flat lens made of TiO₂ nanopillars and check in simulation that it focuses light as theory predicts. All simulations use [Meep](https://meep.readthedocs.io/), a free FDTD solver.

The reference design is the polarization-insensitive TiO₂ metalens of Khorasaninejad et al., *Nano Lett.* 16, 7229 (2016).

## Status

| Step | Status |
|---|---|
| 1. Single-pillar library (phase and transmission vs. diameter) | Done |
| 2. Small lens: focal length, spot size, efficiency | Next |
| 3. Reproduce a figure from the reference paper | Planned |

## Result so far

Single TiO₂ pillars on glass, simulated in 3D at 532 nm with periodic boundaries:

| Parameter | Value | Source |
|---|---|---|
| Pillar height | 600 nm | Reference paper |
| Period | 250 nm | Reference paper |
| Diameter | 80–230 nm, 10 nm steps | Paper uses 100–220 nm |
| TiO₂ index | 2.42, lossless | Assumed; the paper gives no value |
| Substrate index | 1.46 | Glass |

- Diameters of 100–220 nm cover **1.07 × 2π** of phase with **at least 89%** transmission.
- At 230 nm, transmission drops to 72% and the phase jumps, so that pillar is not used.
- Between 210 and 220 nm the phase changes about twice as fast as elsewhere, so pillars there are sensitive to small size errors.

![Phase and transmission against diameter](pillar_library.png)

Raw data: [`pillar_library.csv`](pillar_library.csv) (phase in units of 2π, relative to bare glass).

### Checks

- **Energy conservation:** T + R = 1.000 for every diameter.
- **Grid convergence** (160 nm pillar):

| Resolution (points/µm) | T | Phase / 2π |
|---|---|---|
| 40 | 0.957 | 0.603 |
| 80 | 0.953 | 0.588 |
| 120 | 0.954 | 0.586 |

Resolution 80 is used for the sweep.

## How to run

Meep runs on macOS and Linux. On Windows, use WSL.

```bash
conda env create -f environment.yml
conda activate mp

python pillar.py          # one pillar, with the energy check
python pillar.py check    # same pillar at three resolutions
python pillar.py sweep    # writes pillar_library.csv and pillar_library.png
```

The sweep takes a few minutes on a laptop. Parameters are at the top of `pillar.py`. If you change the period or resolution, keep `PERIOD × RESOLUTION` an integer, or Meep will silently round the cell size.

## How the simulation works

1. A plane wave polarized along x enters from the glass side.
2. The cell is one period wide in x and y with periodic boundaries, so it models an infinite array of identical pillars. Mirror symmetry cuts the work by four.
3. Absorbing layers (PML) sit at the top and bottom.
4. Transmitted and reflected power are measured on planes above and below the pillar and divided by the incident power from a glass-only run.
5. Phase is the averaged transmitted field compared with the same plane above bare glass.

## References

1. M. Khorasaninejad et al., "Polarization-insensitive metalenses at visible wavelengths," *Nano Lett.* 16, 7229 (2016).
2. M. Khorasaninejad et al., "Metalenses at visible wavelengths," *Science* 352, 1190 (2016).
3. Meep documentation and its [metasurface lens example](https://nbviewer.org/github/NanoComp/meep/blob/devel/python/examples/metasurface_lens.ipynb).
