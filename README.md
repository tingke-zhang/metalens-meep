# Metalens design in Meep

Design a flat lens made of TiO₂ nanopillars and check in simulation that it focuses light as theory predicts. All simulations use [Meep](https://meep.readthedocs.io/), a free FDTD solver.

The reference design is the polarization-insensitive TiO₂ metalens of Khorasaninejad et al., *Nano Lett.* 16, 7229 (2016).

## Status

| Step | Status |
|---|---|
| 1. Single-pillar library (phase and transmission vs. diameter) | Done |
| 2. Small 2D lens: focal length, spot size, efficiency | Done |
| 3. Next study (to be decided) | Planned |

## Step 2: a 2D metalens that focuses

<img src="lens2d_field.png" alt="Light intensity after the lens" width="420">

A 20 µm wide lens made of 80 TiO₂ ridges, designed for a focal length of 10 µm (NA 0.707) at 532 nm and simulated in 2D:

| Quantity | Simulated | Target or reference |
|---|---|---|
| Focal length | 9.93 µm | 10.00 µm design (−0.7%) |
| Spot FWHM | 310 nm | 333 nm, 2D diffraction limit (0.443 λ/NA) |
| Focusing efficiency (power within 3 × FWHM) | 71.3% | Reference paper: 60% measured at NA 0.85 |
| Power reaching the focal plane | 86.3% | |

![Lens layout, intensity along the axis, and focal spot](lens2d_focus.png)

**Why a separate library.** In 2D each element is a ridge that is infinitely long in z, not a round pillar, so its phase and transmission differ from the 3D library in Step 1. The 2D ridge library ([`ridge_library.csv`](ridge_library.csv), [plot](ridge_library.png)) uses widths of 30–220 nm at the same 600 nm height and 250 nm period. Ridges with transmission of at least 0.75 cover **1.13 × 2π** of phase, and T + R = 1.000 for every width.

**Design.** Each ridge gets the phase of an ideal lens, φ(x) = −(2π/λ)(√(x² + f²) − f), wrapped to one 2π cycle, and the library width closest to that phase on the wrapped circle is chosen. The largest phase error over the lens is 0.025 × 2π.

**Notes and limits.**
- The spot is 7% narrower than the 333 nm limit. That limit assumes a uniformly lit aperture; this lens transmits unevenly near its edges, which narrows the main lobe and raises the side lobes, as the focal-spot plot shows.
- The narrowest ridges and gaps are about 30 nm, which would be hard to fabricate. This is a simulation idealization.
- A 2D lens focuses to a line, not a point, so these numbers are not directly comparable with a 3D lens.

## Step 1: single-pillar library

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

python lens2d.py library  # 2D ridge library -> ridge_library.csv and .png
python lens2d.py lens     # designs and simulates the lens -> lens2d_results.txt and the two lens2d_*.png plots
```

On an Apple-silicon MacBook Air, `lens2d.py library` takes about 1 minute and `lens2d.py lens` about 2 minutes. The pillar sweep takes a few minutes. Parameters are at the top of each script. If you change the period or resolution, keep `PERIOD × RESOLUTION` an integer, or Meep will silently round the cell size.

## How the simulation works

1. A plane wave polarized along x enters from the glass side.
2. The cell is one period wide in x and y with periodic boundaries, so it models an infinite array of identical pillars. Mirror symmetry cuts the work by four.
3. Absorbing layers (PML) sit at the top and bottom.
4. Transmitted and reflected power are measured on planes above and below the pillar and divided by the incident power from a glass-only run.
5. Phase is the averaged transmitted field compared with the same plane above bare glass.

For the 2D lens (`lens2d.py`):

1. The ridge library is built the same way, in a 2D cell one period wide, with the electric field along the ridges.
2. The full lens sits in a larger cell with absorbing layers on all sides. A pulse from the glass side covers the design wavelength.
3. A near-to-far-field transform records the fields just above the ridges and projects them along the axis and across the focal plane.
4. Efficiency is the power flowing through a window three FWHM wide at the focal plane, divided by the incident power from a glass-only run.

## References

1. M. Khorasaninejad et al., "Polarization-insensitive metalenses at visible wavelengths," *Nano Lett.* 16, 7229 (2016).
2. M. Khorasaninejad et al., "Metalenses at visible wavelengths," *Science* 352, 1190 (2016).
3. Meep documentation and its [metasurface lens example](https://nbviewer.org/github/NanoComp/meep/blob/devel/python/examples/metasurface_lens.ipynb).
