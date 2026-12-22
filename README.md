# Metalens design in Meep

Design a flat lens made of TiO₂ nanopillars and check in simulation that it focuses light as theory predicts, then measure what it does to femtosecond pulses. All simulations use [Meep](https://meep.readthedocs.io/), a free FDTD solver.

The reference design is the polarization-insensitive TiO₂ metalens of Khorasaninejad et al., *Nano Lett.* 16, 7229 (2016).

## Main results

<img src="lens2d_field.png" alt="Light intensity after the 2D lens, converging to the focus" width="420">

- **The lens focuses as designed.** A 20 µm wide 2D lens (NA 0.71, 532 nm) focuses at 9.93 µm against a 10.00 µm design, to a spot at the diffraction limit, with 71% efficiency.
- **It stretches femtosecond pulses, and more so as it grows.** Light from the edge reaches the focus late. Full-wave simulations of round lenses up to 200 µm confirm an ideal-lens model; for a 1 mm lens that model predicts that a 100 fs pulse keeps only 20% of its peak intensity.
- **The nanostructures can barely correct it.** They offer about 3 fs of extra delay, close to what their thickness allows, while the 20 µm lens already needs 13.8 fs.

## Status

| Step | Status |
|---|---|
| 1. Single-pillar library (phase and transmission vs. diameter) | Done |
| 2. Small 2D lens: focal length, spot size, efficiency | Done |
| 3. Femtosecond pulses: chromatic focal shift, pulse stretching, compensation | Done |
| 4. Round lens: full-wave check of the pulse stretching, 20–200 µm | Done |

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

## Step 2: a 2D metalens that focuses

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

## Step 3: what the lens does to a femtosecond pulse

Multiphoton microscopy relies on pulses of about 100 fs. A metalens bends light by diffraction, so light through the edge of the lens travels farther to the focus than light through the centre and arrives later, while a glass lens would delay the centre to compensate. For this lens the edge ray is late by (√(R² + f²) − f)/c = **13.8 fs**. This is the "propagation time difference" Bor described for lenses in 1989; this step measures it for a metalens.

**Method.** One broadband Meep run of the Step 2 lens (443–665 nm, 121 frequencies) gives the lens's spectral response at the focus, from which the output for any input pulse follows by Fourier transform. The results are compared with an ideal "dispersionless" metalens (same aperture, same phase profile at every wavelength), computed from the Rayleigh–Sommerfeld integral.

**Results for the 20 µm lens (Meep):**

- The focal length falls from 12.6 µm at 443 nm to 7.1 µm at 665 nm (−0.025 µm per nm near 532 nm). Meep follows the ideal lens to within about 0.1 µm; the paraxial formula f₀λ₀/λ is off by up to 0.9 µm at this NA.
- A 10 fs pulse leaves the focus 12.4 fs long (ideal lens: 12.1 fs). A 100 fs pulse is unchanged.
- The real ridges add little to what the ideal lens already does, so the stretching comes from the lens geometry, not from the TiO₂ meta-atoms.

**Scaling to real lens sizes (ideal lens, NA 0.707, 532 nm).** The edge-ray delay grows in proportion to the diameter, so real metalenses, which are hundreds of µm to mm across, behave very differently:

![Pulse length and peak intensity at focus against lens diameter](pulse2d_scaling.png)

| Diameter | Edge-ray delay | 100 fs pulse at focus (round lens) | Peak intensity |
|---|---|---|---|
| 20 µm | 14 fs | 100 fs | 1.00 |
| 200 µm | 138 fs | 125 fs | 0.81 |
| 1 mm | 691 fs | 594 fs | 0.20 |

A round lens stretches the pulse much more than the 2D model suggests: in 3D the outer rings carry most of the area, and so most of the light, whereas in 2D the central rays dominate and the extra length goes into a weak tail.

**Can the meta-atoms undo it?** Compensating means giving the centre of the lens extra group delay (a ridge that holds a short pulse back for longer) while keeping the right phase. The Step 2 lens would need 13.8 fs of group-delay range.

| Elements (600 nm tall unless noted) | Group-delay range | Largest lens it could fully compensate (NA 0.707) |
|---|---|---|
| Single ridges, 600 nm | 2.3 fs | 3.3 µm |
| Single ridges, 1000 nm | 3.3 fs | 4.7 µm |
| Single ridges and ridge pairs, 600 nm | 3.3 fs | 4.7 µm |

These ranges are upper bounds, because at any given phase only part of the range is available ([plot](comp_library.png)). For scale, a solid TiO₂ layer of the same thickness delays a pulse by (n − 1)H/c = 2.8 fs, so the meta-atoms cannot do much better than their thickness allows.

A lens built from single ridges and pairs, chosen to hold the centre back as far as the library allows, was simulated in Meep. A 10 fs pulse leaves its focus 11.8 fs long instead of 12.4 fs, and peak intensity rises from 0.80 to 0.84 ([plot](comp_pulse.png)). Partial compensation works, but only by a few percent at this lens size, and less for larger lenses. Ridge pairs also need 30 nm gaps, which would be hard to fabricate.

**Limits.** The scaling uses the ideal lens (checked with full-wave runs up to 200 µm in Step 4) and only the point on the axis at the focus; the TiO₂ index is taken as constant; input pulses are transform-limited Gaussians. The 6 fs input is slightly lengthened (to 6.2 fs) by the edges of the simulated band.

More plots: [chromatic focal shift](pulse2d_chromatic.png), [pulse shapes at the focus](pulse2d_pulse.png), [10 fs pulse across the focal plane](pulse2d_spacetime.png). Numbers: [`pulse2d_results.txt`](pulse2d_results.txt), [`pulse2d_scaling.csv`](pulse2d_scaling.csv).

## Step 4: a round lens, checked with full-wave simulation

Step 3 predicts from an ideal model that round lenses stretch pulses more as they grow. This step tests that prediction with Meep up to a diameter of 200 µm. A lens that is symmetric about its axis can be solved in cylindrical coordinates, which gives a true round lens at roughly the cost of a 2D run.

![Pulse length and peak intensity against lens diameter, and a 10 fs pulse at the focus of the 200 µm lens](lens3d.png)

NA 0.707, 532 nm; ideal-lens values in brackets:

| Diameter | Focus (design) | Spot (Airy limit 387 nm) | 10 fs input | 100 fs input | Peak intensity, 100 fs |
|---|---|---|---|---|---|
| 20 µm | 9.87 µm (10) | 383 nm | 13.0 fs (12.3) | 100.3 fs (100.2) | 1.00 (1.00) |
| 50 µm | 24.81 µm (25) | 390 nm | 24.6 fs (23.2) | 101.5 fs (101.4) | 0.99 (0.99) |
| 100 µm | 49.99 µm (50) | 389 nm | 49.2 fs (47.4) | 105.9 fs (105.6) | 0.94 (0.95) |
| 200 µm | 99.75 µm (100) | 392 nm | 100.1 fs (98.9) | 124.1 fs (122.8) | 0.80 (0.81) |

The full-wave pulse lengths agree with the ideal model to within about 6%, and to within about 1% for 100 fs pulses. The 1 mm result in Step 3 is still an extrapolation with that model.

**Pulse length here** is the time holding the central 76% of the energy, which equals the FWHM for a Gaussian. FWHM fails for strongly stretched pulses: they become a sloping plateau whose tail lies close to half maximum, so small ripples change the FWHM a lot. For the 200 µm lens and a 10 fs input, FWHM gives 82 fs in Meep and 126 fs in the ideal model, although the two pulses span the same time (right panel). Step 3 uses FWHM, so its values differ slightly from these; for 1 mm and 100 fs it gives 594 fs, against about 475 fs with this measure.

**What the lens is made of.** Concentric TiO₂ rings were tried first and do not work with circular polarization: light polarized along a ring and across it picks up different phases, and only 2 of 39 ring widths keep 60% or more of the light in the focusing part (`lens3d.py rings`). A pillar array does not have this problem, so the lens is built from zones 250 nm wide and 600 nm thick, each with a uniform index between 1 and 2.42. **This is an effective-index model of a metalens, not a simulation of individual pillars:** it includes the wrapped phase profile, the finite thickness and the reflections, but not the dispersion or resonances of real pillars. In 2D, where real ridges were simulated (Step 3), they changed the pulse length very little.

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

python pulse2d.py run     # broadband run of the same lens -> pulse2d_data.npz
python pulse2d.py analyze # chromatic shift and pulse stretching -> pulse2d_results.txt and plots
python pulse2d.py scale   # ideal lens from 20 µm to 1 mm -> pulse2d_scaling.csv and .png

python gdlib.py 0.6 1.0   # group delay of single ridges at two heights -> gd_library*
python compensate.py library  # single ridges and ridge pairs -> comp_library.csv / .png
python compensate.py lens     # compensated lens in Meep -> comp_data.npz
python compensate.py compare  # pulse at the focus vs the Step 2 lens -> comp_results.txt / comp_pulse.png

python lens3d.py library  # uniform-index zones -> zone_library.csv
python lens3d.py run 20   # round lens, 20 µm across -> lens3d_D20.npz (repeat with 50, 100, 200)
python lens3d.py analyze  # all round lenses -> lens3d_results.txt / .csv and lens3d.png
```

On an Apple-silicon MacBook Air, `lens2d.py library` takes about 1 minute and `lens2d.py lens` about 2 minutes. `pulse2d.py run` takes a few minutes; `analyze` and `scale` under a minute each. `compensate.py library` is the slowest step, roughly 10–15 minutes. `lens3d.py run` took 3, 10, 27 and 61 minutes for 20, 50, 100 and 200 µm on a 2-core cloud machine. The pillar sweep takes a few minutes. Parameters are at the top of each script. If you change the period or resolution, keep `PERIOD × RESOLUTION` an integer, or Meep will silently round the cell size.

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
3. Z. Bor, "Distortion of femtosecond laser pulses in lenses," *Opt. Lett.* 14, 119 (1989).
4. Meep documentation and its [metasurface lens example](https://nbviewer.org/github/NanoComp/meep/blob/devel/python/examples/metasurface_lens.ipynb).
