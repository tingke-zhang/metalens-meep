"""Single TiO2 nanopillar on glass: transmission, reflection and phase.

  python pillar.py          one pillar, with the energy check (T + R = 1)
  python pillar.py check    same pillar at three resolutions (takes a few minutes)
  python pillar.py sweep    sweep the diameter -> pillar_library.csv and .png

All lengths are in micrometres.
"""
import sys
import numpy as np
import meep as mp

mp.verbosity(0)

# ---------- parameters you can change ----------
WAVELENGTH = 0.532      # green light
PERIOD = 0.250          # distance between pillars (compare with the paper)
HEIGHT = 0.600          # pillar height
N_PILLAR = 2.42         # TiO2, treated as lossless
N_GLASS = 1.46          # substrate
RESOLUTION = 80         # grid points per micrometre; PERIOD * RESOLUTION must be an integer
DIAMETERS = np.arange(0.080, 0.2301, 0.010)     # 80 to 230 nm
# -----------------------------------------------

FREQ = 1 / WAVELENGTH
PML = 0.5               # absorbing layer at top and bottom
GLASS = 0.8             # glass between the PML and the pillar
AIR = 0.8               # air between the pillar and the PML
SZ = PML + GLASS + HEIGHT + AIR + PML
Z_BASE = -SZ / 2 + PML + GLASS          # top surface of the glass


def simulate(diameter, resolution, incident=None, glass_only=False):
    """Run one simulation. Returns fluxes, the complex field, and flux data."""
    glass = mp.Medium(index=N_GLASS)
    geometry = []
    if not glass_only:
        geometry.append(mp.Block(
            size=mp.Vector3(mp.inf, mp.inf, PML + GLASS),
            center=mp.Vector3(z=Z_BASE - (PML + GLASS) / 2), material=glass))
        if diameter > 0:
            geometry.append(mp.Cylinder(
                radius=diameter / 2, height=HEIGHT,
                center=mp.Vector3(z=Z_BASE + HEIGHT / 2),
                material=mp.Medium(index=N_PILLAR)))

    sim = mp.Simulation(
        cell_size=mp.Vector3(PERIOD, PERIOD, SZ),
        resolution=resolution,
        geometry=geometry,
        default_material=glass if glass_only else mp.air,
        boundary_layers=[mp.PML(PML, direction=mp.Z)],
        k_point=mp.Vector3(),                       # periodic in x and y
        symmetries=[mp.Mirror(mp.X, phase=-1), mp.Mirror(mp.Y)],
        sources=[mp.Source(
            mp.GaussianSource(FREQ, fwidth=0.2 * FREQ), component=mp.Ex,
            center=mp.Vector3(z=-SZ / 2 + PML + 0.1),
            size=mp.Vector3(PERIOD, PERIOD, 0))])

    plane = mp.Vector3(PERIOD, PERIOD, 0)
    z_refl, z_tran = -SZ / 2 + PML + 0.3, SZ / 2 - PML - 0.1
    refl = sim.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(z=z_refl), size=plane))
    tran = sim.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(z=z_tran), size=plane))
    dft = sim.add_dft_fields([mp.Ex], FREQ, 0, 1, center=mp.Vector3(z=z_tran), size=plane)
    if incident is not None:
        sim.load_minus_flux_data(refl, incident)    # keep only reflected light

    sim.run(until_after_sources=mp.stop_when_fields_decayed(
        20, mp.Ex, mp.Vector3(z=z_tran), 1e-6))

    return (mp.get_fluxes(refl)[0], mp.get_fluxes(tran)[0],
            np.mean(sim.get_dft_array(dft, mp.Ex, 0)), sim.get_flux_data(refl))


def references(resolution):
    """Incident light (all glass) and the bare glass surface (phase = 0)."""
    power, _, _, data = simulate(0, resolution, glass_only=True)
    _, _, bare_field, _ = simulate(0, resolution, incident=data)
    return power, data, bare_field


def pillar(diameter, resolution, ref):
    power, data, bare_field = ref
    refl, tran, field, _ = simulate(diameter, resolution, incident=data)
    phase = np.angle(field / bare_field) / (2 * np.pi) % 1
    return tran / power, -refl / power, phase


def report(diameter, resolution):
    T, R, phase = pillar(diameter, resolution, references(resolution))
    print(f"diameter {diameter * 1000:.0f} nm, resolution {resolution}")
    print(f"  T = {T:.3f}   R = {R:.3f}   T + R = {T + R:.3f}")
    print(f"  phase = {phase:.3f} x 2pi")


def sweep():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = references(RESOLUTION)
    rows = []
    for d in DIAMETERS:
        T, R, phase = pillar(d, RESOLUTION, ref)
        rows.append((d * 1000, T, R, phase))
        print(f"{d * 1000:4.0f} nm   T = {T:.3f}   T + R = {T + R:.3f}   phase = {phase:.3f} x 2pi", flush=True)
    rows = np.array(rows)
    good = rows[:, 1] > 0.8                         # pillars worth using in a lens
    rows[good, 3] = np.unwrap(rows[good, 3], period=1)      # remove jumps from 1 to 0
    np.savetxt("pillar_library.csv", rows, delimiter=",", fmt="%.5f", comments="",
               header="diameter_nm,T,R,phase_over_2pi")
    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(6, 6))
    a.plot(rows[good, 0], rows[good, 3], "o-", label="T > 0.8")
    a.plot(rows[~good, 0], rows[~good, 3], "x", color="gray", label="T < 0.8, do not use")
    a.legend()
    a.set_ylabel("Phase / 2π")
    b.plot(rows[:, 0], rows[:, 1], "o-")
    b.set_ylabel("Transmission")
    b.set_ylim(0, 1.05)
    b.set_xlabel("Pillar diameter (nm)")
    for ax in (a, b):
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("pillar_library.png", dpi=200)
    print(f"phase range covered by pillars with T > 0.8: {np.ptp(rows[good, 3]):.2f} x 2pi")
    print("saved pillar_library.csv and pillar_library.png")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "one"
    if mode == "sweep":
        sweep()
    elif mode == "check":
        for res in (40, 80, 120):
            report(0.160, res)
    else:
        report(0.160, RESOLUTION)
