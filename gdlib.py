"""Step 3b: group-delay library of 2D TiO2 ridges.

  python gdlib.py              ridge height 600 nm (the Step 2 lens)
  python gdlib.py 0.6 0.8 1.0  several heights, in µm

For each ridge width, one broadband run gives the transmitted field over a band
around 532 nm. From it: phase and transmission at 532 nm, and the group delay,
the extra time a short pulse spends going through the ridge compared with bare
glass (the slope of phase against angular frequency).

Outputs, per height H (in nm): gd_library_H600.csv, and gd_library.png comparing
the heights with what the Step 2 lens would need to undo its pulse stretching.
"""
import sys
import numpy as np
import meep as mp
import lens2d as L

mp.verbosity(0)
FS_PER_UM = 3.33564095       # 1 µm of light travel = 3.336 fs
BAND = 0.30                  # simulated band, fraction of the centre frequency
NFREQ = 31
FIT = 0.05                   # group delay = linear fit of phase over ±5% around 532 nm
WIDTHS = np.arange(0.030, 0.2201, 0.010)


def cell_height(h):
    sy = L.PML + L.GLASS + h + L.AIR + L.PML
    return np.ceil(sy * 4 - 1e-9) / 4     # round up to a multiple of 0.25 µm: whole pixels, no float error


def unit_cell(h, w, incident=None, glass_only=False):
    sy = cell_height(h)
    y_base = -sy / 2 + L.PML + L.GLASS
    fcen, df = L.FREQ, BAND * L.FREQ
    geometry = []
    if not glass_only:
        geometry.append(mp.Block(size=mp.Vector3(mp.inf, L.PML + L.GLASS, mp.inf),
                                 center=mp.Vector3(0, y_base - (L.PML + L.GLASS) / 2),
                                 material=L.GLASS_MAT))
        if w > 0:
            geometry.append(mp.Block(size=mp.Vector3(w, h, mp.inf),
                                     center=mp.Vector3(0, y_base + h / 2), material=L.RIDGE_MAT))
    sim = mp.Simulation(
        cell_size=mp.Vector3(L.PERIOD, sy), resolution=L.RESOLUTION, geometry=geometry,
        default_material=L.GLASS_MAT if glass_only else mp.air,
        boundary_layers=[mp.PML(L.PML, direction=mp.Y)], k_point=mp.Vector3(),
        sources=[mp.Source(mp.GaussianSource(fcen, fwidth=1.2 * df), mp.Ez,
                           center=mp.Vector3(0, -sy / 2 + L.PML + 0.1), size=mp.Vector3(L.PERIOD))])
    y_refl, y_tran = -sy / 2 + L.PML + 0.3, sy / 2 - L.PML - 0.1
    line = mp.Vector3(L.PERIOD)
    refl = sim.add_flux(fcen, df, NFREQ, mp.FluxRegion(center=mp.Vector3(0, y_refl), size=line))
    tran = sim.add_flux(fcen, df, NFREQ, mp.FluxRegion(center=mp.Vector3(0, y_tran), size=line))
    dft = sim.add_dft_fields([mp.Ez], fcen, df, NFREQ, center=mp.Vector3(0, y_tran), size=line)
    if incident is not None:
        sim.load_minus_flux_data(refl, incident)
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, y_tran), 1e-7))
    field = np.array([np.mean(sim.get_dft_array(dft, mp.Ez, i)) for i in range(NFREQ)])
    return (np.array(mp.get_fluxes(refl)), np.array(mp.get_fluxes(tran)), field,
            sim.get_flux_data(refl), np.array(mp.get_flux_freqs(tran)))


def sweep(h):
    power, _, _, data, freqs = unit_cell(h, 0, glass_only=True)
    _, _, bare, _, _ = unit_cell(h, 0, incident=data)
    omega = 2 * np.pi * freqs                       # rad per (µm/c)
    mid = NFREQ // 2
    near = np.abs(freqs / freqs[mid] - 1) <= FIT + 1e-9
    rows = []
    for w in WIDTHS:
        refl, tran, field, _, _ = unit_cell(h, w, incident=data)
        T = tran / power
        phase = np.unwrap(np.angle(field / bare))   # Meep uses exp(-i omega t): delay -> +phase
        slope = np.polyfit(omega[near], phase[near], 1)[0]
        gd = slope * FS_PER_UM                       # fs, relative to bare glass
        p0 = phase[mid] / (2 * np.pi) % 1
        rows.append((w * 1000, T[mid], p0, gd, T[near].min()))
        print(f"H {h * 1000:.0f} nm  w {w * 1000:4.0f} nm   T = {T[mid]:.3f}   "
              f"phase = {p0:.3f} x 2pi   group delay = {gd:+6.2f} fs", flush=True)
    rows = np.array(rows)
    rows[:, 2] = np.unwrap(rows[:, 2], period=1)
    name = f"gd_library_H{h * 1000:.0f}.csv"
    np.savetxt(name, rows, delimiter=",", fmt="%.5f", comments="",
               header="width_nm,T_532,phase_over_2pi_532,group_delay_fs,T_min_in_fit_band")
    good = rows[:, 1] >= L.MIN_T
    span = np.ptp(rows[good, 3])
    print(f"H {h * 1000:.0f} nm: phase range {np.ptp(rows[good, 2]):.2f} x 2pi, "
          f"group-delay range {span:.2f} fs (ridges with T >= {L.MIN_T})  -> {name}")
    return rows


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    heights = [float(a) for a in sys.argv[1:]] or [L.HEIGHT]
    results = {h: sweep(h) for h in heights}

    # what the Step 2 lens needs: the centre must be delayed by the edge ray's extra path
    R, F = L.LENS_WIDTH / 2, L.FOCAL
    x = np.linspace(-R, R, 401)
    need_gd = (np.sqrt(R**2 + F**2) - np.sqrt(x**2 + F**2)) * FS_PER_UM
    need_phase = (-(np.sqrt(x**2 + F**2) - F) / L.WAVELENGTH) % 1
    need = need_gd.max()
    k_na = np.sqrt(2) - 1          # for f = R (NA 0.707): edge delay = R (sqrt(2) - 1) / c

    lines = [f"Step 2 lens (D = {L.LENS_WIDTH} um, f = {F} um) needs {need:.1f} fs of group-delay range",
             "", "height  phase range  group-delay range  largest lens it could fully compensate (NA 0.707)"]
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for k, (h, rows) in enumerate(results.items()):
        good = rows[:, 1] >= L.MIN_T
        span = np.ptp(rows[good, 3])
        d_max = 2 * span / FS_PER_UM / k_na
        lines.append(f"{h * 1000:5.0f} nm   {np.ptp(rows[good, 2]):5.2f} x 2pi    {span:6.2f} fs"
                     f"            D = {d_max:.1f} um")
        lab = f"H = {h * 1000:.0f} nm"
        ax[0].plot(rows[:, 0], rows[:, 3], "o-", ms=3, c=f"C{k}", label=lab)
        ax[1].plot(rows[:, 0], rows[:, 1], "o-", ms=3, c=f"C{k}", label=lab)
        ax[2].plot(rows[good, 2] % 1, rows[good, 3] - rows[good, 3].min(), "o", ms=4, c=f"C{k}", label=lab)
    ax[2].plot(need_phase, need_gd, ".", ms=1.5, c="gray", label="Step 2 lens needs")
    ax[0].set_xlabel("Ridge width (nm)")
    ax[0].set_ylabel("Group delay vs bare glass (fs)")
    ax[0].set_title("Group delay of one ridge")
    ax[1].axhline(L.MIN_T, ls="--", c="gray")
    ax[1].set_xlabel("Ridge width (nm)")
    ax[1].set_ylabel("Transmission at 532 nm")
    ax[1].set_title("Transmission")
    ax[2].set_xlabel("Phase at 532 nm / 2π")
    ax[2].set_ylabel("Relative group delay (fs)")
    ax[2].set_title("Available ridges vs what the lens needs")
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("gd_library.png", dpi=200)
    print("\n".join(lines))
    open("gd_library_results.txt", "w").write("\n".join(lines) + "\n")
    print("saved gd_library.png and gd_library_results.txt")


if __name__ == "__main__":
    main()
