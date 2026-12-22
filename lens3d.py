"""Plan A: a round (3D) flat lens, in cylindrical coordinates.

  python lens3d.py rings       why simple TiO2 rings fail: TE vs TM library -> ring_library.csv
  python lens3d.py library     effective-medium zone library at 532 nm -> zone_library.csv
  python lens3d.py run 20      broadband run of a lens 20 µm across (NA 0.71) -> lens3d_D20.npz
  python lens3d.py analyze     focus and pulse at the focus for every lens run -> lens3d_results.txt, lens3d.png

A lens that is symmetric about its axis can be solved on an (r, z) grid: a true
round lens at the cost of a 2D run. The source is circularly polarized (m = -1).

Simple TiO2 rings do not work here: a ring sees circularly polarized light half
along it (TE) and half across it (TM), and the focusing part carries
(t_TE + t_TM) / 2. The two phases differ by up to half a cycle, so that average
is weak (`rings` mode shows it). A pillar array is polarization-insensitive at
normal incidence and acts like a layer of effective index, so the lens is built
from 600 nm thick zones, each 250 nm wide, of uniform index between 1 and 2.42.
This keeps the wrapped phase profile and the thickness of a real metalens, but not
the dispersion or resonances of individual pillars.
"""
import sys
import glob
import numpy as np

WAVELENGTH = 0.532
FREQ = 1 / WAVELENGTH
PERIOD = 0.250
HEIGHT = 0.600
N_RIDGE, N_GLASS = 2.42, 1.46
RESOLUTION = 60                 # 15 pixels per period, 36 across the 600 nm height
WIDTHS = np.arange(0.030, 0.2201, 0.005)
MIN_T = 0.85                    # zones must transmit at least this
N_ZONES = np.round(np.arange(1.00, 2.4201, 0.02), 2)   # zone indices in the library
NA_F = 0.5                      # focal length = NA_F x diameter (NA 0.707)
PML, GLASS, AIR = 1.0, 1.0, 1.15
BAND, NFREQ = 0.30, 241         # broadband run: ±15% around 532 nm
C_UM_PER_FS = 0.299792458


def cell_height():
    return PML + GLASS + HEIGHT + AIR + PML          # 4.75 µm = 285 pixels


# ======================= 1a. ring library (shows why rings fail) =======================
def rings():
    import meep as mp
    mp.verbosity(0)
    sy = cell_height()
    y_base = -sy / 2 + PML + GLASS
    ridge_mat, glass_mat = mp.Medium(index=N_RIDGE), mp.Medium(index=N_GLASS)

    def cell(w, comp, glass_only=False):
        geometry = []
        if not glass_only:
            geometry.append(mp.Block(size=mp.Vector3(mp.inf, PML + GLASS, mp.inf),
                                     center=mp.Vector3(0, y_base - (PML + GLASS) / 2), material=glass_mat))
            if w > 0:
                geometry.append(mp.Block(size=mp.Vector3(w, HEIGHT, mp.inf),
                                         center=mp.Vector3(0, y_base + HEIGHT / 2), material=ridge_mat))
        sim = mp.Simulation(cell_size=mp.Vector3(PERIOD, sy), resolution=RESOLUTION, geometry=geometry,
                            default_material=glass_mat if glass_only else mp.air,
                            boundary_layers=[mp.PML(PML, direction=mp.Y)], k_point=mp.Vector3(),
                            sources=[mp.Source(mp.ContinuousSource(FREQ), comp,
                                               center=mp.Vector3(0, -sy / 2 + PML + 0.1),
                                               size=mp.Vector3(PERIOD))])
        y_tran = sy / 2 - PML - 0.1
        line = mp.Vector3(PERIOD)
        tran = sim.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(0, y_tran), size=line))
        dft = sim.add_dft_fields([comp], FREQ, 0, 1, center=mp.Vector3(0, y_tran), size=line)
        sim.run(until=60)
        return mp.get_fluxes(tran)[0], np.mean(sim.get_dft_array(dft, comp, 0))

    rows = []
    out = {}
    for name, comp in (("TE", mp.Ez), ("TM", mp.Hz)):
        power, _ = cell(0, comp, glass_only=True)
        tb, bare = cell(0, comp)
        out[name] = []
        for w in WIDTHS:
            _, f = cell(w, comp)
            out[name].append(f / bare)
        print(f"{name}: bare glass transmits {tb / power:.3f}", flush=True)
    t_te, t_tm = np.array(out["TE"]), np.array(out["TM"])
    t_c = (t_te + t_tm) / 2
    for w, a, b, c in zip(WIDTHS, t_te, t_tm, t_c):
        rows.append((w * 1000, a.real, a.imag, b.real, b.imag, abs(c) ** 2, np.angle(c) / (2 * np.pi) % 1))
        print(f"{w * 1000:4.0f} nm   TE phase {np.angle(a) / 2 / np.pi % 1:.3f}   TM phase {np.angle(b) / 2 / np.pi % 1:.3f}"
              f"   average: |t|^2 = {abs(c) ** 2:.3f}, phase = {np.angle(c) / 2 / np.pi % 1:.3f} x 2pi", flush=True)
    rows = np.array(rows)
    np.savetxt("ring_library.csv", rows, delimiter=",", fmt="%.5f", comments="",
               header="width_nm,tTE_re,tTE_im,tTM_re,tTM_im,eff_circular,phase_circular_over_2pi")
    print(f"rings with |t|^2 >= 0.6 for circular light: {(rows[:, 5] >= 0.6).sum()} of {len(rows)}")
    print("saved ring_library.csv")


# ======================= 1b. effective-medium zone library =======================
def library():
    import meep as mp
    mp.verbosity(0)
    sy = cell_height()
    y_base = -sy / 2 + PML + GLASS
    glass_mat = mp.Medium(index=N_GLASS)
    w = 1 / RESOLUTION * 6

    def cell(n, glass_only=False):
        geometry = []
        if not glass_only:
            geometry.append(mp.Block(size=mp.Vector3(mp.inf, PML + GLASS, mp.inf),
                                     center=mp.Vector3(0, y_base - (PML + GLASS) / 2), material=glass_mat))
            if n is not None:
                geometry.append(mp.Block(size=mp.Vector3(mp.inf, HEIGHT, mp.inf), material=mp.Medium(index=n),
                                         center=mp.Vector3(0, y_base + HEIGHT / 2)))
        sim = mp.Simulation(cell_size=mp.Vector3(w, sy), resolution=RESOLUTION, geometry=geometry,
                            default_material=glass_mat if glass_only else mp.air,
                            boundary_layers=[mp.PML(PML, direction=mp.Y)], k_point=mp.Vector3(),
                            sources=[mp.Source(mp.ContinuousSource(FREQ), mp.Ez,
                                               center=mp.Vector3(0, -sy / 2 + PML + 0.1), size=mp.Vector3(w))])
        y_tran = sy / 2 - PML - 0.1
        tran = sim.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(0, y_tran), size=mp.Vector3(w)))
        dft = sim.add_dft_fields([mp.Ez], FREQ, 0, 1, center=mp.Vector3(0, y_tran), size=mp.Vector3(w))
        sim.run(until=60)
        return mp.get_fluxes(tran)[0], np.mean(sim.get_dft_array(dft, mp.Ez, 0))

    power, _ = cell(None, glass_only=True)
    tb, bare = cell(None)
    rows = []
    for n in N_ZONES:
        tr, f = cell(n)
        t = f / bare
        rows.append((n, tr / power, np.angle(t) / (2 * np.pi)))
    rows = np.array(rows)
    rows[:, 2] = np.unwrap(rows[:, 2], period=1)
    np.savetxt("zone_library.csv", rows, delimiter=",", fmt="%.5f", comments="",
               header="index,T,phase_over_2pi_vs_bare")
    for n, T, p in rows[::10]:
        print(f"n = {n:.2f}   T = {T:.3f}   phase = {p:.3f} x 2pi", flush=True)
    print(f"phase range {np.ptp(rows[:, 2]):.2f} x 2pi, T from {rows[:, 1].min():.3f} to {rows[:, 1].max():.3f}")
    print("saved zone_library.csv")


def choose_zones(r, focal):
    lib = np.loadtxt("zone_library.csv", delimiter=",", skiprows=1)
    lib = lib[lib[:, 1] >= MIN_T]
    target = (-(np.sqrt(r**2 + focal**2) - focal) / WAVELENGTH) % 1
    d = (target[:, None] - lib[None, :, 2] + 0.5) % 1 - 0.5
    pick = np.argmin(np.abs(d), axis=1)
    return lib[pick, 0], d[np.arange(len(r)), pick]


# ======================= 2. lens run =======================
def run(diameter):
    import meep as mp
    mp.verbosity(0)
    R, F = diameter / 2, NA_F * diameter
    n = int(round(R / PERIOD))
    r = (np.arange(n) + 0.5) * PERIOD
    index, err = choose_zones(r, F)
    print(f"D = {diameter:g} um, f = {F:g} um: {n} zones, worst phase error {np.abs(err).max():.3f} x 2pi", flush=True)

    margin = 1.5
    sr = R + margin + PML
    sz = cell_height()
    z_base = -sz / 2 + PML + GLASS
    glass_mat = mp.Medium(index=N_GLASS)
    fcen, df = FREQ, BAND * FREQ
    srcs = [mp.Source(mp.GaussianSource(fcen, fwidth=1.2 * df, is_integrated=True), comp,
                      center=mp.Vector3(sr / 2, 0, -sz / 2 + PML + 0.1), size=mp.Vector3(sr), amplitude=amp)
            for comp, amp in ((mp.Er, 1), (mp.Ep, -1j))]
    kw = dict(cell_size=mp.Vector3(sr, 0, sz), boundary_layers=[mp.PML(PML)], resolution=RESOLUTION,
              sources=srcs, dimensions=mp.CYLINDRICAL, m=-1)

    # reference: all glass; incident field at the lens plane
    ref = mp.Simulation(default_material=glass_mat, **kw)
    probe = mp.Vector3(R / 2, 0, z_base)
    inc = ref.add_dft_fields([mp.Er], fcen, df, NFREQ, center=probe, size=mp.Vector3())
    ref.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Er, probe, 1e-7))
    e_inc = np.array([ref.get_dft_array(inc, mp.Er, i) for i in range(NFREQ)]).ravel()
    print("reference run done", flush=True)

    geometry = [mp.Block(size=mp.Vector3(mp.inf, mp.inf, PML + GLASS), material=glass_mat,
                         center=mp.Vector3(0, 0, z_base - (PML + GLASS) / 2))]
    for rk, nk in zip(r, index):
        if nk > 1.0:
            geometry.append(mp.Block(size=mp.Vector3(PERIOD, mp.inf, HEIGHT), material=mp.Medium(index=nk),
                                     center=mp.Vector3(rk, 0, z_base + HEIGHT / 2)))
    sim = mp.Simulation(geometry=geometry, **kw)
    z_n2f = z_base + HEIGHT + 0.5
    region = mp.Near2FarRegion(center=mp.Vector3((sr - PML) / 2, 0, z_n2f), size=mp.Vector3(sr - PML))
    n2f_one = sim.add_near2far(fcen, 0, 1, region)
    n2f_band = sim.add_near2far(fcen, df, NFREQ, region)
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Er, mp.Vector3(R / 2, 0, z_n2f), 1e-7))
    print("lens run done, projecting fields", flush=True)

    def inten(ff):
        return sum(np.abs(ff[c]) ** 2 for c in ("Ex", "Ey", "Ez")).ravel()

    z_len = 1.0 * F
    npts = 200
    ax = sim.get_farfields(n2f_one, npts / z_len, center=mp.Vector3(0, 0, z_n2f + F),
                           size=mp.Vector3(0, 0, z_len))
    axis = inten(ax)
    z = np.linspace(F - z_len / 2, F + z_len / 2, len(axis))
    f0 = z[np.argmax(axis)]
    half = 1.5
    fp = sim.get_farfields(n2f_one, 100, center=mp.Vector3(half / 2, 0, z_n2f + f0), size=mp.Vector3(half))
    plane = inten(fp)
    xr = np.linspace(0, half, len(plane))
    point = np.array(sim.get_farfield(n2f_band, mp.Vector3(0, 0, z_n2f + f0))).reshape(NFREQ, 6)
    freqs = np.array(mp.get_near2far_freqs(n2f_band))
    out = f"lens3d_D{diameter:g}.npz"
    np.savez(out, freqs=freqs, e_inc=e_inc, ex_focus=point[:, 0], ey_focus=point[:, 1], z=z, axis=axis,
             xr=xr, plane=plane, f0=f0, diameter=diameter, focal=F, n2f_height=z_n2f - (z_base + HEIGHT))
    print(f"saved {out} (focus {f0:.2f} um, design {F:.2f})")


# ======================= 3. analysis =======================
def energy_width(t, y):
    """Pulse length as the time holding the central 76.1% of the energy.
    It equals the FWHM for a Gaussian. FWHM itself is unreliable here: a strongly
    stretched pulse is a sloping plateau whose tail sits close to half maximum, so
    small ripples can change the FWHM by tens of fs."""
    # the time axis is periodic: put the pulse in the middle first
    phase = np.angle(np.sum(y * np.exp(2j * np.pi * np.arange(len(y)) / len(y))))
    y = np.roll(y, len(y) // 2 - int(round(phase / (2 * np.pi) * len(y))))
    c = np.cumsum(y) / y.sum()
    return np.interp(0.88048, c, t) - np.interp(0.11952, c, t)


def pulse_numbers(h, freqs, tau):
    """(energy width in fs, peak intensity relative to an unstretched pulse of equal energy)"""
    import pulse2d as P
    step = (freqs[1] - freqs[0]) * C_UM_PER_FS
    t = np.linspace(-0.5 / step, 0.5 / step, 20001)[:-1]
    ref = P.pulse_at(np.ones_like(freqs, complex), freqs, tau, t)
    o = P.pulse_at(h, freqs, tau, t)
    return energy_width(t, o), (o.max() / o.sum()) / (ref.max() / ref.sum())


def analyze():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pulse2d as P
    files = sorted(glob.glob("lens3d_D*.npz"), key=lambda s: float(s[8:-4]))
    lines = ["Round flat lens of uniform-index zones (cylindrical Meep), NA 0.707, 532 nm",
             "Pulse length = time holding the central 76% of the energy (equals FWHM for a Gaussian).",
             "Values in brackets: ideal lens.", "",
             "  D (um)  focus (um)  design  spot (nm)  Airy (nm)  edge delay   10 fs input       100 fs input      peak, 100 fs"]
    res, shapes = [], {}
    for fn in files:
        d = np.load(fn)
        D, F = float(d["diameter"]), float(d["focal"])
        f0 = float(d["f0"]) + float(d["n2f_height"])    # measured from the top of the lens
        freqs = d["freqs"]
        na = np.sin(np.arctan(D / 2 / F))
        x, I = d["xr"], d["plane"] / d["plane"].max()
        xs = np.linspace(0, x[-1], 3001)
        spot = 2 * xs[np.argmax(np.interp(xs, x, I) < 0.5)] * 1000
        airy = 0.514 * WAVELENGTH / na * 1000
        ptd = (np.sqrt((D / 2) ** 2 + F**2) - F) / C_UM_PER_FS
        h, hi = d["ex_focus"] / d["e_inc"], P.ideal_axis_3d(freqs, F, WAVELENGTH, D, F)
        row = [D, f0, F, spot, airy, ptd]
        for tau in (10, 100):
            row += [*pulse_numbers(h, freqs, tau), *pulse_numbers(hi, freqs, tau)]
        res.append(row)
        shapes[D] = (freqs, h, hi)
        lines.append(f"  {D:6.0f}  {f0:10.2f}  {F:6.1f}  {spot:9.0f}  {airy:9.0f}  {ptd:7.1f} fs   "
                     f"{row[6]:5.1f} ({row[8]:5.1f}) fs   {row[10]:5.1f} ({row[12]:5.1f}) fs   {row[11]:.2f} ({row[13]:.2f})")
    res = np.array(res)
    np.savetxt("lens3d_results.csv", res, delimiter=",", fmt="%.4f", comments="",
               header="D_um,focus_um,design_um,spot_nm,airy_nm,edge_delay_fs,meep_10fs,meep_peak10,"
                      "ideal_10fs,ideal_peak10,meep_100fs,meep_peak100,ideal_100fs,ideal_peak100")
    print("\n".join(lines))
    open("lens3d_results.txt", "w").write("\n".join(lines) + "\n")

    # ideal curve up to 1 mm
    Ds = np.array([20, 30, 50, 75, 100, 150, 200, 300, 500, 750, 1000])
    fr = np.linspace(0.85, 1.15, 801) * FREQ
    ideal = {tau: [] for tau in (10, 100)}
    for D in Ds:
        hh = P.ideal_axis_3d(fr, NA_F * D, WAVELENGTH, D, NA_F * D)
        for tau in ideal:
            ideal[tau].append(pulse_numbers(hh, fr, tau))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for k, tau in enumerate((10, 100)):
        v = np.array(ideal[tau])
        ax[0].plot(Ds, v[:, 0], "-", c=f"C{k}", label=f"{tau} fs, ideal lens")
        ax[1].plot(Ds, v[:, 1], "-", c=f"C{k}", label=f"{tau} fs, ideal lens")
        ax[0].plot(res[:, 0], res[:, 6 + 4 * k], "o", ms=7, c=f"C{k}", label=f"{tau} fs, Meep")
        ax[1].plot(res[:, 0], res[:, 7 + 4 * k], "o", ms=7, c=f"C{k}", label=f"{tau} fs, Meep")
    ax[0].set_yscale("log")
    ax[0].set_ylabel("Pulse length at focus (fs)")
    ax[0].set_title("Round lens: full-wave vs ideal")
    ax[1].set_ylim(0, 1.05)
    ax[1].set_ylabel("Peak intensity / unstretched")
    ax[1].set_title("Peak intensity, same pulse energy")
    for a in ax[:2]:
        a.set_xscale("log")
        a.set_xlabel("Lens diameter (µm), NA 0.707")
    D = max(shapes)
    freqs, h, hi = shapes[D]
    step = (freqs[1] - freqs[0]) * C_UM_PER_FS
    t = np.linspace(-0.5 / step, 0.5 / step, 20001)[:-1]
    ptd = res[res[:, 0] == D, 5][0]
    for hh, lab, ls in ((h, "Meep", "-"), (hi, "ideal lens", "--")):
        o = P.pulse_at(hh, freqs, 10, t)
        c = np.cumsum(o) / o.sum()
        ax[2].plot(t - np.interp(0.02, c, t), o / o.sum() / (t[1] - t[0]) * 1000, ls, label=lab)
    ax[2].set_xlim(-0.3 * ptd, 1.4 * ptd)
    ax[2].set_xlabel("Time (fs)")
    ax[2].set_ylabel("Intensity (equal energy)")
    ax[2].set_title(f"10 fs pulse at the focus, D = {D:g} µm")
    for a in ax:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("lens3d.png", dpi=200)
    print("saved lens3d_results.txt, lens3d_results.csv and lens3d.png")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "rings":
        rings()
    elif mode == "library":
        library()
    elif mode == "run" and len(sys.argv) > 2:
        run(float(sys.argv[2]))
    elif mode == "analyze":
        analyze()
    else:
        print(__doc__)
