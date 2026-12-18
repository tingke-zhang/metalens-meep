"""Step 3c: can the meta-atoms undo the pulse stretching?

  python compensate.py library   single ridges and ridge pairs: phase, transmission,
                                  group delay at 532 nm -> comp_library.csv / .png
  python compensate.py lens      design a lens that matches the phase and corrects as much
                                  of the delay as the library allows, then run it in Meep
                                  -> comp_data.npz
  python compensate.py compare   compare the pulse at the focus with the Step 2 lens
                                  -> comp_results.txt / comp_pulse.png

`compare` needs pulse2d_data.npz from `python pulse2d.py run`.

The lens sends light through its edge on a longer path to the focus, so the edge
arrives late. To compensate, ridges near the centre must hold the light back
for longer (more group delay) while still giving the right phase.
"""
import sys
import numpy as np

FS_PER_UM = 3.33564095
MIN_T = 0.75
PHASE_TOL = 0.03                  # accept elements within ±0.03 x 2pi of the target phase
SINGLES = np.arange(0.030, 0.2201, 0.005)
PAIR_W = np.arange(0.030, 0.1601, 0.010)
MIN_GAP = 0.030                   # smallest gap between ridges, µm


def pairs(period):
    """Two ridges per period, centred at -P/4 and +P/4, with gaps of at least MIN_GAP."""
    out = []
    for i, a in enumerate(PAIR_W):
        for b in PAIR_W[i:]:
            if period / 2 - (a + b) / 2 >= MIN_GAP - 1e-9:
                out.append((a, b))
    return out


def element(kind, w1, w2, period):
    """Ridges of one library element as (offset from period centre, width)."""
    if kind == 1:
        return [(0.0, w1)]
    return [(-period / 4, w1), (period / 4, w2)]


# ======================= 1. library =======================
def library():
    import meep as mp
    import lens2d as L
    import gdlib as G
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    mp.verbosity(0)
    h = L.HEIGHT
    sy = G.cell_height(h)
    y_base = -sy / 2 + L.PML + L.GLASS
    fcen, df = L.FREQ, G.BAND * L.FREQ

    def cell(ridges, incident=None, glass_only=False):
        geometry = []
        if not glass_only:
            geometry.append(mp.Block(size=mp.Vector3(mp.inf, L.PML + L.GLASS, mp.inf),
                                     center=mp.Vector3(0, y_base - (L.PML + L.GLASS) / 2),
                                     material=L.GLASS_MAT))
            geometry += [mp.Block(size=mp.Vector3(w, h, mp.inf), center=mp.Vector3(x, y_base + h / 2),
                                  material=L.RIDGE_MAT) for x, w in ridges]
        sim = mp.Simulation(
            cell_size=mp.Vector3(L.PERIOD, sy), resolution=L.RESOLUTION, geometry=geometry,
            default_material=L.GLASS_MAT if glass_only else mp.air,
            boundary_layers=[mp.PML(L.PML, direction=mp.Y)], k_point=mp.Vector3(),
            sources=[mp.Source(mp.GaussianSource(fcen, fwidth=1.2 * df), mp.Ez,
                               center=mp.Vector3(0, -sy / 2 + L.PML + 0.1), size=mp.Vector3(L.PERIOD))])
        y_refl, y_tran = -sy / 2 + L.PML + 0.3, sy / 2 - L.PML - 0.1
        line = mp.Vector3(L.PERIOD)
        refl = sim.add_flux(fcen, df, G.NFREQ, mp.FluxRegion(center=mp.Vector3(0, y_refl), size=line))
        tran = sim.add_flux(fcen, df, G.NFREQ, mp.FluxRegion(center=mp.Vector3(0, y_tran), size=line))
        dft = sim.add_dft_fields([mp.Ez], fcen, df, G.NFREQ, center=mp.Vector3(0, y_tran), size=line)
        if incident is not None:
            sim.load_minus_flux_data(refl, incident)
        sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, y_tran), 1e-7))
        field = np.array([np.mean(sim.get_dft_array(dft, mp.Ez, i)) for i in range(G.NFREQ)])
        return (np.array(mp.get_fluxes(tran)), field, sim.get_flux_data(refl),
                np.array(mp.get_flux_freqs(tran)))

    power, _, data, freqs = cell([], glass_only=True)
    _, bare, _, _ = cell([], incident=data)
    omega = 2 * np.pi * freqs
    mid = G.NFREQ // 2
    near = np.abs(freqs / freqs[mid] - 1) <= G.FIT + 1e-9

    todo = [(1, w, 0.0) for w in SINGLES] + [(2, a, b) for a, b in pairs(L.PERIOD)]
    print(f"{len(todo)} elements: {len(SINGLES)} single ridges, {len(todo) - len(SINGLES)} pairs", flush=True)
    rows = []
    for kind, w1, w2 in todo:
        tran, field, _, _ = cell(element(kind, w1, w2, L.PERIOD), incident=data)
        T = tran[mid] / power[mid]
        phase = np.unwrap(np.angle(field / bare))
        gd = np.polyfit(omega[near], phase[near], 1)[0] * FS_PER_UM
        p0 = phase[mid] / (2 * np.pi) % 1
        rows.append((kind, w1 * 1000, w2 * 1000, T, p0, gd))
        name = f"{w1 * 1000:.0f} nm" if kind == 1 else f"{w1 * 1000:.0f} + {w2 * 1000:.0f} nm"
        print(f"{name:>14}   T = {T:.3f}   phase = {p0:.3f} x 2pi   group delay = {gd:+5.2f} fs", flush=True)
    rows = np.array(rows)
    np.savetxt("comp_library.csv", rows, delimiter=",", fmt="%.5f", comments="",
               header="kind,w1_nm,w2_nm,T,phase_over_2pi,group_delay_fs")

    good = rows[:, 3] >= MIN_T
    for kind, label in ((1, "single ridges"), (2, "ridge pairs"), (0, "both")):
        m = good & ((rows[:, 0] == kind) if kind else True)
        print(f"{label:>13}: {m.sum():3d} usable, group delay {rows[m, 5].min():.2f} to "
              f"{rows[m, 5].max():.2f} fs (range {np.ptp(rows[m, 5]):.2f} fs)")
    slab = (L.N_RIDGE - 1) * h * FS_PER_UM
    print(f"for scale: a solid TiO2 layer {h * 1000:.0f} nm thick delays by {slab:.2f} fs")

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for kind, mk, label in ((1, "o", "single ridge"), (2, "^", "ridge pair")):
        m = good & (rows[:, 0] == kind)
        ax.plot(rows[m, 4], rows[m, 5], mk, ms=4, label=label)
    ax.axhline(slab, ls="--", c="gray", label=f"solid TiO₂ layer, {h * 1000:.0f} nm")
    ax.set_xlabel("Phase at 532 nm / 2π")
    ax.set_ylabel("Group delay vs bare glass (fs)")
    ax.set_title(f"Usable elements (T ≥ {MIN_T}), height {h * 1000:.0f} nm")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("comp_library.png", dpi=200)
    print("saved comp_library.csv and comp_library.png")


# ======================= 2. compensated lens =======================
def design():
    import lens2d as L
    lib = np.loadtxt("comp_library.csv", delimiter=",", skiprows=1)
    lib = lib[lib[:, 3] >= MIN_T]
    n = int(round(L.LENS_WIDTH / L.PERIOD))
    xs = (np.arange(n) - (n - 1) / 2) * L.PERIOD
    R, F = L.LENS_WIDTH / 2, L.FOCAL
    target_phase = -(np.sqrt(xs**2 + F**2) - F) / L.WAVELENGTH
    late = (np.sqrt(xs**2 + F**2) - F) * FS_PER_UM          # how late each position arrives, fs
    dphi = (target_phase[:, None] - lib[None, :, 4] + 0.5) % 1 - 0.5
    gd = lib[:, 5]

    # Best case: give the centre the most delay. With a range S available, positions that
    # arrive less than S late get held back to all arrive S late; the rest get nothing.
    span = np.ptp(gd)
    best = None
    for s in np.linspace(0, span, 41):
        want = gd.min() + np.clip(s - late, 0, None)        # target group delay per position
        cost = np.abs(gd[None, :] - want[:, None])
        cost[np.abs(dphi) > PHASE_TOL] = np.inf
        no_match = ~np.isfinite(cost).any(axis=1)
        cost[no_match] = np.abs(dphi[no_match]) * 1e3      # no element in tolerance: best phase
        pick = np.argmin(cost, axis=1)
        arrival = late + gd[pick] - gd[pick].min()
        spread = np.ptp(arrival)
        if best is None or spread < best[0]:
            best = (spread, s, pick, arrival)
    spread, s, pick, arrival = best
    perr = dphi[np.arange(n), pick]
    ridges = []
    for x, (kind, w1, w2) in zip(xs, lib[pick, :3]):
        ridges += [(x + dx, w) for dx, w in element(int(kind), w1 / 1000, w2 / 1000, L.PERIOD)]
    plain_pick = np.argmin(np.abs(dphi) + 1e3 * (lib[:, 0] != 1)[None, :], axis=1)
    plain = late + gd[plain_pick] - gd[plain_pick].min()
    info = (f"{n} periods: {int((lib[pick, 0] == 1).sum())} single ridges, {int((lib[pick, 0] == 2).sum())} pairs; "
            f"worst phase error {np.abs(perr).max():.3f} x 2pi\n"
            f"spread of arrival times across the lens: {np.ptp(plain):.1f} fs with single ridges chosen by phase only, "
            f"{spread:.1f} fs compensated (target hold-back {s:.2f} fs)")
    return ridges, xs, arrival, plain, info


def lens():
    import pulse2d as P
    ridges, xs, arrival, plain, info = design()
    print(info, flush=True)
    open("comp_design.txt", "w").write(info + "\n")
    P.run(ridges=ridges, out="comp_data.npz")


# ======================= 3. comparison =======================
def compare():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pulse2d as P
    _, xs, arrival, plain, info = design()
    out = {}
    for key, fname in (("Step 2 lens", "pulse2d_data.npz"), ("compensated", "comp_data.npz")):
        d = np.load(fname)
        freqs, z, axis = d["freqs"], d["z"], d["axis"]
        i0 = np.argmin(np.abs(z - float(d["f0"])))
        out[key] = (freqs, axis[i0, :] / d["e_inc"], float(d["f0"]), axis)
    freqs = out["Step 2 lens"][0]
    step = (freqs[1] - freqs[0]) * P.C_UM_PER_FS
    t = np.linspace(-0.5 / step, 0.5 / step, 4001)
    lines = [info, "", "Pulse at the focus (intensity FWHM in fs; peak for the same energy, relative to no stretching)",
             "  input   Step 2 lens        compensated"]
    shapes = {}
    for tau in (6, 10, 20):
        ref_in = P.pulse_at(np.ones_like(freqs, complex), freqs, tau, t)
        cells = []
        for key in out:
            o = P.pulse_at(out[key][1], freqs, tau, t)
            pk = (o.max() / np.trapezoid(o, t)) / (ref_in.max() / np.trapezoid(ref_in, t))
            cells.append(f"{P.fwhm(t, o):5.1f} (peak {pk:.2f})")
            shapes[(key, tau)] = o
        lines.append(f"  {P.fwhm(t, ref_in):5.1f}   " + "   ".join(cells))
    for key in out:
        lines.append(f"{key}: focus at 532 nm {out[key][2]:.2f} um")
    print("\n".join(lines))
    open("comp_results.txt", "w").write("\n".join(lines) + "\n")

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
    ax[0].plot(xs, plain, label="Step 2 lens (phase only)")
    ax[0].plot(xs, arrival, label="compensated design")
    ax[0].set_xlabel("Position on the lens (µm)")
    ax[0].set_ylabel("Arrival delay at focus (fs)")
    ax[0].set_title("Library estimate of arrival time")
    ax[0].legend(fontsize=8)
    tc = t - t[len(t) // 2]
    for key, ls in (("Step 2 lens", "-"), ("compensated", "--")):
        o = shapes[(key, 10)]
        ax[1].plot(tc, np.roll(o, len(o) // 2 - np.argmax(o)) / o.max(), ls, label=key)
    ref_in = P.pulse_at(np.ones_like(freqs, complex), freqs, 10, t)
    ax[1].plot(tc, np.roll(ref_in, len(t) // 2 - np.argmax(ref_in)) / ref_in.max(), ":", c="gray", label="input")
    ax[1].set_xlim(-30, 30)
    ax[1].set_xlabel("Time (fs, peak at 0)")
    ax[1].set_title("10 fs pulse at the focus (Meep)")
    ax[1].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("comp_pulse.png", dpi=200)
    print("saved comp_results.txt and comp_pulse.png")


if __name__ == "__main__":
    {"library": library, "lens": lens, "compare": compare}.get(
        sys.argv[1] if len(sys.argv) > 1 else "", lambda: print(__doc__))()
