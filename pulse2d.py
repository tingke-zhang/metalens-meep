"""Step 3: what does the 2D metalens do to a femtosecond pulse?

  python pulse2d.py run       one broadband Meep run of the Step 2 lens -> pulse2d_data.npz
  python pulse2d.py analyze   chromatic focal shift and pulse length at focus -> pulse2d_*.png, pulse2d_results.txt
  python pulse2d.py scale     ideal lens only: grow D from 20 µm to 1 mm at the same NA -> pulse2d_scaling.*

`run` needs ridge_library.csv from `python lens2d.py library` and uses the
same lens as Step 2. `analyze` needs only numpy, scipy and matplotlib.

The lens is compared with an ideal "dispersionless" metalens: an aperture of
the same size whose phase profile is the same at every wavelength. That ideal
lens is computed here from the 2D Rayleigh-Sommerfeld integral, without Meep.
"""
import sys
import numpy as np

C_UM_PER_FS = 0.299792458          # speed of light in µm/fs
BAND = 0.40                        # simulated band, as a fraction of the centre frequency
NFREQ = 121                        # frequency samples across the band
PULSES_FS = [6, 10, 20, 50, 100]   # input pulse lengths (intensity FWHM, transform limited)


# ======================= 1. broadband Meep run =======================
def run(ridges=None, out="pulse2d_data.npz"):
    """ridges: list of (x centre, width) in µm. Default: the Step 2 lens."""
    import meep as mp
    import lens2d as L
    mp.verbosity(0)
    fcen, df = L.FREQ, BAND * L.FREQ
    src_time = mp.GaussianSource(fcen, fwidth=1.2 * df)
    if ridges is None:
        n = int(round(L.LENS_WIDTH / L.PERIOD))
        xs = (np.arange(n) - (n - 1) / 2) * L.PERIOD
        widths, err = L.choose_widths(xs)
        ridges = list(zip(xs, widths))
        print(f"{n} ridges, worst phase error {np.abs(err).max():.3f} x 2pi", flush=True)

    sx = L.LENS_WIDTH + 2 * 2.0 + 2 * L.PML
    cell = mp.Vector3(sx, L.SY)
    src = [mp.Source(src_time, mp.Ez, center=mp.Vector3(0, -L.SY / 2 + L.PML + 0.1),
                     size=mp.Vector3(L.LENS_WIDTH))]
    y0 = L.Y_BASE + L.HEIGHT                     # top of the ridges = "lens plane"

    # reference: all glass. The field at the lens plane is the incident spectrum.
    ref = mp.Simulation(cell_size=cell, resolution=L.RESOLUTION, default_material=L.GLASS_MAT,
                        boundary_layers=[mp.PML(L.PML)], sources=src)
    inc = ref.add_dft_fields([mp.Ez], fcen, df, NFREQ, center=mp.Vector3(0, L.Y_BASE),
                             size=mp.Vector3())
    ref.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, L.Y_BASE), 1e-7))
    e_inc = np.array([ref.get_dft_array(inc, mp.Ez, i) for i in range(NFREQ)]).ravel()
    print("reference run done", flush=True)

    geometry = [L.substrate(mp.inf)] + [L.ridge(x, w) for x, w in ridges]
    sim = mp.Simulation(cell_size=cell, resolution=L.RESOLUTION, geometry=geometry,
                        boundary_layers=[mp.PML(L.PML)], sources=src)
    n2f = sim.add_near2far(fcen, df, NFREQ, mp.Near2FarRegion(
        center=mp.Vector3(0, y0 + 0.5), size=mp.Vector3(sx - 2 * L.PML)))
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, y0 + 0.5), 1e-7))
    print("lens run done, projecting fields", flush=True)

    z_len = 1.4 * L.FOCAL
    ax = sim.get_farfields(n2f, 25, center=mp.Vector3(0, y0 + L.FOCAL), size=mp.Vector3(0, z_len))
    axis = ax["Ez"].reshape(-1, NFREQ)
    z = np.linspace(L.FOCAL - z_len / 2, L.FOCAL + z_len / 2, axis.shape[0])
    # focal-plane line at the centre-wavelength focus
    inten0 = np.abs(axis[:, NFREQ // 2]) ** 2
    f0 = z[np.argmax(inten0)]
    half = 2.0
    fp = sim.get_farfields(n2f, 50, center=mp.Vector3(0, y0 + f0), size=mp.Vector3(2 * half))
    plane = fp["Ez"].reshape(-1, NFREQ)
    xf = np.linspace(-half, half, plane.shape[0])

    freqs = np.array(mp.get_near2far_freqs(n2f))
    np.savez(out, freqs=freqs, e_inc=e_inc, z=z, axis=axis, xf=xf, plane=plane,
             f0=f0, wavelength=L.WAVELENGTH, lens_width=L.LENS_WIDTH, focal=L.FOCAL)
    print(f"saved {out} (focus at the centre wavelength: {f0:.2f} um)")


# ======================= 2. ideal dispersionless lens =======================
def ideal_field(freqs, px, pz, wavelength, lens_width, focal, dx=0.005):
    """Field at points (px, pz) behind a uniform aperture with phase
    phi(x) = -2pi/lambda0 (sqrt(x^2+f^2)-f), the same at every frequency.
    2D Rayleigh-Sommerfeld: U(P) = (ik/2) * integral U(x) (z/r) H1(kr) dx."""
    from scipy.special import hankel1
    x = np.arange(-lens_width / 2 + dx / 2, lens_width / 2, dx)
    phi = -2 * np.pi / wavelength * (np.sqrt(x**2 + focal**2) - focal)
    px, pz = np.atleast_1d(px), np.atleast_1d(pz)
    out = np.zeros((len(px), len(freqs)), complex)
    for j, fr in enumerate(freqs):
        k = 2 * np.pi * fr
        r = np.sqrt((px[:, None] - x[None, :]) ** 2 + pz[:, None] ** 2)
        out[:, j] = (1j * k / 2) * np.sum(np.exp(1j * phi)[None, :] * (pz[:, None] / r)
                                          * hankel1(1, k * r), axis=1) * dx
    return out


def ideal_axis_3d(freqs, z, wavelength, diameter, focal, dr=0.02):
    """On-axis field of the round (3D) version of the ideal lens, from the
    Rayleigh-Sommerfeld integral: U = (1/2pi) * integral U (z/R)(1/R - ik) e^{ikR}/R dA."""
    r = np.arange(dr / 2, diameter / 2, dr)
    phi = -2 * np.pi / wavelength * (np.sqrt(r**2 + focal**2) - focal)
    R = np.sqrt(r**2 + z**2)
    out = np.zeros(len(freqs), complex)
    for j, fr in enumerate(freqs):
        k = 2 * np.pi * fr
        out[j] = np.sum(np.exp(1j * phi) * (z / R) * (1 / R - 1j * k) * np.exp(1j * k * R) / R * r) * dr
    return out


# ======================= 3. analysis =======================
def pulse_at(h, freqs, tau_fs, t_fs):
    """Intensity vs time for a transform-limited Gaussian pulse (intensity FWHM tau)
    centred on the middle frequency, passed through the spectral response h(f).
    Meep's convention is exp(-i omega t)."""
    nu = freqs * C_UM_PER_FS                       # 1/fs
    nu0 = nu[len(nu) // 2]
    amp = np.exp(-(np.pi * tau_fs * (nu - nu0)) ** 2 / (2 * np.log(2)))
    e = (h * amp)[None, :] * np.exp(-2j * np.pi * nu[None, :] * t_fs[:, None])
    return np.abs(e.sum(axis=1)) ** 2


def fwhm(t, y):
    """Full width at half maximum of the main peak, with linear interpolation."""
    i0 = np.argmax(y)
    half = y[i0] / 2
    lo, hi = i0, i0
    while lo > 0 and y[lo - 1] >= half: lo -= 1
    while hi < len(y) - 1 and y[hi + 1] >= half: hi += 1
    def cross(i, j):
        return t[i] + (half - y[i]) * (t[j] - t[i]) / (y[j] - y[i])
    return cross(hi + 1, hi) - cross(lo - 1, lo)


def analyze():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = np.load("pulse2d_data.npz")
    freqs, z, axis, xf, plane = d["freqs"], d["z"], d["axis"], d["xf"], d["plane"]
    lam0, D, F, f0 = float(d["wavelength"]), float(d["lens_width"]), float(d["focal"]), float(d["f0"])
    lam = 1 / freqs
    mid = len(freqs) // 2
    na = np.sin(np.arctan(D / 2 / F))

    # ---- chromatic focal shift ----
    f_meep = z[np.argmax(np.abs(axis) ** 2, axis=0)]
    ideal_axis = ideal_field(freqs, np.zeros_like(z), z, lam0, D, F)
    f_ideal = z[np.argmax(np.abs(ideal_axis) ** 2, axis=0)]
    f_parax = F * lam0 / lam

    # ---- pulse at the focus ----
    h_meep = axis[np.argmin(np.abs(z - f0)), :] / d["e_inc"]
    fi = f_ideal[mid]
    h_ideal = ideal_field(freqs, [0.0], [fi], lam0, D, F)[0]
    # time window: one period of the frequency sampling, centred near the arrival time
    step = (freqs[1] - freqs[0]) * C_UM_PER_FS
    period = 1 / step
    t = np.linspace(-period / 2, period / 2, 4001)
    ptd = (np.sqrt((D / 2) ** 2 + F**2) - F) / C_UM_PER_FS   # edge ray arrives this much later

    rows = []
    shapes = {}
    for tau in PULSES_FS:
        ref_in = pulse_at(np.ones_like(freqs, complex), freqs, tau, t)
        out_m = pulse_at(h_meep, freqs, tau, t)
        out_i = pulse_at(h_ideal, freqs, tau, t)
        rows.append((tau, fwhm(t, ref_in), fwhm(t, out_m), fwhm(t, out_i),
                     out_m.max() / ref_in.max(), out_i.max() / ref_in.max()))
        shapes[tau] = (out_m, out_i)
    rows = np.array(rows)
    # peak intensity relative to the long-pulse limit: how much brightness the stretching costs
    pk_m = rows[:, 4] / rows[-1, 4]
    pk_i = rows[:, 5] / rows[-1, 5]

    lines = [
        f"Lens: D = {D} um, f = {F} um, NA = {na:.3f}, centre wavelength {lam0 * 1000:.0f} nm",
        f"Band simulated: {lam.min() * 1000:.0f}-{lam.max() * 1000:.0f} nm",
        "",
        "Focal length (um) vs wavelength:",
        "  lambda(nm)   Meep    ideal   paraxial f0*lambda0/lambda",
    ]
    for i in np.linspace(0, len(freqs) - 1, 9).astype(int):
        lines.append(f"  {lam[i] * 1000:7.0f}    {f_meep[i]:5.2f}   {f_ideal[i]:5.2f}   {f_parax[i]:5.2f}")
    slope = np.polyfit(lam, f_meep, 1)[0]
    slope_i = np.polyfit(lam, f_ideal, 1)[0]
    lines += [
        f"  df/dlambda near {lam0 * 1000:.0f} nm: Meep {slope * 1e-3:+.4f} um/nm, ideal {slope_i * 1e-3:+.4f} um/nm",
        "",
        f"Pulse-front delay of the edge ray, (sqrt(R^2+f^2)-f)/c = {ptd:.1f} fs",
        "",
        "Pulse at the focus (intensity FWHM, fs; peak relative to the 100 fs case):",
        "  input   Meep lens   ideal lens   peak Meep   peak ideal",
    ]
    for r, a, b in zip(rows, pk_m, pk_i):
        lines.append(f"  {r[1]:5.1f}   {r[2]:9.1f}   {r[3]:10.1f}   {a:9.2f}   {b:10.2f}")
    print("\n".join(lines))
    open("pulse2d_results.txt", "w").write("\n".join(lines) + "\n")

    # ---- figure 1: chromatic focal shift ----
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(lam * 1000, f_meep, "o", ms=3, label="Meep lens")
    ax[0].plot(lam * 1000, f_ideal, "-", label="ideal dispersionless lens")
    ax[0].plot(lam * 1000, f_parax, "--", c="gray", label="paraxial f₀λ₀/λ")
    ax[0].set_xlabel("Wavelength (nm)")
    ax[0].set_ylabel("Focal length (µm)")
    ax[0].set_title("Chromatic focal shift")
    ax[0].legend(fontsize=8)
    im = np.abs(axis) ** 2
    im = im / im.max(axis=0, keepdims=True)
    ax[1].imshow(im, origin="lower", aspect="auto", cmap="inferno",
                 extent=[lam.max() * 1000, lam.min() * 1000, z[0], z[-1]])
    ax[1].invert_xaxis()
    ax[1].set_xlabel("Wavelength (nm)")
    ax[1].set_ylabel("Distance from lens (µm)")
    ax[1].set_title("|Ez|² on axis (each wavelength normalized)")
    for a in ax[:1]:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("pulse2d_chromatic.png", dpi=200)

    # ---- figure 2: pulses ----
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
    def centred(y):
        # the time axis is periodic, so roll the peak to the middle
        return np.roll(y, len(y) // 2 - np.argmax(y))
    tc = t - t[len(t) // 2]
    for k, tau in enumerate([10, 100]):
        out_m, out_i = shapes[tau]
        ref_in = pulse_at(np.ones_like(freqs, complex), freqs, tau, t)
        lim = 3 * max(tau, ptd)
        ax[k].plot(tc, centred(ref_in) / ref_in.max(), c="gray", ls=":", label="input")
        ax[k].plot(tc, centred(out_m) / out_m.max(), label="Meep lens")
        ax[k].plot(tc, centred(out_i) / out_i.max(), "--", label="ideal lens")
        ax[k].set_xlim(-lim, lim)
        ax[k].set_xlabel("Time (fs, peak at 0)")
        ax[k].set_title(f"{tau} fs pulse at the focus")
        ax[k].legend(fontsize=8)
    ax[2].plot(rows[:, 1], rows[:, 2], "o-", label="Meep lens")
    ax[2].plot(rows[:, 1], rows[:, 3], "s--", label="ideal lens")
    ax[2].plot(rows[:, 1], rows[:, 1], ":", c="gray", label="no stretching")
    ax[2].set_xscale("log")
    ax[2].set_yscale("log")
    ax[2].set_xlabel("Input pulse FWHM (fs)")
    ax[2].set_ylabel("Pulse FWHM at focus (fs)")
    ax[2].set_title(f"Stretching (edge-ray delay {ptd:.1f} fs)")
    ax[2].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("pulse2d_pulse.png", dpi=200)

    # ---- figure 3: space-time intensity at the focal plane, 10 fs pulse ----
    nu = freqs * C_UM_PER_FS
    amp = np.exp(-(np.pi * 10 * (nu - nu[mid])) ** 2 / (2 * np.log(2)))
    t_peak = t[np.argmax(shapes[10][0])]             # arrival time of the 10 fs pulse on axis
    tt_shift = np.linspace(-40, 40, 801)
    hp = plane / d["e_inc"][None, :]
    st = np.abs((hp * amp) @ np.exp(-2j * np.pi * nu[:, None] * (tt_shift + t_peak)[None, :])) ** 2
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.imshow(st / st.max(), origin="lower", aspect="auto", cmap="inferno",
              extent=[tt_shift[0], tt_shift[-1], xf[0], xf[-1]])
    ax.set_xlabel("Time (fs)")
    ax.set_ylabel("x at focal plane (µm)")
    ax.set_title("10 fs pulse at the focal plane (Meep lens)")
    fig.tight_layout()
    fig.savefig("pulse2d_spacetime.png", dpi=200)
    print("saved pulse2d_results.txt, pulse2d_chromatic.png, pulse2d_pulse.png, pulse2d_spacetime.png")


def scale():
    """Ideal lens only: keep NA fixed and grow the lens toward real (mm) sizes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lam0, na_f = 0.532, 0.5                      # f = D / 2  ->  NA 0.707, as in the Meep lens
    sizes = [20, 50, 100, 200, 500, 1000]        # aperture D in µm
    taus = [10, 100]
    f0 = 1 / lam0
    freqs = np.linspace(0.85 * f0, 1.15 * f0, 801)
    step = (freqs[1] - freqs[0]) * C_UM_PER_FS
    t = np.linspace(-0.5 / step, 0.5 / step, 20001)
    rows = []
    for D in sizes:
        F = na_f * D
        ptd = (np.sqrt((D / 2) ** 2 + F**2) - F) / C_UM_PER_FS
        row = [D, ptd]
        for h in (ideal_field(freqs, [0.0], [F], lam0, D, F, dx=0.02)[0],   # 2D (cylindrical) lens
                  ideal_axis_3d(freqs, F, lam0, D, F)):                       # 3D (round) lens
            for tau in taus:
                ref_in = pulse_at(np.ones_like(freqs, complex), freqs, tau, t)
                out = pulse_at(h, freqs, tau, t)
                # peak intensity for the same pulse energy at the focus, relative to no stretching
                pk = (out.max() / np.trapezoid(out, t)) / (ref_in.max() / np.trapezoid(ref_in, t))
                row += [fwhm(t, out), pk]
        rows.append(row)
        print(f"D = {D:5.0f} um  edge delay {ptd:6.1f} fs  |  2D: "
              + "  ".join(f"{tau} fs -> {row[2 + 2 * k]:6.1f} fs (peak x{row[3 + 2 * k]:.2f})"
                          for k, tau in enumerate(taus))
              + "  |  3D: "
              + "  ".join(f"{tau} fs -> {row[6 + 2 * k]:6.1f} fs (peak x{row[7 + 2 * k]:.2f})"
                          for k, tau in enumerate(taus)), flush=True)
    rows = np.array(rows)
    np.savetxt("pulse2d_scaling.csv", rows, delimiter=",", fmt="%.4f", comments="",
               header="D_um,edge_delay_fs,2d_fwhm_10fs,2d_peak_10fs,2d_fwhm_100fs,2d_peak_100fs,"
                      "3d_fwhm_10fs,3d_peak_10fs,3d_fwhm_100fs,3d_peak_100fs")

    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
    style = {10: "o", 100: "s"}
    for k, tau in enumerate(taus):
        ax[0].plot(rows[:, 0], rows[:, 6 + 2 * k], style[tau] + "-", c=f"C{k}", label=f"{tau} fs, round lens")
        ax[0].plot(rows[:, 0], rows[:, 2 + 2 * k], style[tau] + "--", c=f"C{k}", mfc="none",
                   label=f"{tau} fs, 2D lens")
        ax[1].plot(rows[:, 0], rows[:, 7 + 2 * k], style[tau] + "-", c=f"C{k}", label=f"{tau} fs, round lens")
        ax[1].plot(rows[:, 0], rows[:, 3 + 2 * k], style[tau] + "--", c=f"C{k}", mfc="none",
                   label=f"{tau} fs, 2D lens")
    ax[0].plot(rows[:, 0], rows[:, 1], ":", c="gray", label="edge-ray delay")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("Lens diameter D (µm), NA 0.707")
    ax[0].set_ylabel("Pulse FWHM at focus (fs)")
    ax[0].set_title("Ideal dispersionless metalens, 532 nm")
    ax[0].legend(fontsize=7)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("Lens diameter D (µm), NA 0.707")
    ax[1].set_ylabel("Peak intensity / unstretched")
    ax[1].set_title("Peak intensity at focus, same pulse energy")
    ax[1].set_ylim(0, 1.05)
    ax[1].legend(fontsize=7)
    for a in ax:
        a.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("pulse2d_scaling.png", dpi=200)
    print("saved pulse2d_scaling.csv and pulse2d_scaling.png")


if __name__ == "__main__":
    {"run": run, "analyze": analyze, "scale": scale}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: print(__doc__))()
