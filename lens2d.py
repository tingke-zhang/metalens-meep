"""2D metalens: build a ridge library, design a lens, and measure its focus.

  python lens2d.py library   sweep ridge width -> ridge_library.csv / .png
  python lens2d.py lens      design and simulate the lens -> lens2d_results.txt, lens2d_focus.png, lens2d_field.png

Run `library` first; `lens` reads ridge_library.csv.
In 2D, each "pillar" is a ridge that is infinitely long in z, so this library
is NOT the same as the 3D pillar library from pillar.py. All lengths in µm.
"""
import sys
import numpy as np
import meep as mp

mp.verbosity(0)

# ---------- parameters you can change ----------
WAVELENGTH = 0.532
PERIOD = 0.250
HEIGHT = 0.600
N_RIDGE = 2.42          # TiO2, lossless
N_GLASS = 1.46
RESOLUTION = 100        # PERIOD * RESOLUTION must be an integer
WIDTHS = np.arange(0.030, 0.2201, 0.005)
LENS_WIDTH = 20.0       # lens aperture D
FOCAL = 10.0            # design focal length f
MIN_T = 0.75            # skip ridges that transmit less than this
# -----------------------------------------------

FREQ = 1 / WAVELENGTH
PML = 1.0
GLASS = 1.0
AIR = 1.1               # chosen so the cell height is a whole number of pixels
SY = PML + GLASS + HEIGHT + AIR + PML
Y_BASE = -SY / 2 + PML + GLASS            # top surface of the glass
SRC = mp.GaussianSource(FREQ, fwidth=0.2 * FREQ)
GLASS_MAT = mp.Medium(index=N_GLASS)
RIDGE_MAT = mp.Medium(index=N_RIDGE)


def substrate(width):
    return mp.Block(size=mp.Vector3(width, PML + GLASS, mp.inf),
                    center=mp.Vector3(0, Y_BASE - (PML + GLASS) / 2), material=GLASS_MAT)


def ridge(x, w):
    return mp.Block(size=mp.Vector3(w, HEIGHT, mp.inf),
                    center=mp.Vector3(x, Y_BASE + HEIGHT / 2), material=RIDGE_MAT)


# ======================= 1. ridge library =======================
def unit_cell(w, incident=None, glass_only=False):
    """One period, periodic in x. Light (Ez, parallel to the ridge) travels +y."""
    geometry = [] if glass_only else [substrate(mp.inf)] + ([ridge(0, w)] if w > 0 else [])
    sim = mp.Simulation(
        cell_size=mp.Vector3(PERIOD, SY), resolution=RESOLUTION, geometry=geometry,
        default_material=GLASS_MAT if glass_only else mp.air,
        boundary_layers=[mp.PML(PML, direction=mp.Y)], k_point=mp.Vector3(),
        sources=[mp.Source(SRC, mp.Ez, center=mp.Vector3(0, -SY / 2 + PML + 0.1),
                           size=mp.Vector3(PERIOD))])
    y_refl, y_tran = -SY / 2 + PML + 0.3, SY / 2 - PML - 0.1
    line = mp.Vector3(PERIOD)
    refl = sim.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(0, y_refl), size=line))
    tran = sim.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(0, y_tran), size=line))
    dft = sim.add_dft_fields([mp.Ez], FREQ, 0, 1, center=mp.Vector3(0, y_tran), size=line)
    if incident is not None:
        sim.load_minus_flux_data(refl, incident)
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, y_tran), 1e-6))
    return (mp.get_fluxes(refl)[0], mp.get_fluxes(tran)[0],
            np.mean(sim.get_dft_array(dft, mp.Ez, 0)), sim.get_flux_data(refl))


def library():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    power, _, _, data = unit_cell(0, glass_only=True)
    _, _, bare, _ = unit_cell(0, incident=data)
    rows = []
    for w in WIDTHS:
        refl, tran, field, _ = unit_cell(w, incident=data)
        T, R = tran / power, -refl / power
        phase = np.angle(field / bare) / (2 * np.pi) % 1
        rows.append((w * 1000, T, R, phase))
        print(f"{w * 1000:4.0f} nm   T = {T:.3f}   T + R = {T + R:.3f}   phase = {phase:.3f} x 2pi", flush=True)
    rows = np.array(rows)
    rows[:, 3] = np.unwrap(rows[:, 3], period=1)
    np.savetxt("ridge_library.csv", rows, delimiter=",", fmt="%.5f", comments="",
               header="width_nm,T,R,phase_over_2pi")
    good = rows[:, 1] >= MIN_T
    fig, (a, b) = plt.subplots(2, 1, sharex=True, figsize=(6, 6))
    a.plot(rows[:, 0], rows[:, 3], "o-")
    a.set_ylabel("Phase / 2π")
    b.plot(rows[:, 0], rows[:, 1], "o-")
    b.axhline(MIN_T, ls="--", c="gray")
    b.set_ylabel("Transmission")
    b.set_xlabel("Ridge width (nm)")
    for ax in (a, b):
        ax.grid(alpha=0.3)
    fig.suptitle("2D ridge library (Ez along the ridge)")
    fig.tight_layout()
    fig.savefig("ridge_library.png", dpi=200)
    print(f"phase range with T >= {MIN_T}: {np.ptp(rows[good, 3]):.2f} x 2pi")


# ======================= 2. lens =======================
def choose_widths(xs):
    """For each ridge position, pick the library ridge whose phase is closest to the target."""
    lib = np.loadtxt("ridge_library.csv", delimiter=",", skiprows=1)
    lib = lib[lib[:, 1] >= MIN_T]
    target = -(np.sqrt(xs**2 + FOCAL**2) - FOCAL) / WAVELENGTH      # in units of 2pi
    # wrapped distance on the phase circle, for every (position, library entry) pair
    diff = (target[:, None] - lib[None, :, 3] + 0.5) % 1 - 0.5
    best = np.argmin(np.abs(diff), axis=1)
    err = diff[np.arange(len(xs)), best]
    return lib[best, 0] / 1000, err


def lens():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = int(round(LENS_WIDTH / PERIOD))
    xs = (np.arange(n) - (n - 1) / 2) * PERIOD
    widths, err = choose_widths(xs)
    na = np.sin(np.arctan(LENS_WIDTH / 2 / FOCAL))
    print(f"{n} ridges, NA = {na:.3f}, worst phase error {np.abs(err).max():.3f} x 2pi")

    sx = LENS_WIDTH + 2 * 2.0 + 2 * PML
    cell = mp.Vector3(sx, SY)
    src = [mp.Source(SRC, mp.Ez, center=mp.Vector3(0, -SY / 2 + PML + 0.1),
                     size=mp.Vector3(LENS_WIDTH))]
    y_n2f = Y_BASE + HEIGHT + 0.5
    n2f_size = mp.Vector3(sx - 2 * PML)

    # reference: all glass, to measure the power launched through the aperture
    ref = mp.Simulation(cell_size=cell, resolution=RESOLUTION, default_material=GLASS_MAT,
                        boundary_layers=[mp.PML(PML)], sources=src)
    inc = ref.add_flux(FREQ, 0, 1, mp.FluxRegion(center=mp.Vector3(0, -SY / 2 + PML + 0.4),
                                                 size=mp.Vector3(sx - 2 * PML)))
    ref.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(), 1e-6))
    p_inc = mp.get_fluxes(inc)[0]

    geometry = [substrate(mp.inf)] + [ridge(x, w) for x, w in zip(xs, widths)]
    sim = mp.Simulation(cell_size=cell, resolution=RESOLUTION, geometry=geometry,
                        boundary_layers=[mp.PML(PML)], sources=src)
    n2f = sim.add_near2far(FREQ, 0, 1, mp.Near2FarRegion(center=mp.Vector3(0, y_n2f), size=n2f_size))
    sim.run(until_after_sources=mp.stop_when_fields_decayed(20, mp.Ez, mp.Vector3(0, y_n2f), 1e-6))

    # field along the optical axis, measured from the top of the ridges
    y0 = Y_BASE + HEIGHT
    zs_len = 1.4 * FOCAL
    ax_ff = sim.get_farfields(n2f, 50, center=mp.Vector3(0, y0 + FOCAL), size=mp.Vector3(0, zs_len))
    axis = np.abs(ax_ff["Ez"].ravel()) ** 2
    zs = np.linspace(FOCAL - zs_len / 2, FOCAL + zs_len / 2, len(axis))
    f_meas = zs[np.argmax(axis)]

    # field across the focal plane
    half = 1.5 * LENS_WIDTH
    ff = sim.get_farfields(n2f, 40, center=mp.Vector3(0, y0 + f_meas), size=mp.Vector3(2 * half))
    ez, hx = ff["Ez"].ravel(), ff["Hx"].ravel()
    xf = np.linspace(-half, half, len(ez))
    inten = np.abs(ez) ** 2
    sy = np.real(np.conj(ez) * hx)              # Poynting flux along +y
    sy *= np.sign(np.trapezoid(sy, xf))
    peak = inten.max()
    i0 = np.argmax(inten)
    lo, hi = i0, i0
    while lo > 0 and inten[lo - 1] >= peak / 2: lo -= 1
    while hi < len(inten) - 1 and inten[hi + 1] >= peak / 2: hi += 1
    def cross(i, j):                           # linear interpolation of the half-max crossing
        return xf[i] + (peak / 2 - inten[i]) * (xf[j] - xf[i]) / (inten[j] - inten[i])
    fwhm = cross(hi + 1, hi) - cross(lo - 1, lo)
    fwhm_th = 0.443 * WAVELENGTH / na          # diffraction limit for a 1D (cylindrical) lens
    win = np.abs(xf - xf[i0]) <= 1.5 * fwhm    # 3 x FWHM window around the spot
    eff = np.trapezoid(sy[win], xf[win]) / p_inc
    t_all = np.trapezoid(sy, xf) / p_inc

    lines = [
        f"Design: D = {LENS_WIDTH} um, f = {FOCAL} um, NA = {na:.3f}, wavelength = {WAVELENGTH * 1000:.0f} nm",
        f"Focal length: {f_meas:.2f} um (design {FOCAL:.2f}, error {100 * (f_meas - FOCAL) / FOCAL:+.1f}%)",
        f"Spot FWHM: {fwhm * 1000:.0f} nm (diffraction limit {fwhm_th * 1000:.0f} nm, ratio {fwhm / fwhm_th:.2f})",
        f"Focusing efficiency (3 x FWHM): {100 * eff:.1f}% of incident power",
        f"Power reaching the focal plane: {100 * t_all:.1f}%",
    ]
    print("\n".join(lines))
    open("lens2d_results.txt", "w").write("\n".join(lines) + "\n")

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    ax[0].plot(xs, widths * 1000, ".")
    ax[0].set_xlabel("Position x (µm)")
    ax[0].set_ylabel("Ridge width (nm)")
    ax[0].set_title("Lens layout")
    ax[1].plot(zs, axis / axis.max())
    ax[1].axvline(FOCAL, ls="--", c="gray", label="design f")
    ax[1].set_xlabel("Distance from lens (µm)")
    ax[1].set_ylabel("|Ez|² (norm.)")
    ax[1].set_title("Along the axis")
    ax[1].legend()
    m = np.abs(xf) <= 3
    ax[2].plot(xf[m], inten[m] / peak)
    k = np.pi * 2 * na / WAVELENGTH * xf[m]
    ax[2].plot(xf[m], np.sinc(k / np.pi) ** 2, "--", c="gray", label="ideal lens")
    ax[2].set_xlabel("x at focal plane (µm)")
    ax[2].set_title(f"Focal spot, FWHM {fwhm * 1000:.0f} nm")
    ax[2].legend()
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("lens2d_focus.png", dpi=200)

    # intensity map of the light leaving the lens
    mx, my = 0.4 * LENS_WIDTH, 1.6 * FOCAL
    fm = sim.get_farfields(n2f, 10, center=mp.Vector3(0, y0 + 0.2 + my / 2), size=mp.Vector3(2 * mx, my))
    img = np.abs(fm["Ez"]) ** 2
    fig, ax = plt.subplots(figsize=(5, 5.5))
    ax.imshow(img.T, origin="lower", extent=[-mx, mx, 0.2, 0.2 + my], cmap="inferno", aspect="auto",
              vmax=np.percentile(img, 99.9))
    ax.axhline(FOCAL, ls="--", c="w", lw=0.8)
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("Distance from lens (µm)")
    ax.set_title("|Ez|² after the lens (dashed: design f)")
    fig.tight_layout()
    fig.savefig("lens2d_field.png", dpi=200)
    print("saved lens2d_results.txt, lens2d_focus.png and lens2d_field.png")


if __name__ == "__main__":
    {"library": library, "lens": lens}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: print(__doc__))()
