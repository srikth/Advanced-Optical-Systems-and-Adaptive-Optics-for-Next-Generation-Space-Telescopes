
import numpy as np
import matplotlib.pyplot as plt

RNG = np.random.default_rng(3)
N = 128                    # pixels across the pupil grid
WAVELENGTH = 550.0         # nm
SENSOR_NOISE = 5.0         # nm rms per pixel per measurement
GAIN = 0.4                 # integrator gain
STEPS = 60

x = np.linspace(-1, 1, N)
X, Y = np.meshgrid(x, x)


def segmented_pupil(pitch=0.4, gap=0.012):
    """Hexagonal segments: each pixel belongs to its nearest segment centre."""
    centres = []
    for q in range(-2, 3):
        for r in range(-2, 3):
            if abs(q + r) <= 2:
                centres.append((pitch * (q + r / 2), pitch * r * np.sqrt(3) / 2))
    centres = np.array(centres)
    d = np.stack([np.hypot(X - cx, Y - cy) for cx, cy in centres])
    seg = np.argmin(d, axis=0)
    hexr = np.zeros_like(X)
    for i, (cx, cy) in enumerate(centres):
        dx, dy = X - cx, Y - cy
        h = np.max([abs(dx * np.cos(a) + dy * np.sin(a))
                    for a in np.radians([0, 60, 120])], axis=0)
        hexr = np.where(seg == i, h, hexr)
    return hexr < pitch / 2 - gap / 2, seg, centres


PUPIL, SEG, CENTRES = segmented_pupil()


def remove_piston(phase):
    return phase - phase[PUPIL].mean()


def initial_error():
    """Wavefront error in nm after coarse alignment."""
    w = np.zeros_like(X)
    for i, (cx, cy) in enumerate(CENTRES):
        piston, tip, tilt = RNG.normal(0, [50, 120, 120])
        w = np.where(SEG == i, piston + tip * (X - cx) + tilt * (Y - cy), w)
    w += 40 * (X**2 - Y**2) + 30 * (2 * (X**2 + Y**2) - 1)   # astigmatism, defocus
    return remove_piston(w * PUPIL) * PUPIL


def drift_mode():
    """Thermal drift direction (coma-like)."""
    m = remove_piston((3 * (X**2 + Y**2) - 2) * X) * PUPIL
    return m / m[PUPIL].std()


def influence_matrix(n_act):
    """Gaussian influence functions on an n_act x n_act actuator grid."""
    a = np.linspace(-1, 1, n_act)
    sigma = 0.75 * (a[1] - a[0])
    cols = [np.exp(-((X - ax)**2 + (Y - ay)**2) / (2 * sigma**2))[PUPIL]
            for ay in a for ax in a if np.hypot(ax, ay) <= 1.1]
    return np.array(cols).T


def reconstructor(H, reg=1e-2):
    """Regularised least-squares command matrix."""
    return np.linalg.solve(H.T @ H + reg * np.eye(H.shape[1]), H.T)


def psf(phase_nm):
    field = PUPIL * np.exp(2j * np.pi * phase_nm / WAVELENGTH)
    pad = np.zeros((4 * N, 4 * N), complex)
    pad[:N, :N] = field
    I = np.abs(np.fft.fftshift(np.fft.fft2(pad)))**2
    return I / PUPIL.sum()**2                     # perfect peak = 1


def strehl(phase_nm):
    return abs(np.mean(np.exp(2j * np.pi * phase_nm[PUPIL] / WAVELENGTH)))**2


def closed_loop(error, n_act, noise=SENSOR_NOISE, gain=GAIN, drift=1.0):
    H = influence_matrix(n_act)
    R = reconstructor(H)
    mode = drift_mode()
    cmd = np.zeros(H.shape[1])
    history = []
    for t in range(STEPS):
        wave = error + drift * t * mode           # drift in nm rms per step
        residual = wave.copy()
        residual[PUPIL] -= H @ cmd
        residual = remove_piston(residual) * PUPIL
        history.append(residual[PUPIL].std())
        measured = residual[PUPIL] + RNG.normal(0, noise, PUPIL.sum())
        cmd += gain * (R @ (measured - measured.mean()))
    return residual, np.array(history)


def main():
    error = initial_error()
    print(f"Initial: {error[PUPIL].std():.1f} nm rms, Strehl {strehl(error):.3f}")

    results = {}
    for n_act in (12, 24, 40):
        res, hist = closed_loop(error, n_act)
        results[n_act] = res, hist
        print(f"{n_act}x{n_act} DM: {hist[-1]:5.1f} nm rms, Strehl {strehl(res):.3f}")

    best = results[40][0]
    fig, ax = plt.subplots(2, 3, figsize=(14, 8.5))
    for a, w, title in ((ax[0, 0], error, "Before (nm)"), (ax[0, 1], best, "After, 40x40 DM (nm)")):
        im = a.imshow(np.where(PUPIL, w, np.nan), cmap="RdBu_r", origin="lower")
        a.set_title(title)
        fig.colorbar(im, ax=a, shrink=0.8)

    for n_act, (_, hist) in results.items():
        ax[0, 2].semilogy(hist, label=f"{n_act}x{n_act}")
    ax[0, 2].set(title="Convergence", xlabel="loop step", ylabel="nm rms")
    ax[0, 2].legend()

    c = 2 * N
    for a, w, title in ((ax[1, 0], error, "PSF before"), (ax[1, 1], best, "PSF after")):
        a.imshow(np.log10(psf(w)[c - 60:c + 60, c - 60:c + 60] + 1e-7),
                 cmap="inferno", vmin=-6, vmax=0, origin="lower")
        a.set_title(title + " (log)")

    gains = np.linspace(0.05, 1.0, 12)
    for noise in (2, 10, 30):
        ax[1, 2].plot(gains, [closed_loop(error, 24, noise, g)[1][-15:].mean() for g in gains],
                      label=f"noise {noise} nm")
    ax[1, 2].set(title="Gain trade-off (24x24)", xlabel="loop gain", ylabel="nm rms")
    ax[1, 2].legend()

    plt.tight_layout()
    plt.savefig("ao_results.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
