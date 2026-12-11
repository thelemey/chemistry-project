"""Compare the narrow structure of an experiment and an absorbance reference.

Usage: python diagnostics/check_water.py experiment.txt H2O_25T.TXT
Requires numpy and scipy. This independent unmasked fit reports signed amplitudes,
axis factors, and RMS before/after subtraction; it does not write spectra.
"""

import argparse

import numpy as np
from scipy.linalg import cholesky_banded, cho_solve_banded
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar


def spectrum(path):
    data = np.loadtxt(path)
    return data[np.argsort(data[:, 0])].T


class Band:
    def __init__(self, x, y, interval):
        select = (x >= interval[0]) & (x <= interval[1])
        self.x = x[select]
        # With ordinary p=0.5 the LASLS normal equation is I + 2*lambda*D.T@D.
        n = len(self.x)
        penalty = np.zeros((3, n))
        penalty[0] = 6
        penalty[0, [0, -1]] = 1
        penalty[0, [1, -2]] = 5
        penalty[1, :-1] = -4
        penalty[1, [0, -2]] = -2
        penalty[2, :-2] = 1
        penalty *= 2e5
        penalty[0] += 1
        self.factor = cholesky_banded(penalty, lower=True)
        self.signal = self.remove_baseline(y[select])

    def remove_baseline(self, y):
        return y - cho_solve_banded((self.factor, True), y)


def fit(bands, xr, ref):
    y = np.concatenate([band.signal for band in bands])

    def measure(scale):
        model = np.concatenate([
            band.remove_baseline(np.interp(band.x / scale, xr, ref)) for band in bands
        ])
        amplitude = np.clip(model @ y / (model @ model), -300, 300)
        residual = y - amplitude * model
        return np.mean(residual**2), amplitude

    bounds = (0.9997, 1.0003)
    solution = minimize_scalar(lambda scale: measure(scale)[0], bounds=bounds,
                               method="bounded", options={"xatol": 1e-12})
    scale = min((*bounds, solution.x), key=lambda s: measure(s)[0])
    mse, amplitude = measure(scale)
    return amplitude, scale, np.sqrt(np.mean(y**2)), np.sqrt(mse)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment")
    parser.add_argument("reference")
    args = parser.parse_args()
    x, y = spectrum(args.experiment)
    xr, raw_reference = spectrum(args.reference)
    print(f"Experiment: {x[0]:.5f} .. {x[-1]:.5f}; reference: {xr[0]:.6f} .. {xr[-1]:.6f} cm^-1")
    step = np.median(np.diff(xr))
    if not np.allclose(np.diff(xr), step, rtol=0.001):
        raise ValueError("This diagnostic requires a uniformly sampled reference.")

    def broaden(width):
        sigma = width / (np.sqrt(8 * np.log(2)) * step)
        return gaussian_filter1d(raw_reference, sigma, mode="constant", truncate=4)

    ref = broaden(1.25)
    intervals = [(1400, 2000), (3500, 4000), (555, 640), (640, 700)]
    bands = []
    print("Band (cm^-1)            amplitude    axis factor     RMS(before)   RMS(after)")
    for lo, hi in intervals:
        if lo < max(x[0], xr[0]) or hi > min(x[-1], xr[-1]):
            raise ValueError(f"Insufficient coverage in {lo}..{hi}")
        band = Band(x, y, (lo, hi))
        bands.append(band)
        result = fit([band], xr, ref)
        print(f"{lo:6d}..{hi:<6d} {result[0]:14.4f} {result[1]:14.8f} {result[2]:14.7f} {result[3]:12.7f}")
    amplitude, scale, before, after = fit(bands[:2], xr, ref)
    print(f"Both fit bands {amplitude:14.4f} {scale:14.8f} {before:14.7f} {after:12.7f}")

    def width_error(width):
        return fit(bands[:2], xr, broaden(width))[3]

    trial = minimize_scalar(width_error, bounds=(1.1, 1.4), method="bounded")
    best_width = min((1.1, 1.4, trial.x), key=width_error)
    print(f"Free width in both main bands: {best_width:.4f} cm^-1, RMS {width_error(best_width):.7f}")
    print("Applying the joint estimate to each band:")
    for (lo, hi), band in zip(intervals, bands):
        model = band.remove_baseline(np.interp(band.x / scale, xr, ref))
        residual = band.signal - amplitude * model
        largest = np.argmax(np.abs(residual))
        print(f"{lo}..{hi}: RMS {np.sqrt(np.mean(residual**2)):.7f}; "
              f"largest residual {residual[largest]:+.6f} at {band.x[largest]:.2f}")


if __name__ == "__main__":
    main()
