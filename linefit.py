"""Reduction of synthetic, position-switched, single-dish spectra."""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import curve_fit

C_KMS = 299792.458
H2O_GHZ = 22.23508


def radio_velocity(frequency_ghz, rest_ghz=H2O_GHZ):
    f = np.asarray(frequency_ghz, float)
    if not (
        np.isfinite(rest_ghz)
        and rest_ghz > 0
        and np.isfinite(f).all()
        and (f > 0).all()
    ):
        raise ValueError("Frequencies must be finite and positive")
    return C_KMS * (rest_ghz - f) / rest_ghz


def switched(on, off, *, calibrator_jy, calibrator_counts):
    """Assume a single linear, frequency-independent gain for this narrow band."""
    on, off = map(lambda a: np.asarray(a, float), (on, off))
    if (
        on.shape != off.shape
        or on.ndim != 1
        or not np.isfinite(on).all()
        or not np.isfinite(off).all()
        or not all(np.isfinite(v) and v > 0 for v in (calibrator_jy, calibrator_counts))
    ):
        raise ValueError("Check count vectors and calibrator values")
    return (on - off) * (calibrator_jy / calibrator_counts)


def gaussian(v, peak, centre, width):
    return peak * np.exp(-0.5 * ((v - centre) / width) ** 2)


@dataclass(frozen=True)
class Fit:
    baseline: np.ndarray
    params: np.ndarray
    covariance: np.ndarray
    noise: float
    area: float
    area_stat: float
    area_scale: float


def fit_line(velocity, flux, window, *, fractional_scale=0.0):
    """Fit a Gaussian with a floating linear baseline, using line-free noise."""
    v, y = map(lambda a: np.asarray(a, float), (velocity, flux))
    if (
        v.ndim != 1
        or v.shape != y.shape
        or v.size < 10
        or not np.isfinite(v).all()
        or not np.isfinite(y).all()
        or not (np.all(np.diff(v) > 0) or np.all(np.diff(v) < 0))
    ):
        raise ValueError("Expected finite paired data on a monotonic grid")
    lo, hi = window
    if not (
        np.isfinite(fractional_scale)
        and fractional_scale >= 0
        and v.min() < lo < hi < v.max()
    ):
        raise ValueError("Check the line window and fractional scale uncertainty")
    inside = (v >= lo) & (v <= hi)
    outside = ~inside
    if inside.sum() < 5 or min((v < lo).sum(), (v > hi).sum()) < 3:
        raise ValueError("Insufficient line or baseline samples")
    dv = v - np.mean(v)
    slope, offset = np.polyfit(dv[outside], y[outside], 1)
    prior = y - (slope * dv + offset)
    noise = np.sqrt(np.dot(prior[outside], prior[outside]) / (outside.sum() - 2))
    peak = prior[inside].max()
    if noise <= 0 or peak <= 0:
        raise ValueError("Expected non-zero noise and a positive emission peak")
    centre = v[inside][prior[inside].argmax()]
    pivot = np.mean(v)

    def model(v, amplitude, mean, sigma, level, gradient):
        return gaussian(v, amplitude, mean, sigma) + level + gradient * (v - pivot)

    pars, cov = curve_fit(
        model,
        v,
        y,
        p0=(peak, centre, (hi - lo) / 7, offset, slope),
        sigma=np.full(v.shape, noise),
        absolute_sigma=True,
        bounds=(
            [0, lo, np.min(abs(np.diff(v))) / 4, -np.inf, -np.inf],
            [np.inf, hi, hi - lo, np.inf, np.inf],
        ),
    )
    if not np.isfinite(cov).all():
        raise ValueError("Singular fit covariance")
    amp, _, width, level, gradient = pars
    factor = np.sqrt(2 * np.pi)
    jac = factor * np.array([width, 0, amp, 0, 0])
    area = factor * amp * width
    return Fit(
        level + gradient * dv,
        pars,
        cov,
        noise,
        area,
        float(np.sqrt(jac @ cov @ jac)),
        fractional_scale * area,
    )
