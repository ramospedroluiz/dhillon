"""Fitting criteria for continuous log-logistic lifetimes. Coordinates are (intercept, slope) on log time."""

import math
import numpy as np
from numba import njit, prange

METHODS = ("MLE", "CS", "LME", "MPSE", "LSE", "WLSE", "CVME", "ADE", "RTADE")
C = math.pi**2 + 3
K = 9 * (8 * math.pi**2 + 15) / (4 * (math.pi**2 + 3) ** 2)


@njit
def criterion(x, a, b, method):
    n = len(x)
    loss = ga = gb = haa = hab = hbb = 0.0
    for i in range(n):
        z = a + b * x[i]
        ez = math.exp(-abs(z))
        p = (1.0 if z >= 0 else ez) / (1 + ez)
        q = (ez if z >= 0 else 1.0) / (1 + ez)
        w = p * q
        d = math.log1p(ez)
        left = max(-z, 0.0) + d
        right = max(z, 0.0) + d
        if method == 0 or method == 3:  # MLE or negative log spacings
            loss += left + right
            g, h = p - q, 2 * w
            if method == 3 and i:
                dx = x[i] - x[i - 1]
                gap = b * dx
                denom = -math.expm1(-gap)
                decay = math.exp(-gap)
                loss -= math.log(denom)
                gb -= dx * decay / denom
                hbb += dx**2 * decay / denom**2
        elif method <= 6:  # least squares, weighted least squares, Cramer-von Mises
            target = (i + 1) / (n + 1) if method != 6 else (i + 0.5) / n
            weight = 1.0 if method != 5 else 1 / (target * (1 - target))
            error = p - target
            loss += weight * error**2
            g = 2 * weight * error * w
            h = 2 * weight * w * w  # Gauss-Newton
        elif method == 7:
            wl, wr = (2 * i + 1) / n, (2 * (n - i) - 1) / n
            loss += wl * left + wr * right
            g, h = -wl * q + wr * p, (wl + wr) * w
        else:
            wr = (2 * (n - i) - 1) / n
            loss += -2 * p + wr * right
            g, h = -2 * w + wr * p, w * (wr - 2 * (q - p))
        ga += g
        gb += g * x[i]
        haa += h
        hab += h * x[i]
        hbb += h * x[i] ** 2
    if method == 0:
        loss -= n * math.log(b)
        gb -= n / b
        hbb += n / b**2
    return loss / n, ga / n, gb / n, haa / n, hab / n, hbb / n


@njit
def fit_one(sorted_log_times, method):
    center = np.mean(sorted_log_times)
    scale = np.std(sorted_log_times)
    x = (sorted_log_times - center) / scale
    a, b = 0.0, math.pi / math.sqrt(3.0)
    for it in range(140):
        val, ga, gb, aa, ab, bb = criterion(x, a, b, method)
        if max(abs(ga), abs(gb)) < 2e-9:
            return a - b * center / scale, b / scale
        det = aa * bb - ab * ab
        if det > 1e-13 and aa > 0:
            da, db = (bb * ga - ab * gb) / det, (aa * gb - ab * ga) / det
        else:
            da, db = ga, gb
        step = 1.0
        if db > 0:
            step = min(1.0, 0.8 * b / db)
        for j in range(45):
            na, nb = a - step * da, b - step * db
            nv = criterion(x, na, nb, method)[0]
            if nv <= val - 1e-4 * step * (ga * da + gb * db) + 2e-15:
                break
            step *= 0.5
        a, b = na, nb
    err = criterion(x, a, b, method)
    if max(abs(err[1]), abs(err[2])) < 5e-7:
        return a - b * center / scale, b / scale
    return np.nan, np.nan


@njit(parallel=True)
def fit_batch(samples, methods):
    output = np.empty((len(samples), len(methods), 2))
    for i in prange(len(samples)):
        x = np.sort(samples[i])
        for j in range(len(methods)):
            output[i, j, 0], output[i, j, 1] = fit_one(x, methods[j])
    return output


def estimates(z, standardized_fits, beta, theta):
    """Affine transport of likelihood/EDF fits. L-moments are computed on lifetimes."""
    n = z.shape[1]
    out = np.zeros((len(z), len(METHODS), 2))
    slots = [0, 3, 4, 5, 6, 7, 8]
    out[:, slots, 0] = standardized_fits[:, :, 0] + standardized_fits[:, :, 1] * np.log(theta)
    out[:, slots, 1] = standardized_fits[:, :, 1] * beta
    out[:, 1, :] = out[:, 0, :] * (1 - K / n)
    times = np.exp((np.sort(z, axis=1) - np.log(theta)) / beta)
    l1 = times.mean(axis=1)
    l2 = (times * ((2 * np.arange(n) - (n - 1)) / (n - 1))).mean(axis=1)
    shape = l1 / l2
    out[:, 2, 0] = shape * np.log(np.pi / (shape * np.sin(np.pi / shape) * l1))
    out[:, 2, 1] = shape
    return out
