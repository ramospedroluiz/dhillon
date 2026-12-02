"""Rebuild the parameter and stress-strength Monte Carlo tables."""

from pathlib import Path
import csv
import numpy as np
from scipy.special import expit, roots_legendre
from fitted import METHODS, C, fit_batch, estimates
from numba import set_num_threads, get_num_threads

HERE = Path(__file__).resolve().parents[1]
RESULTS = HERE / "results"
NREP = 10000
SIZES = (20, 40, 60, 80, 100, 120)
PARAM = ((3, 0.5), (4, 2), (2, 3), (3, 0.05))  # beta, theta
STRESS = (((2, 3), (3, 1.5)), ((2, 3), (2, 3)), ((1.35, 0.16), (1.52, 0.13)))
nodes, weights = roots_legendre(160)
logit_nodes = np.log1p(nodes) - np.log1p(-nodes)
weights = weights / 2


def reliability(first, second, gradient=False):
    """Pairs in (alpha,beta) order. Integrate over a uniform strength quantile."""
    a1, b1 = first.T
    a2, b2 = second.T
    ratio = b2 / b1
    base = logit_nodes[None, :] - a1[:, None]
    prob = expit(a2[:, None] + ratio[:, None] * base)
    val = np.sum(prob * weights, axis=1)
    if not gradient:
        return val
    d = prob * (1 - prob) * weights
    mass = d.sum(axis=1)
    slope = (d * base).sum(axis=1) / b1
    return val, np.column_stack((-ratio * mass, -ratio * slope, mass, slope))


def var_linear(par, g, n):
    a, b = par.T
    return (3 * g[:, 0] ** 2 + 9 / C * (a * g[:, 0] + b * g[:, 1]) ** 2) / n


def interval(first, second, n1, n2):
    val, g = reliability(first, second, True)
    se = np.sqrt(var_linear(first, g[:, :2], n1) + var_linear(second, g[:, 2:], n2))
    return val, se


def write_table(name, rows):
    with (RESULTS / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    set_num_threads(min(8, get_num_threads()))
    RESULTS.mkdir(exist_ok=True)
    param_rows, stress_rows = [], []
    for n in SIZES:
        rng = np.random.default_rng(np.random.SeedSequence([20261201, n]))
        samples = [rng.logistic(size=(NREP, n)) for _ in range(2)]
        fits = [fit_batch(x, np.array([0, 3, 4, 5, 6, 7, 8])) for x in samples]
        if any(not np.isfinite(y).all() for y in fits):
            raise RuntimeError(f"Fit failed at n={n}; keep the original sample and investigate")
        for beta, theta in PARAM:
            out = estimates(samples[0], fits[0], beta, theta)
            for j, name in enumerate(METHODS):
                ah, bh = out[:, j, :].T
                ea, eb = ah - np.log(theta), bh - beta
                param_rows.append(
                    dict(
                        beta=beta,
                        theta=theta,
                        n=n,
                        method=name,
                        bias_alpha=ea.mean(),
                        mse_alpha=(ea**2).mean(),
                        mre_beta=(bh / beta).mean(),
                        mse_beta=(eb**2).mean(),
                        mcse_bias_alpha=ea.std(ddof=1) / np.sqrt(NREP),
                        mcse_mre_beta=(bh / beta).std(ddof=1) / np.sqrt(NREP),
                        replicates=NREP,
                    )
                )
        for label, (p1, p2) in zip("ABC", STRESS):
            t1 = np.array([[np.log(p1[1]), p1[0]]])
            t2 = np.array([[np.log(p2[1]), p2[0]]])
            truth = reliability(t1, t2)[0]
            first = estimates(samples[0], fits[0], *p1)
            second = estimates(samples[1], fits[1], *p2)
            for j, name in enumerate(METHODS):
                values = []
                sds = []
                for start in range(0, NREP, 500):
                    sl = slice(start, start + 500)
                    if j < 2:
                        v, sd = interval(first[sl, j], second[sl, j], n, n)
                        sds.extend(sd)
                    else:
                        v = reliability(first[sl, j], second[sl, j])
                    values.extend(v)
                err = np.array(values) - truth
                cp = np.mean(abs(err) <= 1.95996398454 * np.array(sds)) if j < 2 else None
                stress_rows.append(
                    dict(
                        scenario=label,
                        n=n,
                        method=name,
                        true_R=truth,
                        bias=err.mean(),
                        mse=(err**2).mean(),
                        coverage=cp,
                        mcse_bias=err.std(ddof=1) / np.sqrt(NREP),
                        replicates=NREP,
                    )
                )
        print(f"Finished n={n}", flush=True)
    write_table("parameters.csv", param_rows)
    write_table("stress_strength.csv", stress_rows)


if __name__ == "__main__":
    main()
