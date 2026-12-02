"""Independent objective functions, numerical gradient and quadrature checks."""

import numpy as np
from scipy import integrate, optimize, special, stats
from fitted import fit_one, fit_batch, estimates
from simulation import reliability

rng = np.random.default_rng(405)
for n in (20, 60, 120):
    for theta, beta in [(0.05, 3.0), (2.0, 4.0)]:
        z = np.sort(rng.logistic(size=n))
        x = (z - np.log(theta)) / beta
        ids = np.array([0, 3, 4, 5, 6, 7, 8])
        transported = estimates(z[None, :], fit_batch(z[None, :], ids), beta, theta)[0]
        ranks = np.arange(1, n + 1)
        t = ranks / (n + 1)

        def objective(y, m):
            a = y[0]
            b = np.exp(y[1])
            v = a + b * x
            p = special.expit(v)
            if m == 0:
                return -np.sum(np.log(b) + stats.logistic.logpdf(v))
            if m == 3:
                return -np.log(np.diff(np.r_[0, p, 1])).sum()
            if m == 4:
                return np.sum((p - t) ** 2)
            if m == 5:
                return np.sum((p - t) ** 2 / (t * (1 - t)))
            if m == 6:
                return np.sum((p - (ranks - 0.5) / n) ** 2)
            if m == 7:
                return -np.sum((2 * ranks - 1) * (np.log(p) + np.log1p(-p[::-1]))) / n
            return -2 * p.sum() - np.dot((2 * ranks - 1) / n, np.log1p(-p[::-1]))

        for m in ids:
            a, b = fit_one(x, m)
            ref = optimize.minimize(
                objective,
                [np.log(theta), np.log(beta)],
                args=(m,),
                method="Nelder-Mead",
                options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 400},
            )
            np.testing.assert_allclose(
                [a, b], [ref.x[0], np.exp(ref.x[1])], rtol=3e-5, atol=1e-5
            )
            np.testing.assert_allclose([a, b], transported[m], atol=1e-6, rtol=1e-6)
for par in (
    np.array([np.log(3), 2, np.log(1.5), 3]),
    np.array([np.log(0.16), 1.35, np.log(0.13), 1.52]),
):

    def fun(p):
        return reliability(p[None, :2], p[None, 2:])[0]

    def direct(u):
        return special.expit(par[2] + (par[3] / par[1]) * (special.logit(u) - par[0]))

    q = integrate.quad(direct, 0, 1, epsabs=1e-12)[0]
    result, g = reliability(par[None, :2], par[None, 2:], True)
    np.testing.assert_allclose(result, q, atol=2e-8)
    fd = np.array([(fun(par + u * 1e-5) - fun(par - u * 1e-5)) / 2e-5 for u in np.eye(4)])
    np.testing.assert_allclose(g[0], fd, atol=2e-8)
print("Independent objective, affine transformation, quadrature and gradient checks passed.")
