"""Rebuild exact-time application, goodness-of-fit bootstrap, benchmark fits and graphics."""

import csv, json
import numpy as np
from scipy import stats, optimize, special, integrate
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numba import set_num_threads, get_num_threads
from fitted import K, C, fit_one, fit_batch
from simulation import interval, write_table, RESULTS, HERE

B = 10000


def negative_loglik(logpar, x, kind):
    shape, rate = np.exp(logpar)
    if kind == "GE":
        ll = np.log(shape * rate) - rate * x + (shape - 1) * np.log(-np.expm1(-rate * x))
    elif kind == "EP":
        ll = (
            np.log(shape * rate)
            - rate * x
            - shape * np.exp(-rate * x)
            - np.log(-np.expm1(-shape))
        )
    else:
        ll = (
            (shape + 1) * np.log(rate)
            - np.log(rate + shape)
            - special.gammaln(shape)
            + (shape - 1) * np.log(x)
            + np.log1p(x)
            - rate * x
        )
    return -ll.sum()


def benchmarks(x, par):
    a, b = par
    ll = (
        np.log(b)
        - np.log(x)
        - np.logaddexp(0, -(a + b * np.log(x)))
        - np.logaddexp(0, a + b * np.log(x))
    ).sum()
    fits = {"Dhillon": (ll, 2)}
    distributions = {}
    for name, dist in [
        ("Gamma", stats.gamma),
        ("Weibull", stats.weibull_min),
        ("Lognormal", stats.lognorm),
    ]:
        pars = dist.fit(x, floc=0)
        fitted = dist(*pars)
        distributions[name] = fitted
        fits[name] = (fitted.logpdf(x).sum(), 2)
    for name in ["GE", "EP", "WL"]:
        optim = []
        for shape in [0.2, 1.0, 4.0]:
            res = optimize.minimize(
                negative_loglik,
                np.log([shape, 1 / x.mean()]),
                args=(x, name),
                method="L-BFGS-B",
                bounds=[(-22, 10), (-15, 10)],
                options={"ftol": 1e-14, "maxiter": 500},
            )
            if res.success and np.isfinite(res.fun):
                optim.append(res)
        if not optim:
            raise ArithmeticError(name)
        best = min(optim, key=lambda o: o.fun)
        if name == "EP":
            ll0 = -len(x) * (1 + np.log(x.mean()))
            if -best.fun <= ll0 + 1e-6:
                fits["Exponential (EP limit)"] = (ll0, 1)
                continue
        fits[name] = (-best.fun, 2)
    return fits, distributions


def ks(x, pars):
    z = np.sort(np.log(x), axis=-1)
    n = z.shape[-1]
    z = pars[..., 0, None] + pars[..., 1, None] * z
    f = special.expit(z)
    return np.maximum(
        np.max(np.arange(1, n + 1) / n - f, axis=-1), np.max(f - np.arange(n) / n, axis=-1)
    )


def grouped(days):
    # Preserve every record; coarsen the fractional field using a known rule.
    bins, counts = np.unique(np.floor(days + 0.5), return_counts=True)
    lo = np.maximum(0.0, bins - 0.5)
    hi = bins + 0.5
    positive = lo > 0

    def nll(par):
        a, logb = par
        b = np.exp(logb)
        zh = a + b * np.log(hi)
        lp = -np.logaddexp(0.0, -zh)
        zl = a + b * np.log(lo[positive])
        lp[positive] += -np.logaddexp(0.0, zl) + np.log(-np.expm1(zl - zh[positive]))
        return -counts @ lp

    a, b = fit_one(np.sort(np.log(days)), 0)
    fit = optimize.minimize(
        nll, [a, np.log(b)], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-11}
    )
    if not fit.success:
        raise RuntimeError("Grouped fit failed")
    return np.array([fit.x[0], np.exp(fit.x[1])])


def run():
    RESULTS.mkdir(exist_ok=True)
    set_num_threads(min(8, get_num_threads()))
    with (HERE / "data" / "engine_intervals.csv").open() as f:
        records = list(csv.DictReader(f))
    fits = {}
    distributions = {}
    data = {}
    outcome = {}
    crit = []
    groups = []
    for im, m in enumerate("AB"):
        rows = [r for r in records if r["machine"] == m]
        x = np.array([float(r["days"]) for r in rows])
        data[m] = x
        assert len(np.unique(x)) == len(x) and np.all(x > 0)
        n = len(x)
        mle = np.array(fit_one(np.sort(np.log(x)), 0))
        par = mle * (1 - K / n)
        fits[m] = par
        obs = float(ks(x, par))
        rng = np.random.default_rng(711230 + im)
        # Generate and refit the same estimator in each bootstrap sample.
        bx = (rng.logistic(size=(B, n)) - par[0]) / par[1]
        fitted = fit_batch(bx, np.array([0]))[:, 0, :] * (1 - K / n)
        assert np.isfinite(fitted).all()
        boot = ks(np.exp(bx), fitted)
        exceed = int(np.sum(boot >= obs))
        p = (exceed + 1) / (B + 1)
        fm, distributions[m] = benchmarks(x, mle)
        for name, (lik, k) in fm.items():
            aic = 2 * k - 2 * lik
            crit.append(
                dict(
                    machine=m,
                    model=name,
                    k=k,
                    logLik=lik,
                    AIC=aic,
                    AICc=aic + 2 * k * (k + 1) / (n - k - 1),
                    BIC=k * np.log(n) - 2 * lik,
                )
            )
        group = grouped(x)
        groups.append(group)
        outcome[m] = dict(
            n=n,
            minimum=x.min(),
            maximum=x.max(),
            median=np.median(x),
            fitted_median=np.exp(-par[0] / par[1]),
            mle_beta=mle[1],
            mle_alpha=mle[0],
            cs_beta=par[1],
            cs_alpha=par[0],
            cs_theta=np.exp(par[0]),
            se_beta=np.sqrt(9 * par[1] ** 2 / C / n),
            se_alpha=np.sqrt((3 + 9 * par[0] ** 2 / C) / n),
            D=obs,
            uncalibrated_p=stats.kstwo.sf(obs, n),
            exceed=exceed,
            p=p,
            mcse=np.sqrt(p * (1 - p) / B),
            grouped_alpha=group[0],
            grouped_beta=group[1],
        )
        # Exact empirical survival, including the drop to zero at the final event.
        sx = np.sort(x)
        grid = np.geomspace(sx[0] * 0.8, sx[-1] * 1.15, 420)
        fig, ax = plt.subplots(figsize=(4.9, 3.15), layout="constrained")
        ax.step(
            np.r_[grid[0], sx],
            np.r_[1, 1 - np.arange(1, n + 1) / n],
            where="post",
            color=".25",
            label="Empirical",
            lw=1.3,
        )
        ax.plot(
            grid,
            special.expit(-par[0] - par[1] * np.log(grid)),
            lw=1.7,
            color="#205A87",
            label="Log-logistic (Cox–Snell)",
        )
        ax.set(
            xlabel="Interval between interventions (days)",
            ylabel="Survival probability",
            xscale="log",
            ylim=(-0.025, 1.025),
            xlim=(grid[0], grid[-1]),
        )
        ax.legend(frameon=False, fontsize=8)
        ax.spines[["right", "top"]].set_visible(False)
        fig.savefig(RESULTS / f"SurvivalMachine{m}.pdf", metadata={"CreationDate": None})
        plt.close(fig)
    p1 = fits["A"][None, :]
    p2 = fits["B"][None, :]
    val, se = interval(p1, p2, len(data["A"]), len(data["B"]))
    outcome["stress"] = dict(
        R=val[0],
        se=se[0],
        lower=val[0] - 1.95996398454 * se[0],
        upper=val[0] + 1.95996398454 * se[0],
        empirical=(data["A"][:, None] > data["B"][None, :]).mean(),
    )
    for name in ["Weibull", "Lognormal"]:
        d1 = distributions["A"][name]
        d2 = distributions["B"][name]
        outcome["stress"][name] = integrate.quad(
            lambda u: d2.cdf(d1.ppf(u)), 0, 1, epsabs=2e-10
        )[0]
    v, _ = interval(groups[0][None, :], groups[1][None, :], len(data["A"]), len(data["B"]))
    outcome["stress"]["grouped_R"] = v[0]
    write_table("criteria.csv", crit)
    (RESULTS / "application.json").write_text(json.dumps(outcome, indent=2), encoding="utf8")
    print(json.dumps(outcome, indent=2))


if __name__ == "__main__":
    run()
