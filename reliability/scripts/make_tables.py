"""Generate the eight LaTeX tables from the numerical results."""

import csv
import json
from fitted import METHODS
from simulation import PARAM, SIZES, RESULTS

OUT = RESULTS / "tables"
OUT.mkdir(exist_ok=True)


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def fmt(value, places):
    value = float(value)
    if abs(value) < 0.5 * 10 ** (-places):
        value = 0.0
    return f"{value:.{places}f}"


def row(cells):
    return " & ".join(map(str, cells)) + r" \\"


def table(filename, caption, label, columns, lines, size="small"):
    header = [
        r"\begin{table}[!htbp]",
        r"\centering",
        r"\caption{" + caption + "}",
        r"\label{" + label + "}",
        "\\" + size,
        r"\setlength{\tabcolsep}{3pt}",
    ]
    if filename.startswith("parameters_"):
        header.append(r"\renewcommand{\arraystretch}{0.98}")
    header.extend([r"\begin{tabular}{" + columns + "}", r"\toprule"])
    footer = [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    (OUT / filename).write_text("\n".join(header + lines + footer) + "\n", encoding="utf-8")


parameters = records(RESULTS / "parameters.csv")
for scenario, (beta, theta) in enumerate(PARAM, 1):
    data = {
        (r["method"], int(r["n"])): r
        for r in parameters
        if float(r["beta"]) == beta and float(r["theta"]) == theta
    }
    lines = [row(["Method", *SIZES]), r"\midrule"]
    panels = [
        (r"$\alpha=\log\theta$: signed bias" + " / MSE", "bias_alpha", "mse_alpha"),
        (r"$\beta$: mean relative estimate / MSE", "mre_beta", "mse_beta"),
    ]
    for title, first, second in panels:
        lines.append(r"\multicolumn{7}{c}{" + title + r"} \\")
        for method in METHODS:
            cells = [method]
            for n in SIZES:
                current = data[method, n]
                numbers = []
                for metric in (first, second):
                    value = fmt(current[metric], 3)
                    numbers.append(value)
                cells.append(" / ".join(numbers))
            lines.append(row(cells))
        lines.append(r"\midrule")
    setting = rf"$\beta={beta:g}$ and $\theta={theta:g}$"
    caption = "Monte Carlo summaries for " + setting + r" across $n\in\{20,40,60,80,100,120\}$."
    table(
        f"parameters_{scenario}.tex",
        caption,
        f"tab:parameter-{scenario}",
        "lrrrrrr",
        lines[:-1],
        size="footnotesize",
    )

stress = {
    (r["scenario"], int(r["n"]), r["method"]): r
    for r in records(RESULTS / "stress_strength.csv")
}
lines = [
    row(["", "", *[r"\multicolumn{3}{c}{Scenario " + s + "}" for s in "ABC"]]),
    row(["$n$", "Method", *(["Bias", "MSE", "CP"] * 3)]),
    r"\midrule",
]
for n in SIZES:
    for method in ("MLE", "CS"):
        cells = [n if method == "MLE" else "", method]
        for scenario in "ABC":
            entry = stress[scenario, n, method]
            cells.extend(
                fmt(entry[k], d) for k, d in (("bias", 5), ("mse", 5), ("coverage", 4))
            )
        lines.append(row(cells))
table(
    "stress_likelihood.tex",
    r"Monte Carlo performance for the stress--strength reliability $\mathcal R_{SS}$ using "
    + "the MLE and CS"
    + r". CP gives empirical coverage of nominal 95\% Wald intervals.",
    "tab:rss-mc",
    "rlrrrrrrrrr",
    lines,
    size="scriptsize",
)

lines = [
    row(["", *[r"\multicolumn{2}{c}{Scenario " + s + "}" for s in "ABC"]]),
    row(["Method", *(["$n=20$", "$n=120$"] * 3)]),
    r"\midrule",
]
for method in METHODS:
    lines.append(
        row([method, *[fmt(stress[s, n, method]["mse"], 6) for s in "ABC" for n in (20, 120)]])
    )
table(
    "stress_methods.tex",
    r"Mean squared error of "
    + "the nine plug-in estimators"
    + r" of $\mathcal R_{SS}$ at the smallest and largest sample sizes.",
    "tab:stress-methods",
    "lrrrrrr",
    lines,
)

app = json.loads((RESULTS / "application.json").read_text(encoding="utf-8"))
lines = [row(["Quantity", "Machine A", "Machine B"]), r"\midrule"]
quantities = [
    ("Complete intervals", "n", 0),
    ("Minimum (days)", "minimum", 3),
    ("Observed median (days)", "median", 3),
    ("Maximum (days)", "maximum", 3),
    (r"$\widetilde\beta$", "cs_beta", 4),
    (r"$\widetilde\alpha$", "cs_alpha", 4),
    (r"$\exp(\widetilde\alpha)$", "cs_theta", 4),
    ("Fitted median (days)", "fitted_median", 3),
    ("KS statistic", "D", 4),
    ("Reference $p$ (fixed CDF)", "uncalibrated_p", 4),
    ("Refitted bootstrap $p$", "p", 4),
    ("Monte Carlo SE of bootstrap $p$", "mcse", 4),
]
for name, key, digits in quantities:
    lines.append(row([name, *[fmt(app[m][key], digits) for m in "AB"]]))
table(
    "engine_fit.tex",
    "Recorded intervals and two-sided KS diagnostics"
    + " for the diesel engines. Estimates use "
    + "the Cox--Snell correction in shape and log-parameter"
    + ".",
    "tab:engines",
    "lrr",
    lines,
)

criteria = {(r["machine"], r["model"]): r for r in records(RESULTS / "criteria.csv")}
lines = [
    row(["", r"\multicolumn{3}{c}{Machine A}", r"\multicolumn{3}{c}{Machine B}"]),
    row(["Model", *(["AIC", "AICc", "BIC"] * 2)]),
    r"\midrule",
]
for model in ("Dhillon", "Weibull", "Lognormal", "Gamma", "GE", "WL", "Exponential (EP limit)"):
    name = model
    cells = [fmt(criteria[m, model][k], 2) for m in "AB" for k in ("AIC", "AICc", "BIC")]
    lines.append(row([name, *cells]))
table(
    "criteria.tex",
    "Model comparison for the diesel engines (common set across machines). Lower is better.",
    "tab:criteria",
    "lrrrrrr",
    lines,
)
