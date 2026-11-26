"""Measurement uncertainty (ISO/IEC 17025 §7.6):

- top-down, Nordtest TR 537 (4th ed., 2017): u_c = √(u(Rw)² + u(bias)²), with u(Rw) from QC / control-sample
  results and u(bias) = √(RMS_bias² + u(Cref)²) from certified reference materials, spikes or proficiency tests;
- bottom-up, GUM (JCGM 100:2008) / Eurachem-CITAC CG4: a measurement model y = f(x₁…xₙ) with the standard
  uncertainty of each input, sensitivity coefficients (numerical), contributions, Welch-Satterthwaite degrees of
  freedom and the coverage factor; and a Monte Carlo check (JCGM 101:2008).

Formulas are evaluated with a small safe evaluator (numbers, input names, + − × ÷ ^ and maths functions only)."""

import ast
import math

import numpy as np
import pandas as pd
from scipy import stats

# ------------------------------------------------------------------------------------------------ formulas
_FUNCS = {"sqrt": np.sqrt, "log": np.log, "ln": np.log, "log10": np.log10, "exp": np.exp, "abs": np.abs,
          "sin": np.sin, "cos": np.cos, "tan": np.tan, "pi": math.pi}
_OPS = {ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply, ast.Div: np.divide, ast.Pow: np.power}


def compile_model(text):
    """Parse a formula such as 'm * P / V * 1000' into a safe expression tree; returns (tree, input names)."""
    tree = ast.parse(text.replace("^", "**"), mode="eval")
    names = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            if node.id not in _FUNCS and node.id not in names:
                names.append(node.id)
        elif isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in _FUNCS or node.keywords:
                raise ValueError("Only these functions are allowed: " + ", ".join(k for k in _FUNCS if k != "pi"))
        elif not isinstance(node, (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Constant, ast.Load, ast.USub,
                                   ast.UAdd, *_OPS)):
            raise ValueError(f"Not allowed in a formula: {type(node).__name__}")
        if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float)):
            raise ValueError("Only numbers are allowed as constants.")
    first = {}
    for node in ast.walk(tree):  # input names in the order they are written
        if isinstance(node, ast.Name) and node.id in names:
            first[node.id] = min(first.get(node.id, 10 ** 9), node.col_offset)
    return tree, sorted(names, key=lambda n: first[n])


def evaluate(tree, values):
    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant):
            return n.value
        if isinstance(n, ast.Name):
            return _FUNCS[n.id] if n.id == "pi" else values[n.id]
        if isinstance(n, ast.UnaryOp):
            v = ev(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.BinOp):
            return _OPS[type(n.op)](ev(n.left), ev(n.right))
        if isinstance(n, ast.Call):
            return _FUNCS[n.func.id](*[ev(a) for a in n.args])
        raise ValueError("Invalid formula.")
    return ev(tree)


# ------------------------------------------------------------------------------------------------ inputs
DISTRIBUTIONS = {
    "Standard uncertainty u": lambda v, k: v,
    "Expanded uncertainty U (give k)": lambda v, k: v / k,
    "Rectangular ± a (e.g. tolerance, certificate without k)": lambda v, k: v / math.sqrt(3),
    "Triangular ± a (e.g. volumetric glassware)": lambda v, k: v / math.sqrt(6),
    "Standard deviation of n repeats (mean of n)": lambda v, k: v / math.sqrt(k),
}


def standard_u(value, kind, k=2.0):
    value = float(value)
    if not np.isfinite(value) or value < 0:
        raise ValueError("Uncertainty must be finite and nonnegative.")
    if kind not in DISTRIBUTIONS:
        raise ValueError("Choose a supported uncertainty distribution.")
    if kind.startswith(("Expanded uncertainty", "Standard deviation")):
        try:
            k = float(k)
        except (TypeError, ValueError) as exc:
            raise ValueError("Enter a positive coverage factor or replicate count.") from exc
        if not np.isfinite(k) or k <= 0:
            raise ValueError("The coverage factor or replicate count must be finite and positive.")
        if kind.startswith("Standard deviation") and (k < 1 or not k.is_integer()):
            raise ValueError("The number of repeats must be a positive integer.")
    else:
        k = 1.0  # not used by this distribution; blank k cells are allowed
    return float(DISTRIBUTIONS[kind](value, k))


# ------------------------------------------------------------------------------------------------ GUM budget
def budget(formula, inputs):
    """inputs: DataFrame with columns Name, Value, Uncertainty, Type, k (or n), DoF (optional, ∞ if empty).
    Returns (result dict, budget table)."""
    tree, names = compile_model(formula)
    if not names:
        y = float(evaluate(tree, {}))
        if not np.isfinite(y):
            raise ValueError("The constant model is undefined.")
        return {"y": y, "u_c": 0., "u_rel %": 0. if y else np.nan, "nu_eff": np.inf,
                "k": 2., "U": 0., "U_rel %": 0. if y else np.nan}, pd.DataFrame(
                    columns=["Input", "Value", "Standard uncertainty", "Relative u (%)", "Sensitivity coefficient",
                             "Contribution u_i(y)", "DoF", "Share of variance (%)"])
    if inputs["Name"].duplicated().any():
        raise ValueError("Each uncertainty input name must be unique.")
    inp = inputs.set_index("Name")
    missing = [n for n in names if n not in inp.index]
    if missing:
        raise ValueError(f"No input given for: {', '.join(missing)}")
    x = {n: float(inp.at[n, "Value"]) for n in names}
    u = {n: standard_u(inp.at[n, "Uncertainty"], inp.at[n, "Type"], inp.at[n, "k"] if "k" in inp else 2.0)
         for n in names}
    if not all(np.isfinite(v) for v in x.values()):
        raise ValueError("Model input values must be finite.")
    y = float(evaluate(tree, x))
    if not np.isfinite(y):
        raise ValueError("The measurement model is undefined at these input values.")
    rows = []
    for n in names:
        h = max(abs(x[n]) * 1e-6, u[n] * 1e-3, 1e-12)
        up, dn = dict(x), dict(x)
        up[n] += h
        dn[n] -= h
        c = (float(evaluate(tree, up)) - float(evaluate(tree, dn))) / (2 * h)
        dof = inp.at[n, "DoF"] if "DoF" in inp and pd.notna(inp.at[n, "DoF"]) and inp.at[n, "DoF"] != "" else np.inf
        if not np.isfinite(c):
            raise ValueError(f"The sensitivity for {n} is undefined at this input value.")
        if np.isnan(float(dof)) or float(dof) <= 0:
            raise ValueError("Degrees of freedom must be positive, or infinity.")
        rows.append({"Input": n, "Value": x[n], "Standard uncertainty": u[n],
                     "Relative u (%)": 100 * u[n] / abs(x[n]) if x[n] else np.nan,
                     "Sensitivity coefficient": c, "Contribution u_i(y)": abs(c) * u[n], "DoF": float(dof)})
    tab = pd.DataFrame(rows)
    uc = float(np.sqrt((tab["Contribution u_i(y)"] ** 2).sum()))
    tab["Share of variance (%)"] = 100 * tab["Contribution u_i(y)"] ** 2 / uc ** 2 if uc > 0 else 0.0
    finite = tab["DoF"].replace(np.inf, np.nan).dropna()
    denominator = float(((tab["Contribution u_i(y)"] ** 4) / tab["DoF"]).sum())
    veff = uc ** 4 / denominator if len(finite) and denominator > 0 else np.inf
    k = float(stats.t.ppf(0.975, veff)) if np.isfinite(veff) else 2.0
    return {"y": y, "u_c": uc, "u_rel %": 100 * uc / abs(y) if y else np.nan, "nu_eff": veff, "k": k,
            "U": k * uc, "U_rel %": 100 * k * uc / abs(y) if y else np.nan}, tab


def monte_carlo(formula, inputs, n=200_000, seed=1):
    """JCGM 101 Monte Carlo: inputs sampled from their distributions (normal, rectangular, triangular, t for
    finite DoF). Returns mean, standard deviation and the 95 % probabilistically symmetric interval."""
    tree, names = compile_model(formula)
    if not names:
        inputs = pd.DataFrame(columns=["Name"])
    if inputs["Name"].duplicated().any():
        raise ValueError("Each uncertainty input name must be unique.")
    inp = inputs.set_index("Name")
    if not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError("Monte Carlo requires at least two draws.")
    missing = [name for name in names if name not in inp.index]
    if missing:
        raise ValueError("No input given for: " + ", ".join(missing))
    rng = np.random.default_rng(seed)
    samples = {}
    for nm in names:
        v, a = float(inp.at[nm, "Value"]), float(inp.at[nm, "Uncertainty"])
        kind = inp.at[nm, "Type"]
        k = inp.at[nm, "k"] if "k" in inp else 2.0
        standard_u(a, kind, k)  # validate all distribution branches consistently
        if not np.isfinite(v):
            raise ValueError("Model input values must be finite.")
        if a == 0:
            samples[nm] = np.full(n, v)
        elif kind.startswith("Rectangular"):
            samples[nm] = rng.uniform(v - a, v + a, n)
        elif kind.startswith("Triangular"):
            samples[nm] = rng.triangular(v - a, v, v + a, n)
        else:
            s = standard_u(a, kind, k)
            dof = inp.at[nm, "DoF"] if "DoF" in inp and pd.notna(inp.at[nm, "DoF"]) and inp.at[nm, "DoF"] != "" \
                else np.inf
            dof = float(dof)
            if np.isnan(dof) or dof <= 2:
                raise ValueError("A finite-variance Student t Monte Carlo input requires more than 2 degrees of freedom.")
            samples[nm] = v + s * (rng.standard_t(dof, n) * np.sqrt((dof - 2) / dof) if np.isfinite(dof) and dof > 2
                                   else rng.standard_normal(n))
    with np.errstate(all="ignore"):
        y = np.asarray(evaluate(tree, samples), float)
    if y.ndim == 0:
        y = np.full(n, float(y))
    if not np.isfinite(y).all():
        raise ValueError("The model produced undefined/nonfinite Monte Carlo results; review its domain and input distributions.")
    lo, hi = np.quantile(y, [0.025, 0.975])
    return {"mean": float(y.mean()), "u": float(y.std(ddof=1)), "low 2.5 %": float(lo), "high 97.5 %": float(hi),
            "draws": n}, y


# ------------------------------------------------------------------------------------------------ Nordtest
def u_rw(values, relative=True):
    """Within-laboratory reproducibility from repeated results of a control sample over time (SD or RSD %)."""
    v = pd.to_numeric(pd.Series(values), errors="coerce").dropna()
    sd = float(v.std(ddof=1))
    return 100 * sd / float(v.mean()) if relative else sd, len(v)


def u_bias(biases_pct, u_cref_pct):
    """Nordtest: u(bias) = √(RMS_bias² + u(Cref)²) from n bias values (%, from CRMs, spikes or PTs) and the mean
    standard uncertainty of the reference values (%)."""
    b = np.asarray(biases_pct, float)
    rms = float(np.sqrt(np.mean(b ** 2)))
    return float(np.sqrt(rms ** 2 + u_cref_pct ** 2)), rms


def u_cref_from_pt(s_r_pct, n_labs):
    """Uncertainty of a PT assigned value from its reproducibility SD and the number of labs: s_R / √n."""
    return float(s_r_pct) / math.sqrt(n_labs)


def nordtest(u_rw_pct, u_bias_pct, k=2.0):
    uc = math.sqrt(u_rw_pct ** 2 + u_bias_pct ** 2)
    return {"u(Rw) %": u_rw_pct, "u(bias) %": u_bias_pct, "u_c %": uc, "k": k, "U %": k * uc}
