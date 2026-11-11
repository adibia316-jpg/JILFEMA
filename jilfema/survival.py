"""Survival and time-to-effect in ecotoxicity tests (fish, Daphnia, any test with survivors counted over time).

- Kaplan-Meier survival curves per group with the log-rank test (as scipy.stats.ecdf / logrank);
- LT50 (median time to death) per concentration;
- LCx at each observation time (quantal dose-response at every time point → LC50(t));
- GUTS-RED models (General Unified Threshold model of Survival, reduced: Jager et al. 2011; EFSA 2018) with
  stochastic death (SD) or individual tolerance (IT), fitted by maximum likelihood to the numbers surviving over
  time at constant exposure, with LC50 predictions for any exposure duration.
"""

import numpy as np
import pandas as pd
from scipy import optimize, stats


# ------------------------------------------------------------------------------------------------ data
def counts_to_events(df, time, alive, group, initial=None):
    """Numbers alive per time and group (one row per observation) → time-to-event data: deaths between
    consecutive observations (event at the observation time, interval-censored in reality) and survivors censored
    at the last observation. Returns a DataFrame with Time, Event (1 death, 0 censored), Group."""
    rows = []
    for g, d in df.groupby(group):
        d = d.groupby(time)[alive].sum().sort_index()
        n0 = int(initial) if initial is not None else int(d.iloc[0])
        prev = n0
        for t, a in d.items():
            dead = max(int(prev - a), 0)
            rows += [(float(t), 1, g)] * dead
            prev = min(prev, int(a))
        rows += [(float(d.index.max()), 0, g)] * int(prev)
    return pd.DataFrame(rows, columns=["Time", "Event", "Group"])


# ------------------------------------------------------------------------------------------------ Kaplan-Meier
def kaplan_meier(times, events):
    """Kaplan-Meier survival function: DataFrame Time, At risk, Deaths, Survival, Lower, Upper (Greenwood 95 %,
    log-log transformed)."""
    t = np.asarray(times, float)
    e = np.asarray(events, int)
    ut = np.unique(t[e == 1])
    s, var = 1.0, 0.0
    rows = [(0.0, len(t), 0, 1.0, 1.0, 1.0)]
    for u in ut:
        n = int((t >= u).sum())
        d = int(((t == u) & (e == 1)).sum())
        s *= 1 - d / n
        var += d / (n * (n - d)) if n > d else np.inf
        if s > 0 and np.isfinite(var) and var > 0:
            se = np.sqrt(var) / abs(np.log(s))
            lo, hi = s ** np.exp(1.96 * se), s ** np.exp(-1.96 * se)
        else:
            lo = hi = s
        rows.append((u, n, d, s, lo, hi))
    return pd.DataFrame(rows, columns=["Time", "At risk", "Deaths", "Survival", "Lower", "Upper"])


def median_time(km):
    """LT50: the first time the Kaplan-Meier survival is at or below 0.5 (NaN if never)."""
    below = km[km["Survival"] <= 0.5]
    return float(below["Time"].iloc[0]) if len(below) else np.nan


def logrank(ev):
    """Log-rank test across all groups of an events table (Time, Event, Group): chi², df, p."""
    groups = list(ev["Group"].unique())
    times = np.unique(ev.loc[ev["Event"] == 1, "Time"])
    O = np.zeros(len(groups))
    E = np.zeros(len(groups))
    V = np.zeros((len(groups), len(groups)))
    for u in times:
        at = np.array([((ev["Group"] == g) & (ev["Time"] >= u)).sum() for g in groups], float)
        d = np.array([((ev["Group"] == g) & (ev["Time"] == u) & (ev["Event"] == 1)).sum() for g in groups], float)
        n, dt = at.sum(), d.sum()
        if n <= 1:
            continue
        O += d
        E += dt * at / n
        f = dt * (n - dt) / (n * n * (n - 1))
        V += f * (np.diag(at * n) - np.outer(at, at))
    k = len(groups) - 1
    diff = (O - E)[:k]
    chi2 = float(diff @ np.linalg.pinv(V[:k, :k]) @ diff)
    return {"chi²": chi2, "df": k, "p-value": float(stats.chi2.sf(chi2, k))}


# ------------------------------------------------------------------------------------------------ LCx over time
def lc_over_time(df, time, conc, alive, initial, model="Log-logistic", x=50):
    """LCx (with 95 % CI) at every observation time from the numbers surviving per concentration."""
    from jilfema import ecotox as E
    rows = []
    for t, d in df.groupby(time):
        d = d.groupby(conc)[alive].sum().reset_index()
        n = initial * df[df[time] == t].groupby(conc).size().reindex(d[conc]).to_numpy()
        dead = n - d[alive].to_numpy()
        if dead.sum() == 0:
            rows.append({"Time": t, f"LC{x}": np.nan, "low": np.nan, "high": np.nan, "Note": "no mortality"})
            continue
        try:
            f = E.fit_quantal(d[conc], dead, n, model)
            est, lo, hi, _ = f.ecx(x)
            note = "beyond the tested range" if est > d[conc].max() else ""
            rows.append({"Time": t, f"LC{x}": est, "low": lo, "high": hi, "Note": note})
        except (ValueError, np.linalg.LinAlgError):
            rows.append({"Time": t, f"LC{x}": np.nan, "low": np.nan, "high": np.nan, "Note": "not fitted"})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ GUTS-RED
def _damage(t, c, kd):
    """Scaled damage at constant exposure c: D(t) = c (1 − e^(−kd t))."""
    return c * (1 - np.exp(-kd * t))


def survival_sd(t, c, kd, b, z, hb):
    """GUTS-RED-SD survival at constant concentration c (fine numerical integration of the hazard)."""
    t = np.atleast_1d(np.asarray(t, float))
    grid = np.linspace(0, t.max(), 2001) if t.max() > 0 else np.array([0.0])
    D = _damage(grid, c, kd)
    h = b * np.maximum(D - z, 0) + hb
    H = np.concatenate([[0.0], np.cumsum((h[1:] + h[:-1]) / 2 * np.diff(grid))])
    return np.exp(-np.interp(t, grid, H))


def survival_it(t, c, kd, mw, beta, hb):
    """GUTS-RED-IT survival: log-logistic threshold distribution on the maximum damage so far."""
    t = np.atleast_1d(np.asarray(t, float))
    Dmax = _damage(t, c, kd)  # monotone at constant exposure
    with np.errstate(divide="ignore"):
        F = np.where(Dmax > 0, 1 / (1 + (Dmax / mw) ** (-beta)), 0.0)
    return (1 - F) * np.exp(-hb * t)


def _loglik(survs, data):
    """Multinomial likelihood of deaths per interval and survivors at the end, summed over concentrations."""
    ll = 0.0
    for (times, alive), S in zip(data, survs):
        S = np.clip(S, 1e-12, 1.0)
        p = np.r_[S[:-1] - S[1:], S[-1]]  # die in interval i, or survive to the end
        dead = np.r_[alive[:-1] - alive[1:], alive[-1]]
        p = np.clip(p / S[0], 1e-12, 1.0)
        ll += float(np.sum(dead * np.log(p)))
    return ll


def _data(df, time, conc, alive):
    out = []
    for c, d in df.groupby(conc):
        d = d.groupby(time)[alive].sum().sort_index()
        out.append((float(c), d.index.to_numpy(float), d.to_numpy(float)))
    return out


def fit_guts(df, time, conc, alive, model="SD", hb_fixed=None):
    """Fit GUTS-RED-SD or -IT by maximum likelihood. Returns dict with parameters, SE (from the Hessian, on the
    log scale), log-likelihood, AIC and a predict function S(t, c)."""
    data = _data(df, time, conc, alive)
    obs = [(np.r_[0.0, t] if t[0] > 0 else t, np.r_[a[0], a] if t[0] > 0 else a) for _, t, a in data]
    concs = [c for c, _, _ in data]
    cmax = max(concs) or 1.0
    tmax = max(t.max() for _, t, _ in data)

    def unpack(p):
        q = np.exp(p)
        hb = hb_fixed if hb_fixed is not None else q[3]
        return q[0], q[1], q[2], hb

    def surv(params, t, c):
        kd, a, b, hb = params
        return survival_sd(t, c, kd, a, b, hb) if model == "SD" else survival_it(t, c, kd, a, b, hb)

    def nll(p):
        params = unpack(p)
        return -_loglik([surv(params, t, c) for (t, _), c in zip(obs, concs)], obs)

    # starts: SD (kd, b, z, hb); IT (kd, mw, beta, hb)
    starts = []
    for kd in (0.05, 0.3, 2.0):
        if model == "SD":
            for z in (0.05 * cmax, 0.3 * cmax):
                starts.append([kd, 1.0 / (cmax * tmax), z, 0.005])
        else:
            for mw in (0.2 * cmax, 0.6 * cmax):
                starts.append([kd, mw, 3.0, 0.005])
    best = None
    for s in starts:
        p0 = np.log(s if hb_fixed is None else s[:3] + [1.0])
        r = optimize.minimize(nll, p0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-6,
                                                                      "fatol": 1e-8})
        if best is None or r.fun < best.fun:
            best = r
    p = best.x
    free = 3 if hb_fixed is not None else 4
    H = _hessian(nll, p)[:free, :free]
    se = np.sqrt(np.clip(np.diag(np.linalg.pinv(H)), 0, None))
    params = unpack(p)
    names = ["kd", "b", "z", "hb"] if model == "SD" else ["kd", "mw", "beta", "hb"]
    tab = pd.DataFrame({"Parameter": names, "Estimate": params,
                        "95 % low": [np.exp(p[i] - 1.96 * se[i]) if i < free else np.nan for i in range(4)],
                        "95 % high": [np.exp(p[i] + 1.96 * se[i]) if i < free else np.nan for i in range(4)]})
    if hb_fixed is not None:
        tab.loc[3, "Estimate"] = hb_fixed
    k = free
    return {"model": model, "params": dict(zip(names, params)), "table": tab, "loglik": -best.fun,
            "AIC": 2 * k + 2 * best.fun, "predict": lambda t, c: surv(params, t, c), "converged": bool(best.success)}


def _hessian(f, p, h=1e-4):
    n = len(p)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            ei, ej = np.eye(n)[i] * h, np.eye(n)[j] * h
            H[i, j] = H[j, i] = (f(p + ei + ej) - f(p + ei - ej) - f(p - ei + ej) + f(p - ei - ej)) / (4 * h * h)
    return H


def lc_x_time(fit, times, x=50, cmax=1e6):
    """LCx for each exposure duration from a fitted GUTS model (control mortality factored out)."""
    out = []
    hb = fit["params"]["hb"]
    for t in times:
        target = (1 - x / 100) * np.exp(-hb * t)

        def g(logc):
            return float(fit["predict"]([t], np.exp(logc))[0]) - target
        lo, hi = np.log(1e-9), np.log(cmax)
        out.append(np.exp(optimize.brentq(g, lo, hi)) if g(lo) > 0 > g(hi) else np.nan)
    return np.array(out)


def example(seed=2, model="SD"):
    """Simulated fish test (OECD 203 style): 5 concentrations + control, 10 fish per tank, 2 tanks, survivors
    counted daily for 4 days, generated from a GUTS-RED model with known parameters."""
    rng = np.random.default_rng(seed)
    truth = {"SD": dict(kd=0.6, b=0.08, z=4.0, hb=0.01), "IT": dict(kd=0.6, mw=8.0, beta=4.0, hb=0.01)}[model]
    rows = []
    for c in [0, 2.5, 5, 10, 20, 40]:
        S = survival_sd(np.arange(5.0), c, **truth) if model == "SD" else survival_it(np.arange(5.0), c, **truth)
        for tank in (1, 2):
            alive = 10
            for t in range(5):
                if t > 0:
                    p_die = 1 - S[t] / S[t - 1]
                    alive -= rng.binomial(alive, min(max(p_die, 0), 1))
                rows.append({"Concentration_mg_L": c, "Tank": tank, "Day": t, "Alive": alive})
    return pd.DataFrame(rows), truth
