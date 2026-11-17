"""Set up an analysis from a request ("compare Result between labs", "EC50 of Immobile vs Concentration").

JILFEMA AI (if set up) or the offline rules turn the request into a proposal: one analysis from a fixed list,
with its columns and choices. JILFEMA checks every value (the column exists and has the right type, the choice
is allowed) and fills in the page only when you press Apply. Nothing is calculated or changed before that."""

import json
import re

import pandas as pd

ECO = "🐟 Ecotoxicology"
SEQ = "🌳 Sequences & phylogeny"
MM = "🧮 Mixed models & GLMs"

# slot types: num (numeric column), group (text column / few levels), any (any column), nums (list of numeric),
# cols (list of any columns), choice:<list>
ACTIONS = {
    "compare_groups": {"label": "Compare a measurement between groups (t-test, ANOVA or non-parametric)",
                       "page": "🧪 Hypothesis tests", "fixed": {},
                       "slots": {"value": ("ht_y", "num"), "group": ("ht_by", "group")},
                       "words": r"compar|differ|between|versus|vs\b|anova|t-?test|groups?\b|labs?\b|treatments?\b"},
    "outliers": {"label": "Check a measurement for outliers (Grubbs, Dixon)", "page": "🧪 Hypothesis tests",
                 "fixed": {"ht_test": "Outlier tests (Grubbs, Dixon Q)"}, "slots": {"value": ("ht_y", "num")},
                 "words": r"outlier|grubbs|dixon"},
    "normality": {"label": "Check normality and equal variances", "page": "🧪 Hypothesis tests",
                  "fixed": {"ht_test": "Normality & equal-variance checks"}, "slots": {},
                  "words": r"normal(ity)?\b|shapiro|equal variance|levene"},
    "dose_response": {"label": "Dose-response: EC10/EC50 from concentration and response", "page": ECO,
                      "fixed": {"et_function": "📉 Dose-response (EC10, EC50)"},
                      "slots": {"concentration": ("dr_x", "num"), "response": ("dr_y", "num"),
                                "affected": ("dr_r", "num"), "total": ("dr_n", "num"),
                                "curves_by": ("dr_group", "group")},
                      "words": r"ec\s?\d+|lc\s?\d+|dose|concentration.?response|toxicity|inhibition|immobil"},
    "noec": {"label": "NOEC / LOEC against the control", "page": ECO,
             "fixed": {"et_function": "🧪 NOEC / LOEC"},
             "slots": {"concentration": ("nc_x", "num"), "response": ("nc_y", "num"),
                       "affected": ("nc_r", "num"), "total": ("nc_n", "num")},
             "words": r"noec|loec|dunnett|williams|no.observed"},
    "regression": {"label": "Regression of Y on X (with fit statistics)", "page": "📈 Correlation & regression",
                   "fixed": {}, "slots": {"x": ("reg_x", "num"), "y": ("reg_y", "num")},
                   "words": r"regress|relationship|predict|depend|against|slope|linear"},
    "correlation": {"label": "Correlation matrix of several variables", "page": "📈 Correlation & regression",
                    "fixed": {}, "slots": {"variables": ("corr_cols", "nums")},
                    "words": r"correlat"},
    "mixed_model": {"label": "Mixed model for repeated measures or grouped samples", "page": MM,
                    "fixed": {"mm_kind": "Mixed model (repeated measures, random groups)"},
                    "slots": {"response": ("mm_y", "num"), "random_group": ("mm_group", "any"),
                              "fixed_effects": ("mm_fixed", "cols")},
                    "words": r"mixed|repeated|random effect|same (flask|animal|plate)|over time per"},
    "glm": {"label": "GLM for counts, proportions or skewed data", "page": MM,
            "fixed": {"mm_kind": "GLM (counts, proportions, skewed data)"},
            "slots": {"response": ("glm_y", "num"), "fixed_effects": ("glm_fixed", "cols"),
                      "family": ("glm_family", "choice:family")},
            "words": r"\bglm\b|poisson|binomial|negative binomial|counts?\b|proportion"},
    "diversity": {"label": "Community diversity: alpha, PCoA, PERMANOVA", "page": SEQ,
                  "fixed": {"seq_function": "🧮 Diversity (alpha & beta, PCoA, PERMANOVA)"},
                  "slots": {"sample_names": ("div_label", "any"), "groups": ("div_group", "group")},
                  "words": r"divers|shannon|simpson|permanova|pcoa|richness|community|microbiome"},
    "heatmap": {"label": "Clustered heat map of a table", "page": SEQ,
                "fixed": {"seq_function": "🗺️ Heat map of a data table"},
                "slots": {"sample_names": ("thm_label", "any")},
                "words": r"heat ?map|cluster"},
    "power": {"label": "Plan the sample size (power analysis)", "page": "📐 Power & sample size", "fixed": {},
              "slots": {"task": ("pw_task", "choice:power")},
              "words": r"power|sample size|how many (replicates|samples)|replicates"},
    "chart": {"label": "Make a chart", "page": "🎨 Chart builder", "fixed": {},
              "slots": {"chart": ("ch_kind", "choice:chart")},
              "words": r"chart|plot|graph|visuali"},
}

CHOICES = {
    "family": ["Poisson (counts)", "Negative binomial (over-dispersed counts)", "Binomial (proportions, yes/no)",
               "Gamma (positive, skewed: concentrations, times)", "Gaussian (normal; same as regression)"],
    "power": ["Compare two groups (t-test)", "Compare several groups (ANOVA)", "Compare two proportions (e.g. mortality)",
              "Detect a correlation", "NOEC test: minimum detectable difference (Dunnett)",
              "EC50 precision of a planned design (simulation)"],
    "chart": ["Scatter", "Line", "Bar (mean ± error)", "Box plot", "Violin plot", "Histogram",
              "Scatter + fit statistics (cross plot, log-log)", "Scatter matrix", "Dose-response / titration curve"],
}
CHEMISTRY_CHARTS = {"Dose-response / titration curve"}


# ------------------------------------------------------------------------------------------------ columns
def _numeric(df):
    return [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]


def _groups(df):
    return [c for c in df.columns if (not pd.api.types.is_numeric_dtype(df[c]) or df[c].nunique() <= 8)
            and 2 <= df[c].nunique() <= max(2, min(30, len(df) - 1))]


def _norm(s):
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())


def mentioned(text, cols):
    """Columns named in the request (ignoring case, spaces, underscores, units), in the order they appear."""
    t = _norm(text)
    hits = []
    for c in cols:
        base = _norm(re.sub(r"\(.*?\)|\[.*?\]", "", str(c)))
        for name in {_norm(c), base}:
            if len(name) >= 2 and name in t:
                hits.append((t.index(name), c))
                break
    return [c for _, c in sorted(hits)]


def _like(cols, pattern):
    return [c for c in cols if re.search(pattern, str(c), re.I)]


# ------------------------------------------------------------------------------------------------ proposals
def _rules_action(text):
    if re.search(r"how many|sample size|\bpower\b|\bplan\b|detectable difference", text, re.I):
        return "power"
    scores = {k: len(re.findall(a["words"], text, re.I)) for k, a in ACTIONS.items()}
    order = ["noec", "dose_response", "outliers", "normality", "diversity", "heatmap", "mixed_model", "glm",
             "power", "correlation", "regression", "chart", "compare_groups"]  # specific before generic
    for k in order:
        if scores[k]:
            return k
    return None


def _fill(action, text, df, params):
    """Complete the proposal from the request and the data (columns named in the request first)."""
    num, grp = _numeric(df), _groups(df)
    named = mentioned(text, list(df.columns))
    named_num = [c for c in named if c in num]
    named_grp = [c for c in named if c in grp or c not in num]
    p = dict(params)
    if action == "compare_groups":
        p.setdefault("group", (named_grp or [c for c in grp if not pd.api.types.is_numeric_dtype(df[c])] or grp or
                               [None])[0])
        p.setdefault("value", (named_num or [c for c in num if c != p["group"]] or [None])[0])
    elif action == "outliers":
        p.setdefault("value", (named_num or num or [None])[0])
    elif action in ("dose_response", "noec"):
        conc_pat = r"conc|dose|mg|µg|ug|ppm|ng_|_l\b"
        conc = _like(named_num, conc_pat) or _like(num, conc_pat) or named_num[:1] or num[:1]
        p.setdefault("concentration", conc[0] if conc else None)
        rest = [c for c in num if c != p["concentration"]]
        aff = _like(rest, r"immob|dead|affect|mort")
        tot = _like(rest, r"expos|total|^n$|number")
        if aff and tot and "response" not in p:
            p.setdefault("affected", aff[0])
            p.setdefault("total", next((c for c in tot if c != aff[0]), None))
        else:
            resp = [c for c in named_num if c != p["concentration"]] or \
                _like(rest, r"inhib|growth|rate|yield|repro|response|effect|length|weight") or rest
            p.setdefault("response", resp[0] if resp else None)
        if action == "dose_response":
            subst = [c for c in named_grp if c in grp] or _like(grp, r"compound|substance|species|chemical|test")
            if subst:
                p.setdefault("curves_by", subst[0])
    elif action == "regression":
        nn = named_num or num
        p.setdefault("x", nn[0] if nn else None)
        p.setdefault("y", next((c for c in (named_num[1:] if len(named_num) > 1 else num) if c != p["x"]), None))
        if len(named_num) >= 2 and re.search(r"\b(of|for)\b.*\b(on|against|vs|versus)\b", text, re.I):
            p["y"], p["x"] = named_num[0], named_num[1]  # "regression of Y on X"
    elif action == "correlation":
        p.setdefault("variables", named_num if len(named_num) >= 2 else num[:8])
    elif action == "mixed_model":
        rg = _like(df.columns, r"flask|plate|subject|animal|site|batch|tank|pot|individual|block|\bid\b")
        p.setdefault("random_group", (rg or [c for c in grp if df[c].nunique() > 5] or [None])[0])
        timeish = r"day|time|hour|week|conc|dose"
        p.setdefault("response", ([c for c in named_num if not re.search(timeish, str(c), re.I)] or
                                  [c for c in num if not re.search(timeish, str(c), re.I)] or [None])[0])
        p.setdefault("fixed_effects", [c for c in named if c not in (p["response"], p["random_group"])] or
                     [c for c in df.columns if c not in (p["response"], p["random_group"]) and
                      (c in grp or re.search(r"day|time|week|treat|conc|dose", str(c), re.I))][:2])
    elif action == "glm":
        fam = ("Binomial (proportions, yes/no)" if re.search(r"proportion|binomial|dead|alive|mortal", text, re.I)
               else "Negative binomial (over-dispersed counts)" if re.search(r"negative|over.?dispers", text, re.I)
               else "Gamma (positive, skewed: concentrations, times)" if re.search(r"gamma|skew", text, re.I)
               else "Poisson (counts)")
        p.setdefault("family", fam)
        p.setdefault("response", (named_num or _like(num, r"count|number|n_|dead") or num or [None])[0])
        p.setdefault("fixed_effects", [c for c in named if c != p["response"]] or
                     [c for c in grp if c != p["response"]][:2])
    elif action == "diversity":
        txt = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])]
        p.setdefault("sample_names", (_like(txt, r"sample|name|id") or txt or ["(row number)"])[0])
        g = [c for c in named_grp if c != p["sample_names"]] or [c for c in grp if c != p["sample_names"] and
                                                                  not pd.api.types.is_numeric_dtype(df[c])]
        p.setdefault("groups", g[0] if g else "(none)")
    elif action == "heatmap":
        txt = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])]
        p.setdefault("sample_names", (_like(txt, r"sample|name|id") or txt or ["(row number)"])[0])
    elif action == "power":
        task = ("Compare two proportions (e.g. mortality)" if re.search(r"proportion|mortal|percent", text, re.I)
                else "NOEC test: minimum detectable difference (Dunnett)" if re.search(r"noec|mdd|detectable", text,
                                                                                        re.I)
                else "EC50 precision of a planned design (simulation)" if re.search(r"ec50|ec\s?\d", text, re.I)
                else "Detect a correlation" if re.search(r"correlat", text, re.I)
                else "Compare several groups (ANOVA)" if re.search(r"several|three|anova|groups", text, re.I)
                else "Compare two groups (t-test)")
        p.setdefault("task", task)
    elif action == "chart":
        from jilfema.assistant import CHART_RULES
        kind = next((k for pat, k, _ in CHART_RULES if re.search(pat, text.lower())), None)
        p.setdefault("chart", kind if kind in CHOICES["chart"] else "Box plot" if grp else "Scatter")
    return p


def validate(proposal, df):
    """Check a proposal against the data and the allowed choices. Returns (clean proposal, problems)."""
    action = proposal.get("action")
    if action not in ACTIONS:
        return None, [f"unknown analysis '{action}'"]
    spec = ACTIONS[action]
    cols, num = list(df.columns) if df is not None else [], _numeric(df) if df is not None else []
    clean, problems = {}, []
    for slot, value in (proposal.get("params") or {}).items():
        if slot not in spec["slots"] or value in (None, "", []):
            continue
        typ = spec["slots"][slot][1]
        if typ.startswith("choice:"):
            if value in CHOICES[typ.split(":")[1]]:
                clean[slot] = value
            else:
                problems.append(f"{slot}: '{value}' is not an option")
        elif typ in ("nums", "cols"):
            vals = [v for v in (value if isinstance(value, list) else [value]) if v in cols]
            if typ == "nums":
                vals = [v for v in vals if v in num]
            if vals:
                clean[slot] = vals
            else:
                problems.append(f"{slot}: no matching columns")
        elif value in ("(none)", "(row number)"):
            clean[slot] = value
        elif value not in cols:
            problems.append(f"{slot}: there is no column '{value}'")
        elif typ == "num" and value not in num:
            problems.append(f"{slot}: '{value}' is not numeric")
        else:
            clean[slot] = value
    if action == "compare_groups" and {"value", "group"} <= set(clean) and clean["value"] == clean["group"]:
        problems.append("the value and the group are the same column")
        clean.pop("group")
    return {"action": action, "params": clean}, problems


def _choose_test(df, value, group):
    """Hypothesis test for comparing `value` between the groups of `group` (as the chat's test chooser)."""
    from scipy import stats
    parts = [g[value].dropna().to_numpy(float) for _, g in df.groupby(group)]
    parts = [p for p in parts if len(p) >= 2]
    k = len(parts)
    normal = all(stats.shapiro(p).pvalue > 0.05 for p in parts if len(p) >= 3)
    if normal:
        return ({"ht_test": "Two-sample t-test (compare two groups)"} if k == 2 else
                {"ht_test": "One-way ANOVA + pairwise comparisons"}), \
            f"{k} groups, normality not rejected → " + ("Welch t-test" if k == 2 else "one-way ANOVA with Tukey")
    np_kind = "Mann-Whitney U (2 groups)" if k == 2 else "Kruskal-Wallis (≥2 groups)"
    return {"ht_test": "Non-parametric: Mann-Whitney / Kruskal-Wallis / Wilcoxon", "ht_np": np_kind}, \
        f"{k} groups, normality rejected → {np_kind.split(' (')[0]}"


def settings(proposal, df):
    """{widget key: value} that Apply will set, and a short list of what it means."""
    spec = ACTIONS[proposal["action"]]
    keys, lines = dict(spec["fixed"]), []
    p = proposal["params"]
    for slot, value in p.items():
        key = spec["slots"][slot][0]
        keys[key] = value
        lines.append(f"{slot.replace('_', ' ')}: **{', '.join(map(str, value)) if isinstance(value, list) else value}**")
    a = proposal["action"]
    if a == "compare_groups" and {"value", "group"} <= set(p):
        extra, why = _choose_test(df, p["value"], p["group"])
        keys.update(extra)
        lines.append(f"test: **{extra['ht_test'].split(' (')[0]}** ({why})")
    if a in ("dose_response", "noec"):
        prefix = "dr" if a == "dose_response" else "nc"
        quantal = "affected" in p and "total" in p
        keys[f"{prefix}_kind"] = ("Quantal (number affected out of number exposed)" if quantal else
                                  "Continuous (growth, reproduction, % effect…)")
        if not quantal:
            keys[f"{prefix}_how"] = "Use a column as is"
            for s in ("affected", "total"):
                keys.pop(f"{prefix}_{s[0] if s == 'affected' else 'n'}", None)
        lines.append(f"data type: **{'quantal' if quantal else 'continuous'}**")
    if a == "chart":
        keys["ch_family"] = "Chemistry" if p.get("chart") in CHEMISTRY_CHARTS else "General"
    return keys, lines


def propose(text, df, llm=None):
    """A checked proposal for the request, or None. With `llm` (JILFEMA AI) the model picks the analysis and the
    columns; JILFEMA completes and checks them. Returns (proposal, settings, explanation lines, problems)."""
    if df is None or getattr(df, "empty", True):
        return None
    raw = None
    if llm is not None:
        try:
            raw = ai_proposal(llm, text, df)
        except Exception:  # noqa: BLE001 - fall back to the rules
            raw = None
    action = (raw or {}).get("action") if raw and raw.get("action") in ACTIONS else _rules_action(text)
    if not action:
        return None
    params = {k: v for k, v in ((raw or {}).get("params") or {}).items()} if raw and raw.get("action") == action else {}
    checked, problems = validate({"action": action, "params": params}, df)
    full = _fill(action, text, df, checked["params"])
    checked, more = validate({"action": action, "params": full}, df)
    keys, lines = settings(checked, df)
    return {"proposal": checked, "settings": keys, "lines": lines, "problems": problems + more,
            "label": ACTIONS[action]["label"], "page": ACTIONS[action]["page"],
            "by_ai": bool(raw) and raw.get("action") == action}


# ------------------------------------------------------------------------------------------------ AI
def ai_prompt(text, df):
    cols = [f"{c} ({'numeric' if pd.api.types.is_numeric_dtype(df[c]) else 'text, ' + str(df[c].nunique()) + ' values'})"
            for c in list(df.columns)[:40]]
    catalog = "\n".join(f"- {k}: {a['label']}; params: {', '.join(a['slots']) or 'none'}" for k, a in ACTIONS.items())
    choices = "\n".join(f"- {k}: {', '.join(v)}" for k, v in CHOICES.items())
    system = ("Choose ONE analysis for the user's request and its parameters. Answer with JSON only, like "
              '{"action": "compare_groups", "params": {"value": "Result", "group": "Lab"}}. '
              "Use only these actions and only the column names listed (exactly as written).\n\nACTIONS:\n" + catalog +
              "\n\nCHOICE VALUES:\n" + choices + "\n\nCOLUMNS:\n" + "\n".join(cols))
    return [{"role": "system", "content": system}, {"role": "user", "content": text}]


def parse_json(text):
    m = re.search(r"\{.*\}", text or "", re.S)
    if not m:
        return None
    try:
        obj = json.loads(m.group(0))
    except ValueError:
        return None
    return obj if isinstance(obj, dict) else None


def ai_proposal(llm, text, df):
    msgs = ai_prompt(text, df)
    kw = dict(messages=msgs, max_tokens=200, temperature=0.0)
    try:
        out = llm.create_chat_completion(response_format={"type": "json_object"}, **kw)
    except TypeError:  # an engine without JSON mode
        out = llm.create_chat_completion(**kw)
    return parse_json(out["choices"][0]["message"]["content"])


def apply(S, plan, page_names=()):
    """Fill the page with the proposal's settings and open it."""
    from jilfema import activity
    store = S["_jilfema_kept_widgets"] if "_jilfema_kept_widgets" in S else {}
    for k, v in plan["settings"].items():
        store[k] = v
        try:
            S[k] = v
        except Exception:  # noqa: BLE001
            pass
    S["_jilfema_kept_widgets"] = store
    full = [p for p in page_names if p == plan["page"]]
    S["nav_page"] = full[0] if full else plan["page"]
    activity.log("Analysis set up from a request", f"{plan['label']}: " +
                 "; ".join(f"{k}={v}" for k, v in plan["settings"].items()))


def is_request(text):
    """Does the message ask to do something (rather than how something works)?"""
    return bool(re.match(r"\s*(please\s+)?(compare|fit|calculate|compute|make|plot|draw|run|analy[sz]e|test|find|"
                         r"check|get|estimate|do|show|model|plan|set up|give me|i want|i need|can you|could you)\b",
                         text, re.I)) and not re.match(r"\s*(how|what|why|where|which)\b", text, re.I)
