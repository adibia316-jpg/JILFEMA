"""Offline chat assistant for the Help page. It answers from JILFEMA's own help, keeps the thread of the conversation
(short follow-ups, next step of a workflow), looks at the loaded data to suggest analyses, charts and statistical
tests, suggests what to try when something does not work, remembers your questions (on this computer only, can be
switched off and cleared), and writes a question you can copy and ask online when it has no answer.
Everything runs on this device; nothing is sent anywhere and no AI service is used."""

import json
import os
import re
import time

import numpy as np
import pandas as pd

from jilfema import help as H

# page, and optionally (function selector key, function name) on that page
_PAGE_FUNCTION_KEYS = {"🐟 Ecotoxicology": "et_function", "💧 Water quality": "wq_function",
                       "🧬 MS identification": "ms_function", "🌳 Sequences & phylogeny": "seq_function"}

GREETING = re.compile(r"^\s*(hi|hello|hey|hallo|good (morning|afternoon|evening))\b", re.I)
THANKS = re.compile(r"\b(thanks|thank you|thx|great|perfect)\b", re.I)
NEXT = re.compile(r"^\s*(next|then|and then|what next|next step|continue|ok next|done)\W*$", re.I)
CAPS = re.compile(r"what can you do|what do you do|what can i ask|how does this chat|^help\W*$", re.I)
SUGGEST = re.compile(r"(suggest|recommend|what (should|can) i do|analy[sz]e my data|my data|which analys|"
                     r"what analys|where (do|should) i start|ideas?)", re.I)
WHICH_TEST = re.compile(r"(which|what) (statistical )?test|compare (groups|two|three|treatments|samples|means)|"
                        r"significant(ly)? different|difference between|is there a difference", re.I)
PRONOUN = re.compile(r"\b(it|this|that|them|these|those|there|here)\b", re.I)
CHART = re.compile(r"(which|what|best|right|good|suitable) (kind of |type of )?(chart|plot|graph|figure)|"
                   r"how (should|can|do) i (plot|show|visuali[sz]e|present|display)|chart for|plot for", re.I)
PROBLEM = re.compile(r"(problem|issue|doesn'?t work|does not work|not working|error|fails?|failed|wrong|strange|"
                     r"can'?t|cannot|stuck|solve|fix|what can i try|too (wide|high|low|large|small|many|slow))", re.I)
RECENT = re.compile(r"(my (recent|previous|last|past) questions|what did i ask|history)", re.I)

STARTERS = ["What can I do with my data?", "Which test should I use to compare groups?",
            "How do I get EC50 for Daphnia?", "How do I make a phylogenetic tree from sequences?",
            "How do I validate an analytical method?", "How do I identify an unknown peak?"]


def _act(label, page, function=None):
    key = _PAGE_FUNCTION_KEYS.get(page) if function else None
    return {"label": label, "page": page, "key": key, "value": function}


def _section_action(section):
    if section in _PAGE_FUNCTION_KEYS or section in H.TOPICS:
        return _act(f"➡️ Go to {section}", section)
    return None


# ------------------------------------------------------------------------------------------------ data suggestions
def _match(cols, pattern):
    return [c for c in cols if re.search(pattern, str(c), re.I)]


def profile(df):
    """Suggestions [(reason, action)] for a loaded table, from its column names and contents."""
    if df is None or getattr(df, "empty", True):
        return []
    num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    txt = [c for c in df.columns if c not in num]
    groups = [c for c in txt if 2 <= df[c].nunique() <= 20 and df[c].nunique() < len(df)]
    out = []
    conc = _match(num, r"conc|dose|mg/?l|µg|ug/?l|ng/?l|ppm|treatment|level")
    resp = _match(num, r"inhib|respon|mortal|immob|effect|surviv|growth|yield|dead|alive|%")
    signal = _match(num, r"area|signal|absorb|\babs\b|intens|height|peak|fluor|\bod\b|\bod\d")
    timec = _match(df.columns, r"date|time|day|hour|\bh\b|min|week|month")
    species = _match(txt, r"species|taxon|organism")
    wq = _match(num, r"\b(cod|bod|toc|tss|nh4|no3|no2|tkn|tn|po4|tp)\b|ammon|nitrat|phosph")
    if conc and resp:
        out.append((f"**{conc[0]}** and **{resp[0]}** look like a concentration-response test → EC10/EC50 with "
                    "model comparison and NOEC/LOEC.", _act("➡️ Dose-response", "🐟 Ecotoxicology",
                                                             "📉 Dose-response (EC10, EC50)")))
    if conc and signal and not wq and conc[0] != signal[0]:
        out.append((f"**{conc[0]}** and **{signal[0]}** look like a calibration → calibration line, LOD/LOQ, "
                    "linearity checks and unknowns.", _act("➡️ Calibration & validation", "📏 Calibration & validation")))
    if species and num:
        out.append((f"**{species[0]}** with toxicity values → species sensitivity distribution (HC5) and PNEC.",
                    _act("➡️ Ecotoxicology", "🐟 Ecotoxicology")))
    if wq:
        out.append((f"Water-quality parameters ({', '.join(map(str, wq[:4]))}) → checks, discharge limits, trends "
                    "and removal.", _act("➡️ Water quality", "💧 Water quality")))
    if timec and num and not wq:
        out.append((f"**{timec[0]}** looks like time → degradation kinetics (DT50) or trends over time.",
                    _act("➡️ Kinetics & degradation", "⏱️ Kinetics & degradation")))
    ints = [c for c in num if df[c].dropna().ge(0).all() and np.allclose(df[c].dropna(), df[c].dropna().round())]
    if len(ints) >= 10 and len(ints) >= 0.7 * len(num):
        out.append((f"{len(ints)} count columns → community diversity (Shannon, PCoA, PERMANOVA) or a clustered "
                    "heat map.", _act("➡️ Diversity", "🌳 Sequences & phylogeny",
                                      "🧮 Diversity (alpha & beta, PCoA, PERMANOVA)")))
    if groups and num:
        out.append((f"**{groups[0]}** splits the samples into {df[groups[0]].nunique()} groups → compare them "
                    "(t-test/ANOVA or non-parametric); ask me *which test should I use?*",
                    _act("➡️ Hypothesis tests", "🧪 Hypothesis tests")))
    if len(num) >= 3:
        out.append((f"{len(num)} numeric columns → overview with PCA and clustering, or a correlation matrix.",
                    _act("➡️ Multivariate", "🔬 Multivariate (PCA, HCA, PLS)")))
    n_gap = int(df.isna().sum().sum())
    below = sum(df[c].astype(str).str.match(r"^\s*(<|n\.?d\.?$)", case=False).sum() for c in txt)
    if n_gap or below:
        out.append((f"The table has {n_gap} empty cell(s)" + (f" and {below} below-limit value(s)" if below else "") +
                    " → see *🏠 Data → 🧩 Missing and below-LOQ values* for how they are handled.",
                    _act("➡️ Data", "🏠 Data")))
    if num:
        out.append(("Always useful first: summary statistics, normality and outliers.",
                    _act("➡️ Descriptive statistics", "📊 Descriptive statistics")))
    return out


# ----------------------------------------------------------------------------------------------- test chooser
def _mentioned(cols, text):
    t = text.lower()
    return [c for c in cols if str(c).lower() in t]


def choose_test(df, message=""):
    """Recommend a test for comparing groups, from the loaded data (normality and equal variances checked)."""
    from scipy import stats
    general = ("**Choosing a test to compare groups**\n"
               "- 2 groups, normal data: **Welch t-test** (paired t-test if the same samples were measured twice).\n"
               "- 2 groups, not normal or small n: **Mann-Whitney** (paired: **Wilcoxon**).\n"
               "- 3 or more groups, normal and similar spread: **one-way ANOVA** + Tukey HSD.\n"
               "- 3 or more groups otherwise: **Kruskal-Wallis** (+ pairwise tests).\n"
               "- Treatments against a control (ecotox): **Dunnett** or **Williams** (NOEC/LOEC).")
    if df is None or getattr(df, "empty", True):
        return general + "\n\nLoad your data and ask again: I will check your groups for you."
    num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    txt = [c for c in df.columns if c not in num and 2 <= df[c].nunique() <= 20]
    if not num or not txt:
        return general + "\n\nI could not find a group column (text with 2–20 different values) in your data."
    g = (_mentioned(txt, message) or txt)[0]
    y = (_mentioned(num, message) or num)[0]
    parts = {k: v[y].dropna().to_numpy(float) for k, v in df.groupby(g)}
    parts = {k: v for k, v in parts.items() if len(v) >= 2}
    if len(parts) < 2:
        return general + f"\n\n**{g}** has fewer than two groups with ≥ 2 values of **{y}**."
    normal = all(stats.shapiro(v).pvalue > 0.05 for v in parts.values() if len(v) >= 3)
    small = min(len(v) for v in parts.values()) < 5
    try:
        equal_var = stats.levene(*parts.values()).pvalue > 0.05
    except ValueError:
        equal_var = True
    k = len(parts)
    if k == 2:
        rec = "**Welch t-test**" if normal else "**Mann-Whitney U test**"
    else:
        rec = "**one-way ANOVA** with Tukey HSD" if normal and equal_var else (
            "**Welch ANOVA** (or Kruskal-Wallis)" if normal else "**Kruskal-Wallis** test with pairwise comparisons")
    notes = [f"{k} groups in **{g}**, response **{y}** (n per group {min(len(v) for v in parts.values())}–"
             f"{max(len(v) for v in parts.values())})",
             "normality (Shapiro-Wilk per group): " + ("not rejected" if normal else "rejected for at least one group"),
             "equal variances (Levene): " + ("not rejected" if equal_var else "rejected")]
    if small:
        notes.append("small groups: normality tests have little power, so also check the Q-Q plots")
    return (f"For your data I suggest the {rec}.\n\n" + "\n".join(f"- {n}" for n in notes) +
            f"\n\nNot the columns you meant? Name them in your question, e.g. *compare {num[-1]} between "
            f"{txt[-1]}*.\n\n" + general)


# ----------------------------------------------------------------------------------------------- chart advisor
CHART_RULES = [  # (words in the question, chart type in the Chart builder, why)
    (r"time|trend|over (the )?(days|months|years)|series|monitor", "Line",
     "a **line chart** (time on X; one line per site or group). For many points add a rolling median; for "
     "trend statistics use *💧 Water quality → Trends* or *⏱️ Kinetics*."),
    (r"dose|concentration.response|ec50|inhibition", "Dose-response / titration curve",
     "a **dose-response curve**: response against log concentration, with the fitted model and EC50 marked."),
    (r"compar|group|treatment|differ|between|lab", "Box plot",
     "a **box plot with the points shown** (or a strip/dot plot for small n). Bar charts of means hide the spread; "
     "use them only with error bars (SD or 95 % CI) and say which."),
    (r"relat|correl|versus|vs\.?|depend|against|predict|agree|method comparison", "Scatter + fit statistics (cross plot, log-log)",
     "a **scatter plot** with a fit line and R²; for method comparison a cross plot with the 1:1 line (and a "
     "Bland-Altman plot in *🧪 Hypothesis tests*)."),
    (r"distribut|normal|spread|histogram|skew", "Histogram",
     "a **histogram** or **violin plot**; check normality with a Q-Q plot in *📊 Descriptive statistics*."),
    (r"proportion|composition|share|percent|part of|abundance", "Bar (mean ± error)",
     "a **stacked bar chart** of percentages (one bar per sample). Pie charts only for ≤ 5 parts of one whole."),
    (r"many variables|all variables|overview|pattern|cluster|multivariate", "Scatter matrix",
     "a **scatter matrix** for up to ~6 variables; for more, a **PCA biplot** or a **clustered heat map** "
     "(*🔬 Multivariate* or *🌳 Sequences & phylogeny → Heat map*)."),
    (r"spectrum|chromatogram|uv|ir\b|nmr", "Spectrum / chromatogram",
     "a **spectrum/chromatogram plot** with smoothing and peak picking; overlay several with *Overlay / stacked*."),
    (r"mixture|ternary|three components", "Ternary diagram", "a **ternary diagram**."),
]


def chart_advice(message, df=None):
    """Best chart for the goal named in the question, or for the loaded data. Returns (text, action or None)."""
    m = message.lower()
    for pat, kind, why in CHART_RULES:
        if re.search(pat, m):
            return f"For that I suggest {why}", _chart_act(kind)
    if df is not None and not getattr(df, "empty", True):
        sug = profile(df)
        pages = [a["page"] for _, a in sug]
        if "🐟 Ecotoxicology" in pages and sug[0][1]["value"]:
            return "Your data look like a concentration-response test: " + CHART_RULES[1][2], _chart_act(CHART_RULES[1][1])
        num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
        txt = [c for c in df.columns if c not in num and 2 <= df[c].nunique() <= 20]
        timec = _match(df.columns, r"date|time|day|hour|week|month")
        if timec:
            return f"**{timec[0]}** looks like time, so: " + CHART_RULES[0][2], _chart_act("Line")
        if txt and num:
            return f"To compare **{num[0]}** between the groups of **{txt[0]}**: " + CHART_RULES[2][2], _chart_act("Box plot")
        if len(num) >= 3:
            return CHART_RULES[6][2][0].upper() + CHART_RULES[6][2][1:], _chart_act("Scatter matrix")
        if len(num) == 2:
            return "With two numeric columns: " + CHART_RULES[3][2], _chart_act(CHART_RULES[3][1])
    return ("Tell me what the chart should show — e.g. *compare groups*, *trend over time*, *relationship between "
            "two variables*, *distribution*, *composition*, *dose-response* — and I will suggest the chart."), None


def _chart_act(kind):
    from_family = "Chemistry" if kind in ("Spectrum / chromatogram", "Mass spectrum (stick plot)", "Ternary diagram",
                                          "Overlay / stacked traces", "Dose-response / titration curve") else "General"
    return {"label": f"🎨 Open the Chart builder: {kind}", "page": "🎨 Chart builder", "key": "ch_kind", "value": kind,
            "extra": {"ch_family": from_family}}


# ------------------------------------------------------------------------------------------------ memory
class Memory:
    """Your questions, kept in ~/.jilfema/assistant_memory.json (only on this computer; never sent anywhere).
    path=None keeps them for this session only (tablet / browser version)."""

    def __init__(self, path=None, limit=300):
        self.path, self.limit, self.items = path, limit, []
        if path and os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as fh:
                    data = json.load(fh)
                self.items = [d for d in data.get("questions", []) if isinstance(d, dict) and "q" in d][-limit:]
            except (OSError, ValueError):
                self.items = []

    def add(self, question, section=None):
        self.items.append({"q": question[:300], "section": section, "t": time.strftime("%Y-%m-%d %H:%M")})
        self.items = self.items[-self.limit:]
        self._save()

    def clear(self):
        self.items = []
        if self.path and os.path.exists(self.path):
            os.remove(self.path)

    def _save(self):
        if not self.path:
            return
        try:
            os.makedirs(os.path.dirname(self.path), exist_ok=True)
            tmp = self.path + ".tmp"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump({"questions": self.items}, fh, ensure_ascii=False, indent=0)
            os.replace(tmp, self.path)
        except OSError:
            pass

    def recent(self, n=8):
        seen, out = set(), []
        for d in reversed(self.items):
            if d["q"].lower() not in seen:
                seen.add(d["q"].lower())
                out.append(d)
            if len(out) == n:
                break
        return out

    def topics(self, n=3):
        counts = {}
        for d in self.items:
            if d.get("section"):
                counts[d["section"]] = counts.get(d["section"], 0) + 1
        return sorted(counts.items(), key=lambda kv: -kv[1])[:n]

    def suggestions(self, n=3):
        """Questions you have not asked yet from the sections you use most."""
        asked = {d["q"].lower() for d in self.items}
        out = []
        for sec, _ in self.topics():
            for q, s, _ in H.FAQ:
                if s == sec and q.lower() not in asked and q not in out:
                    out.append(q)
                    break
        return out[:n]


def default_memory_path():
    return os.path.join(os.path.expanduser("~"), ".jilfema", "assistant_memory.json")


# ------------------------------------------------------------------------------------------------ ask online
def online_question(question, df=None, page=None):
    """A question to copy into a search engine or an online assistant: the question plus a description of the data
    (column names, types and size — never the values)."""
    lines = [question.strip().rstrip("?") + "?", "",
             "Context: I analyse lab data with JILFEMA, an offline Python app (pandas, SciPy, statsmodels"
             + (f"; I was using its '{page.split(' ', 1)[-1]}' page" if page else "") + ")."]
    if df is not None and not getattr(df, "empty", True):
        cols = []
        for c in list(df.columns)[:25]:
            col = df[c]
            if pd.api.types.is_numeric_dtype(col):
                cols.append(f"{c} (numeric)")
            else:
                cols.append(f"{c} (text, {col.nunique()} different values)")
        more = f" and {len(df.columns) - 25} more" if len(df.columns) > 25 else ""
        lines.append(f"My table has {len(df)} rows and these columns: {', '.join(cols)}{more}.")
        gaps = int(df.isna().sum().sum())
        if gaps:
            lines.append(f"It has {gaps} empty cells.")
    lines.append("Please explain which method fits, its assumptions, and how to interpret and report the result.")
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------------ main reply
def reply(message, ctx, df=None, memory=None):
    """Answer one chat message. ctx: dict kept between messages (last section, workflow, step).
    Returns {"text", "actions", "suggest", "online"}; "online" is True when the help had no answer."""
    out = _reply(message, ctx, df, memory)
    out.setdefault("online", False)
    if memory is not None and message.strip() and not NEXT.search(message) and not GREETING.search(message) \
            and not (THANKS.search(message) and len(message.split()) <= 5):
        memory.add(message.strip(), ctx.get("section"))
    return out


def _reply(message, ctx, df, memory):
    msg = message.strip()
    if not msg:
        return {"text": "Type a question.", "actions": [], "suggest": STARTERS[:3]}
    if GREETING.search(msg) and len(msg.split()) <= 4:
        extra = memory.suggestions(2) if memory is not None else []
        return {"text": "Hello! Ask me how to do something in JILFEMA, what to try when something does not work, "
                        "which chart or test to use, or *what can I do with my data?*" +
                        ("\n\nWelcome back — based on your earlier questions you might like:" if extra else ""),
                "actions": [], "suggest": (extra + STARTERS)[:4]}
    if THANKS.search(msg) and len(msg.split()) <= 5:
        return {"text": "You're welcome. Anything else?", "actions": [], "suggest": ctx.get("suggest", STARTERS[:3])}
    if RECENT.search(msg):
        if memory is None or not memory.items:
            return {"text": "I have no questions remembered yet.", "actions": [], "suggest": STARTERS[:3]}
        rec = memory.recent(8)
        tops = ", ".join(f"{s} ({n})" for s, n in memory.topics())
        return {"text": "Your recent questions:\n" + "\n".join(f"- {d['t']}: {d['q']}" for d in rec) +
                        (f"\n\nYou ask most about: {tops}." if tops else ""),
                "actions": [], "suggest": [d["q"] for d in rec[:3]]}
    if CAPS.search(msg):
        return {"text": "I can:\n- answer *how do I…* questions from JILFEMA's help and take you to the right page;\n"
                        "- suggest what to try when something does not work (*the EC50 fit fails*, *R² is low*…);\n"
                        "- walk you through a workflow step by step (type *next*);\n"
                        "- suggest analyses and the best chart for the data you loaded;\n"
                        "- help you choose a statistical test;\n"
                        "- remember your questions (on this computer only) to suggest related topics;\n"
                        "- when I have no answer, write the question for you to copy and ask online.\n\n"
                        "I work offline from the built-in help; I am not a general AI.",
                "actions": [], "suggest": STARTERS[:4]}
    if NEXT.search(msg):
        if not ctx.get("workflow") and ctx.get("offer_workflow"):
            ctx.update(workflow=ctx.pop("offer_workflow"), step=-1, last_title=None)
        if ctx.get("workflow"):
            wf = ctx["workflow"]
            steps = H.WORKFLOWS[wf]
            i = ctx.get("step", 0) + 1
            if i >= len(steps):
                ctx.pop("workflow", None)
                return {"text": f"That was the last step of *{wf}*. ✅", "actions": [], "suggest": STARTERS[:3]}
            ctx.update(step=i, last_title=wf)
            return {"text": f"**{wf} — step {i + 1} of {len(steps)}:** {steps[i]}",
                    "actions": _actions_from_text(steps[i]), "suggest": ["next"] if i + 1 < len(steps) else []}
        return {"text": "There is no step-by-step workflow running. Ask for one, e.g. *steps to validate a method* "
                        "or *steps to make a phylogenetic tree*.", "actions": [],
                "suggest": [f"Steps: {w}" for w in list(H.WORKFLOWS)[:3]]}
    if CHART.search(msg):
        text, act = chart_advice(msg, df)
        ctx.update(section="🎨 Chart builder", last_title="chart")
        return {"text": text + "\n\nAny chart can then be edited (titles, axes, log scale) and exported as an image "
                               "or into the report.", "actions": [act] if act else [],
                "suggest": ["How do I export a chart for a publication?", "How do I edit the chart axes?",
                            "What can I do with my data?"]}
    if WHICH_TEST.search(msg):
        ctx.update(section="🧪 Hypothesis tests", last_title="tests")
        return {"text": choose_test(df, msg), "actions": [_act("➡️ Go to 🧪 Hypothesis tests", "🧪 Hypothesis tests")],
                "suggest": ["Which chart is best to compare groups?", "How do I find NOEC and LOEC?",
                            "What can I do with my data?"]}
    if SUGGEST.search(msg) and not PROBLEM.search(msg):
        sug = profile(df)
        if not sug:
            return {"text": "No data is loaded yet. Load a file or an example in the sidebar (*🏠 Data*), then ask "
                            "again and I will suggest analyses for it.", "actions": [_act("➡️ Go to 🏠 Data", "🏠 Data")],
                    "suggest": STARTERS[1:4]}
        text = "Based on the columns of your data, you could:\n" + "\n".join(f"{i}. {r}" for i, (r, _) in
                                                                           enumerate(sug, 1))
        return {"text": text, "actions": [a for _, a in sug][:6],
                "suggest": ["Which chart is best for my data?", "Which test should I use to compare groups?",
                            "How do I make a report?"]}

    problem = bool(PROBLEM.search(msg))
    query = msg + (" what can I try" if problem else "")
    hits = H.ask(query, top=6)
    follow = len(msg.split()) <= 7 and PRONOUN.search(msg) and ctx.get("last_title")
    if follow and (not hits or hits[0][0] < 0.25):  # a short follow-up: keep the topic of the conversation
        hits = H.ask(f"{query} {ctx['last_title']} {ctx.get('section', '')}", top=6) or hits
    if hits and len(hits) > 1 and hits[0][1] == ctx.get("last_title"):
        hits = hits[1:] + hits[:1]  # do not repeat the previous answer
    if not hits:
        return {"text": "I don't have an answer for that in JILFEMA's help. Below is the question written out so you "
                        "can copy it and ask online (a search engine or an AI assistant); it describes your data's "
                        "columns but includes none of the values. You can also try other words (EC50, LOD, PCA, "
                        "half-life, MRM, PERMANOVA…).", "actions": [], "suggest": STARTERS[:3], "online": True}
    if _coverage(msg, hits[0]) < 0.34 and not follow:
        close = [h[1] for h in hits[:3]]
        return {"text": "I'm not sure JILFEMA's help covers that. The closest topics are below; the question to "
                        "copy and ask online is also below (it describes your data's columns but includes none of "
                        "the values).", "actions": [], "suggest": close, "online": True}
    _, title, section, text, kind = hits[0]
    ctx.update(section=section, last_title=title)
    ctx.pop("offer_workflow", None)
    actions = [a for a in [_section_action(section)] if a]
    if kind == "guide":
        actions = [{"label": "📖 Open the validation guide", "page": "❓ Help", "key": "help_section",
                    "value": "📘 Validation guide (full text)",
                    "extra": {"help_mode": "📚 Browse the help & demo charts"}}]
    if kind == "workflow":
        steps = H.WORKFLOWS[title]
        ctx.update(workflow=title, step=0)
        body = (f"**{title}** — {len(steps)} steps. I'll go one at a time (type *next*), or see them all in "
                f"*📚 Browse the help → 🧭 Step-by-step workflows*.\n\n**Step 1:** {steps[0]}")
        actions = _actions_from_text(steps[0]) or actions
        suggest = ["next"]
    else:
        ctx.pop("workflow", None)
        body = (f"**{title}**\n\n{text}" if kind == "faq" else
                f"From the **validation guide** — *{title}*:\n\n{text}" if kind == "guide" else
                f"From the help on **{section}** — *{title}*:\n\n{text}")
        wf = next((t for _, t, _, _, k in hits[1:] if k == "workflow"), None)
        suggest = []
        if wf:
            ctx["offer_workflow"] = wf
            body += f"\n\nType *next* to go step by step through the workflow *{wf}*."
            suggest.append("next")
    for _, t, s, _, k in hits[1:]:
        q = t if k in ("faq", "workflow") or t == s else f"{t} ({s.split(' ', 1)[-1]})"
        if q not in suggest and t != title and len(suggest) < 4:
            suggest.append(q)
    weak = hits[0][0] < 0.12
    if weak:
        body += "\n\n*This may not be what you meant — the question to ask online is below.*"
    ctx["suggest"] = suggest
    return {"text": body, "actions": actions, "suggest": suggest, "online": weak}


def _coverage(question, hit):
    """Share of the question's content words (with synonyms) that occur in the matched passage."""
    from sklearn.feature_extraction.text import ENGLISH_STOP_WORDS
    stop = ENGLISH_STOP_WORDS | {"use", "make", "need", "want", "data", "jilfema", "calculate", "get", "best", "way",
                                 "possible", "help", "please", "know", "tell", "explain", "mean", "meaning"}
    words = [w for w in re.findall(r"[a-z0-9]+", question.lower()) if len(w) > 2 and w not in stop]
    if not words:
        return 1.0
    passage = H._expand(f"{hit[1]} {hit[2]} {hit[3]}")
    pw = set(passage.split())
    found = 0
    for w in words:
        alts = {w} | set(H.SYNONYMS.get(w, "").split())
        if alts & pw or any(p.startswith(w[:5]) for p in pw if len(w) >= 5):
            found += 1
    return found / len(words)


def _actions_from_text(text):
    """'Go to' buttons for the pages named in a step of a workflow."""
    out = []
    for page in list(H.TOPICS) + list(_PAGE_FUNCTION_KEYS):
        name = page.split(" ", 1)[-1]
        if name in text and page not in [a["page"] for a in out] and page in _all_pages():
            out.append(_act(f"➡️ Go to {page}", page))
    return out[:3]


def _all_pages():
    return ["🏠 Data", "📊 Descriptive statistics", "🧪 Hypothesis tests", "📈 Correlation & regression",
            "📏 Calibration & validation", "🧭 Design of experiments", "🔬 Multivariate (PCA, HCA, PLS)",
            "⏱️ Kinetics & degradation", "💧 Water quality", "🐟 Ecotoxicology", "🧬 MS identification",
            "🌳 Sequences & phylogeny", "✅ QC control charts", "🎨 Chart builder", "📄 Report"]
