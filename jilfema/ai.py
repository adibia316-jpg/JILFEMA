"""JILFEMA AI: a local language model that answers questions about using JILFEMA, statistics and the loaded data.

- Runs on this computer with llama.cpp (llama-cpp-python, MIT licence); nothing is sent anywhere.
- Open-licence models (Apache-2.0 / MIT, commercial use allowed), downloaded once from Hugging Face over HTTPS,
  with the file size and SHA-256 checksum checked against Hugging Face's file list, into ~/.jilfema/models.
- Every answer is grounded in JILFEMA's own help (the passages the offline assistant finds) and a summary of the
  loaded data (column names, types, counts and ranges), and the model is told to say when it is unsure.
- It only writes text: it cannot change data, run code or open files.
"""

import os
import re

import pandas as pd

from jilfema import help as H

HF = "https://huggingface.co"

# label → repository, file pattern (one file, or the first of a split model), licence, sizes
MODELS = {
    "Small — Qwen2.5 1.5B Instruct (recommended)": {
        "repo": "Qwen/Qwen2.5-1.5B-Instruct-GGUF", "pattern": r"q4_k_m\.gguf$", "licence": "Apache-2.0",
        "download_gb": 1.1, "ram_gb": 2.5, "ctx": 4096},
    "Medium — Phi-3 mini 3.8B Instruct": {
        "repo": "microsoft/Phi-3-mini-4k-instruct-gguf", "pattern": r"q4\.gguf$", "licence": "MIT",
        "download_gb": 2.4, "ram_gb": 4.5, "ctx": 4096},
    "Large — Qwen2.5 7B Instruct (best answers, needs 8 GB+ memory)": {
        "repo": "Qwen/Qwen2.5-7B-Instruct-GGUF", "pattern": r"q4_k_m(-\d{5}-of-\d{5})?\.gguf$",
        "licence": "Apache-2.0", "download_gb": 4.7, "ram_gb": 8.0, "ctx": 4096},
    "Smallest — Qwen2.5 0.5B Instruct (basic answers, any computer)": {
        "repo": "Qwen/Qwen2.5-0.5B-Instruct-GGUF", "pattern": r"q4_k_m\.gguf$", "licence": "Apache-2.0",
        "download_gb": 0.4, "ram_gb": 1.2, "ctx": 4096},
}
DEFAULT = next(iter(MODELS))
MAX_MODEL_BYTES = 8 * 1024 ** 3

SYSTEM = (
    "You are JILFEMA's assistant, inside JILFEMA, an offline application for statistics and chemical analysis "
    "(calibration, method validation, design of experiments, ecotoxicology, LC-HRMS identification, water quality, "
    "multivariate analysis, sequences and phylogeny, mixed models, power analysis). Answer the user's question "
    "clearly and briefly, in plain language, for a lab scientist.\n"
    "Rules:\n"
    "1. To say where something is in JILFEMA, use ONLY the page and menu names that appear in the HELP EXCERPTS. "
    "Never invent buttons, pages or features. If the excerpts do not cover it, say that JILFEMA's help does not "
    "cover it and answer from general statistical knowledge, saying so.\n"
    "2. For the user's data use only the DATA SUMMARY; never invent values or results.\n"
    "3. Recommend methods that suit the data and say which assumptions to check. If you are not sure, say so.\n"
    "4. Do not give medical, legal or safety advice beyond what a lab method guideline would say.\n"
    "5. Use short paragraphs or bullet points; at most about 200 words unless asked for more."
)


# ------------------------------------------------------------------------------------------------ engine
def ready_path(S):
    """Path of the model to use when JILFEMA AI is set up and switched on (computer version), else None."""
    from jilfema.platform import IS_BROWSER
    if IS_BROWSER or not S.get("help_ai_on", True) or not engine_available():
        return None
    return local_path(S.get("help_ai_model", DEFAULT))


def engine_available():
    try:
        import llama_cpp  # noqa: F401
        return True
    except Exception:  # noqa: BLE001 - missing, or a broken build
        return False


def install_command():
    """pip command to install the engine from pre-built packages (no compiler needed)."""
    import platform
    import sys
    index = "metal" if platform.system() == "Darwin" and platform.machine() == "arm64" else "cpu"
    return [sys.executable, "-m", "pip", "install", "--only-binary=llama-cpp-python", "llama-cpp-python",
            "--extra-index-url", f"https://abetlen.github.io/llama-cpp-python/whl/{index}"]


def install_problem(output):
    """A plain explanation when the engine could not be installed, from pip's output."""
    import platform
    import sys
    low = output.lower()
    if "no matching distribution" in low or "could not find a version" in low:
        return (f"There is no ready-made AI engine for Python {sys.version_info.major}.{sys.version_info.minor} on "
                f"{platform.system()} {platform.machine()}. JILFEMA does not compile it (that needs developer "
                "tools). Use the desktop app (the engine is included), or a Python version with ready-made packages "
                "(3.10–3.12 usually work), then try again.")
    if "network" in low or "connection" in low or "timed out" in low or "proxy" in low:
        return "The internet connection failed. Check the connection (or proxy) and try again."
    return "Installation failed: " + output[-600:]


# ------------------------------------------------------------------------------------------------ models
def model_dir():
    return os.path.join(os.path.expanduser("~"), ".jilfema", "models")


def _folder(label):
    return os.path.join(model_dir(), re.sub(r"[^A-Za-z0-9]+", "_", MODELS[label]["repo"]))


def remote_files(label):
    """[(file name, size, sha256)] of the model files in the repository, from Hugging Face's file list."""
    from jilfema import security
    m = MODELS[label]
    tree = security.fetch_json(f"{HF}/api/models/{m['repo']}/tree/main")
    files = []
    for f in tree:
        name = f.get("path", "")
        if re.search(m["pattern"], name, re.I) and f.get("lfs"):
            files.append((name, int(f["lfs"].get("size") or f.get("size") or 0), f["lfs"].get("oid", "")))
    if not files:
        raise FileNotFoundError(f"No matching model file found in {m['repo']}.")
    return sorted(files)


def local_path(label):
    """Path of the downloaded model (first part of a split model), or None."""
    folder = _folder(label)
    if not os.path.isdir(folder):
        return None
    names = sorted(n for n in os.listdir(folder) if n.endswith(".gguf") and re.search(MODELS[label]["pattern"], n, re.I))
    if not names or not os.path.exists(os.path.join(folder, "verified.txt")):
        return None
    return os.path.join(folder, names[0])


def download(label, progress=None):
    """Download and verify the model files. Returns the path of the model."""
    from jilfema import security
    files = remote_files(label)
    folder = _folder(label)
    total = sum(s for _, s, _ in files) or 1
    done = 0
    for name, size, sha in files:
        if not sha or len(sha) != 64:
            raise security.DownloadRefused(f"No checksum is published for {name}; not downloaded.")
        url = f"{HF}/{MODELS[label]['repo']}/resolve/main/{name}"

        def prog(f, base=done, sz=size):
            if progress:
                progress(min((base + f * sz) / total, 1.0))
        path, digest = security.download(url, folder, prog, max_bytes=MAX_MODEL_BYTES, allowed_ext=(".gguf",))
        if digest != sha or (size and os.path.getsize(path) != size):
            os.remove(path)
            raise security.DownloadRefused(f"{name}: the checksum does not match the published one; the file was "
                                           "deleted.")
        done += size
    with open(os.path.join(folder, "verified.txt"), "w") as fh:
        fh.write("\n".join(f"{n} {s} {h}" for n, s, h in files))
    return local_path(label)


def delete(label):
    import shutil
    unload()
    folder = _folder(label)
    if os.path.isdir(folder):
        shutil.rmtree(folder)


_LOADED = {}
_TIMER = [None]
CPU_SHARES = {"Most of the processor (fastest answers)": 1.0, "Half of the processor": 0.5,
              "A quarter of the processor (computer stays most responsive)": 0.25}


def threads_for(share):
    n = os.cpu_count() or 2
    return max(1, n - 1) if share >= 1 else max(1, int(n * share))


def load(path, ctx=4096, threads=None):
    """The llama.cpp model (kept in memory once loaded; one model at a time)."""
    threads = threads or threads_for(1.0)
    key = (path, ctx, threads)
    if key not in _LOADED:
        from llama_cpp import Llama
        _LOADED.clear()
        _LOADED[key] = Llama(model_path=path, n_ctx=ctx, n_threads=threads, verbose=False)
    return _LOADED[key]


def unload():
    """Free the model's memory (it is loaded again, in a few seconds, at the next question)."""
    _LOADED.clear()
    import gc
    gc.collect()


def unload_later(minutes):
    """Free the memory when the AI has not been used for `minutes` (each use restarts the clock); 0 = never."""
    import threading
    if _TIMER[0] is not None:
        _TIMER[0].cancel()
        _TIMER[0] = None
    if minutes and minutes > 0:
        t = threading.Timer(minutes * 60, unload)
        t.daemon = True
        t.start()
        _TIMER[0] = t


def loaded():
    return bool(_LOADED)


# ------------------------------------------------------------------------------------------------ context
def data_summary(df, name="", max_cols=30):
    """Compact description of the loaded table: size, columns, types, missing values and ranges (stays local)."""
    if df is None or getattr(df, "empty", True):
        return "No data loaded."
    lines = [f"Data set '{name}': {len(df)} rows, {df.shape[1]} columns."]
    for c in list(df.columns)[:max_cols]:
        s = df[c]
        miss = int(s.isna().sum())
        if pd.api.types.is_numeric_dtype(s):
            v = s.dropna()
            desc = (f"numeric, min {v.min():.4g}, median {v.median():.4g}, max {v.max():.4g}" if len(v) else "numeric, empty")
        else:
            top = s.astype(str).value_counts().head(4)
            desc = f"text, {s.nunique()} different values (e.g. {', '.join(top.index)})"
        lines.append(f"- {c}: {desc}" + (f"; {miss} empty" if miss else ""))
    if df.shape[1] > max_cols:
        lines.append(f"- … and {df.shape[1] - max_cols} more columns")
    return "\n".join(lines)


def help_context(question, k=4, max_chars=700):
    hits = H.ask(question, top=k)
    blocks = []
    for score, title, section, text, kind in hits:
        t = re.sub(r"\s+", " ", text).strip()
        blocks.append(f"[{section} — {title}]\n{t[:max_chars]}")
    return "\n\n".join(blocks), hits


def messages(question, df=None, data_name="", history=(), rule_answer="", page=""):
    """Chat messages for the model: system rules, help excerpts, data summary, recent turns, the question."""
    excerpts, _ = help_context(question)
    ctx = (f"HELP EXCERPTS (from JILFEMA's user manual and validation guide):\n{excerpts or '(none found)'}\n\n"
           f"DATA SUMMARY:\n{data_summary(df, data_name)}\n"
           + (f"\nLAST PAGE USED: {page}\n" if page else "")
           + (f"\nJILFEMA'S RULE-BASED SUGGESTION (may help):\n{rule_answer[:900]}\n" if rule_answer else ""))
    from jilfema import i18n
    msgs = [{"role": "system", "content": SYSTEM + i18n.ai_instruction() + "\n\n" + ctx}]
    for h in list(history)[-4:]:
        if h.get("role") in ("user", "assistant") and h.get("text"):
            msgs.append({"role": h["role"], "content": str(h["text"])[:800]})
    msgs.append({"role": "user", "content": question})
    return msgs


def fit_context(msgs, ctx_tokens=4096, reserve=600, chars_per_token=3.2):
    """Keep the prompt within the model's context: drop the oldest turns first, then shorten the excerpts."""
    budget = int((ctx_tokens - reserve) * chars_per_token)
    msgs = [dict(m) for m in msgs]
    size = lambda: sum(len(m["content"]) for m in msgs)  # noqa: E731
    while size() > budget and len(msgs) > 2:
        msgs.pop(1)
    if size() > budget:
        over = size() - budget
        msgs[0]["content"] = msgs[0]["content"][:max(len(SYSTEM) + 200, len(msgs[0]["content"]) - over)]
    return msgs


def stream_answer(llm, msgs, max_tokens=500, temperature=0.3):
    """Yield the answer piece by piece."""
    try:
        n_ctx = llm.n_ctx()
    except Exception:  # noqa: BLE001 - a stand-in engine
        n_ctx = 4096
    msgs = fit_context(msgs, n_ctx, max_tokens + 100)
    for chunk in llm.create_chat_completion(messages=msgs, max_tokens=max_tokens, temperature=temperature,
                                            top_p=0.9, stream=True):
        delta = chunk["choices"][0].get("delta", {})
        if delta.get("content"):
            yield delta["content"]
