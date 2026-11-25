"""Languages for JILFEMA's interface.

Every text that Streamlit shows (titles, captions, buttons, labels, tabs, expanders, messages) passes through one
lookup: if the chosen language's translation file has that exact English text, the translation is shown;
otherwise the English text. Settings, column names, numbers and results are never translated, and the choices
inside lists stay as they are, so the calculations do not depend on the language.

Translation files are JSON (jilfema/locales/<code>.json; your own edits in ~/.jilfema/locales/<code>.json win):
    {"_meta": {"name": "Yorùbá", "english": "Yoruba", "rtl": false, "status": "..."},
     "strings": {"🏠 Data": "🏠 Àkójọpọ̀ dátà", ...}}
Empty translations fall back to English. **🌐 Language → Collect the texts on screen** records every English text
shown while you use JILFEMA, so a native speaker can translate exactly what is needed and load the file back.
"""

import functools
import inspect
import json
import os

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "locales")
USER_DIR = os.path.join(os.path.expanduser("~"), ".jilfema", "locales")

# Most spoken languages (total speakers, Ethnologue 2025) and the Nigerian languages asked for. Order: English
# first, then by name as written in the language.
LANGUAGES = {
    "en": ("English", "English"), "zh": ("简体中文", "Chinese"), "hi": ("हिन्दी", "Hindi"),
    "es": ("Español", "Spanish"), "fr": ("Français", "French"), "ar": ("العربية", "Arabic"),
    "bn": ("বাংলা", "Bengali"), "pt": ("Português", "Portuguese"), "ru": ("Русский", "Russian"),
    "ur": ("اردو", "Urdu"), "id": ("Bahasa Indonesia", "Indonesian"), "de": ("Deutsch", "German"),
    "ja": ("日本語", "Japanese"), "tr": ("Türkçe", "Turkish"), "sw": ("Kiswahili", "Swahili"),
    "ha": ("Hausa", "Hausa"), "yo": ("Yorùbá", "Yoruba"), "ig": ("Igbo", "Igbo"),
    "abn": ("Abua", "Abua"),
}
RTL = {"ar", "ur"}
REVIEW = {"ha", "yo", "ig"}  # first drafts: to be checked by native speakers
TEMPLATE_ONLY = {"abn"}

_state = {"code": "en", "collect": False}
_cache = {}


def _load(code):
    if code in _cache:
        return _cache[code]
    strings, meta = {}, {}
    for folder in (HERE, USER_DIR):  # the user's own file overrides the built-in one, string by string
        path = os.path.join(folder, f"{code}.json")
        if os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as fh:
                    data = json.load(fh)
                meta.update(data.get("_meta", {}))
                strings.update({k: v for k, v in data.get("strings", {}).items() if isinstance(v, str) and v.strip()})
            except (OSError, ValueError):
                pass
    _cache[code] = (strings, meta)
    return _cache[code]


def reload(code=None):
    if code:
        _cache.pop(code, None)
    else:
        _cache.clear()


def label(code):
    """How a language appears in the menu: its own name, the English name, and its status."""
    native, english = LANGUAGES[code]
    notes = ([english] if english != native else []) + (["draft, needs native review"] if code in REVIEW else []) \
        + (["template to fill in"] if code in TEMPLATE_ONLY else [])
    return f"{native} ({' · '.join(notes)})" if notes else native


def _pref_path():
    return os.path.join(os.path.expanduser("~"), ".jilfema", "language.txt")


def saved_language():
    try:
        with open(_pref_path(), encoding="utf-8") as fh:
            code = fh.read().strip()
        return code if code in LANGUAGES else "en"
    except OSError:
        return "en"


def save_language(code):
    try:
        os.makedirs(os.path.dirname(_pref_path()), exist_ok=True)
        with open(_pref_path(), "w", encoding="utf-8") as fh:
            fh.write(code)
    except OSError:
        pass  # read-only or browser: the choice holds for this session


def set_language(code, collect=False):
    _state["code"] = code if code in LANGUAGES else "en"
    _state["collect"] = collect


def _session():
    """The Streamlit session's own settings when running inside the app (each browser window keeps its language)."""
    try:
        from streamlit.runtime.scriptrunner import get_script_run_ctx
        if get_script_run_ctx(suppress_warning=True) is None:
            return None
        import streamlit as st
        return st.session_state
    except Exception:  # noqa: BLE001 - outside Streamlit
        return None


def current():
    S = _session()
    if S is not None and S.get("ui_lang") in LANGUAGES:
        return S["ui_lang"]
    return _state["code"]


def name(code=None):
    return LANGUAGES.get(code or _state["code"], LANGUAGES["en"])[1]


def t(text):
    """Translation of an English text in the current language (the text itself when there is none)."""
    if not isinstance(text, str) or not text:
        return text
    S = _session()
    code = S.get("ui_lang", "en") if S is not None else _state["code"]
    if (S.get("i18n_collect") if S is not None else _state["collect"]) and len(text) < 2000:
        _SEEN[text] = _SEEN.get(text, 0) + 1
    if code == "en" or code not in LANGUAGES:
        return text
    return _load(code)[0].get(text, text)


_SEEN = {}


def seen():
    return dict(_SEEN)


def clear_seen():
    _SEEN.clear()


def reference():
    """The English texts of the menus, buttons and pages that the built-in translations cover."""
    try:
        with open(os.path.join(HERE, "_reference.json"), encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return []


def coverage(code):
    """Share of the reference texts (or of the texts collected on screen) that have a translation."""
    strings = _load(code)[0]
    ref = list(_SEEN) or reference()
    if not ref:
        return 0.0, 0, 0
    done = sum(1 for s in ref if s in strings)
    return done / len(ref), done, len(ref)


def template(code, texts=None):
    """A translation file to fill in: every text (collected on screen, or the built-in list) with the current
    translation or an empty string."""
    strings, meta = _load(code)
    ref = texts or list(dict.fromkeys(reference() + list(_SEEN)))
    native, english = LANGUAGES.get(code, (code, code))
    return {"_meta": {"name": meta.get("name", native), "english": english, "rtl": code in RTL,
                      "status": meta.get("status", "to be translated"),
                      "how": "Translate each value; keep emojis, **bold** marks, {placeholders} and units. Leave a "
                             "value empty to keep the English text."},
            "strings": {s: strings.get(s, "") for s in ref}}


def save_user_file(code, data):
    """Keep a translation file loaded by the user (desktop: ~/.jilfema/locales; returns the path)."""
    if not isinstance(data, dict) or not isinstance(data.get("strings"), dict):
        raise ValueError("Not a JILFEMA translation file (needs a 'strings' object).")
    if not all(isinstance(k, str) and isinstance(v, str) for k, v in data["strings"].items()):
        raise ValueError("Every translation must be text.")
    os.makedirs(USER_DIR, exist_ok=True)
    path = os.path.join(USER_DIR, f"{code}.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    reload(code)
    return path


def ai_instruction():
    """Added to the local AI's instructions: answer in the chosen language."""
    code = current()
    if code == "en":
        return ""
    return (f"\n\nLANGUAGE: write your whole answer in {name(code)} ({LANGUAGES[code][0]}). Keep numbers, column "
            "names, units, statistical test names and JILFEMA's menu names as they appear.")


# ------------------------------------------------------------------------------------------------ Streamlit
_TEXT_FIRST = ["title", "header", "subheader", "caption", "markdown", "info", "success", "warning", "error",
               "button", "download_button", "checkbox", "toggle", "radio", "selectbox", "multiselect", "slider",
               "select_slider", "number_input", "text_input", "text_area", "file_uploader", "expander", "popover",
               "metric", "form_submit_button", "date_input", "color_picker", "toast", "segmented_control", "pills", "text", "write", "data_editor"]
_patched = {"done": False}


def display(text):
    from jilfema.presentation import plain
    return plain(t(text))


def _wrap(fn):
    parameters = list(inspect.signature(fn).parameters)
    positions = [name for name in parameters if name != "self"]
    options_widget = fn.__name__ in ("radio", "selectbox", "multiselect", "select_slider", "segmented_control", "pills")
    fmt_position = positions.index("format_func") if "format_func" in positions else None

    @functools.wraps(fn)
    def inner(self, *args, **kwargs):
        from jilfema.presentation import plain
        if fn.__name__ in ("button", "download_button", "form_submit_button", "file_uploader", "data_editor") and kwargs.get("key"):
            session = _session()
            if session is not None:
                transient = session.setdefault("_jilfema_transient_keys", [])
                if kwargs["key"] not in transient:
                    transient.append(kwargs["key"])
        if args and isinstance(args[0], str):
            args = (plain(t(args[0]), action=fn.__name__ in ("button", "download_button", "form_submit_button")),) + args[1:]
        for kw in ("label", "body", "help", "placeholder"):
            if isinstance(kwargs.get(kw), str):
                kwargs[kw] = plain(t(kwargs[kw]), action=kw == "label" and fn.__name__ in ("button", "download_button"))
        if "icon" in kwargs:
            kwargs["icon"] = None
        if options_widget and fmt_position is not None:
            positional = len(args) > fmt_position
            formatter = args[fmt_position] if positional else kwargs.get("format_func")
            def formatted(value):
                return display((formatter or str)(value))
            if positional:
                args = args[:fmt_position] + (formatted,) + args[fmt_position + 1:]
            else:
                kwargs["format_func"] = formatted
        return fn(self, *args, **kwargs)
    return inner


def _wrap_tabs(fn):
    @functools.wraps(fn)
    def inner(self, tabs, *args, **kwargs):
        return fn(self, [display(x) for x in tabs], *args, **kwargs)
    return inner


def install():
    """Route Streamlit's text through t() (once per process). Widget keys and values are unchanged."""
    if _patched["done"]:
        return
    import streamlit as st
    from streamlit.delta_generator import DeltaGenerator
    main = st.button.__self__
    for nm in _TEXT_FIRST:
        orig = getattr(DeltaGenerator, nm, None)
        if orig is None:
            continue
        setattr(DeltaGenerator, nm, _wrap(orig))
        if hasattr(st, nm) and getattr(getattr(st, nm), "__self__", None) is main:
            setattr(st, nm, getattr(main, nm))
    DeltaGenerator.tabs = _wrap_tabs(DeltaGenerator.tabs)
    st.tabs = main.tabs
    if hasattr(st, "toast") and not hasattr(st.toast, "__self__"):  # st.toast is a plain function
        orig_toast = st.toast
        st.toast = functools.wraps(orig_toast)(lambda body, *a, **k: orig_toast(display(body), *a, **k))
    _patched["done"] = True


RTL_CSS = """<style>
[data-testid="stMarkdownContainer"], [data-testid="stSidebar"], [data-testid="stWidgetLabel"],
[data-testid="stCaptionContainer"], [data-testid="stAlert"], .stTabs [role="tab"], [data-testid="stExpander"] summary
{direction: rtl; text-align: right;}
</style>"""
