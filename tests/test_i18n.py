"""Checks of the language option: every built-in file covers the reference texts with the same emojis, texts are
looked up exactly, missing ones stay English, user files override built-in ones, and the app runs in each language
with the same results. Run with: python tests/test_i18n.py"""

import json
import os
import re
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import i18n  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_every_language_file_is_complete():
    ref = i18n.reference()
    assert len(ref) >= 80
    for code in i18n.LANGUAGES:
        if code == "en":
            continue
        with open(os.path.join(i18n.HERE, f"{code}.json"), encoding="utf-8") as fh:
            data = json.load(fh)
        strings = data["strings"]
        assert set(ref) <= set(strings), code
        if code in i18n.TEMPLATE_ONLY:
            assert not any(strings.values())  # Abua: empty until a native speaker fills it in
            continue
        for en in ref:
            tr = strings[en]
            assert tr.strip(), (code, en)
            pre = re.match(r"^([^\w(]*)", en).group(1)
            assert tr.startswith(pre), (code, en, tr)  # emojis kept
        assert data["_meta"]["rtl"] == (code in i18n.RTL)


def test_lookup_and_fallback():
    i18n.set_language("fr")
    assert i18n.t("🏠 Data") == "🏠 Données"
    assert i18n.t("A text nobody translated") == "A text nobody translated"
    assert "French" in i18n.ai_instruction()
    i18n.set_language("abn")
    assert i18n.t("🏠 Data") == "🏠 Data"  # empty template → English
    i18n.set_language("en")
    assert i18n.t("🏠 Data") == "🏠 Data" and i18n.ai_instruction() == ""


def test_user_file_overrides_and_template():
    home = tempfile.mkdtemp()
    old = i18n.USER_DIR
    i18n.USER_DIR = os.path.join(home, "locales")
    try:
        i18n.save_user_file("abn", {"strings": {"🏠 Data": "🏠 (Abua word)"}})
        i18n.set_language("abn")
        assert i18n.t("🏠 Data") == "🏠 (Abua word)"
        tmpl = i18n.template("abn")
        assert tmpl["strings"]["🏠 Data"] == "🏠 (Abua word)" and tmpl["strings"]["Report"] == ""
        try:
            i18n.save_user_file("abn", {"strings": {"x": 1}})
            raise AssertionError("bad file accepted")
        except ValueError:
            pass
    finally:
        i18n.USER_DIR = old
        i18n.reload()
        i18n.set_language("en")


def test_app_in_other_languages():
    from streamlit.testing.v1 import AppTest
    for code, word in (("fr", "Données"), ("ar", "البيانات"), ("yo", "Dátà")):
        at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=120)
        at.session_state["ui_lang"] = code
        at.run()
        assert not at.exception, at.exception
        assert any(word in str(o) for o in at.radio(key="nav_page").options) or \
            any(word in str(s.value) for s in at.sidebar.markdown) or word in str(at.sidebar)
        at.selectbox(key="nav_workflow").select("Statistics & modelling").run(); at.radio(key="nav_page").set_value("📐 Power & sample size").run()
        assert not at.exception
        assert any("**17 per group**" in m.value for m in at.success)  # same result as in English
    i18n.set_language("en")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
