"""Checks of the help: every page has help, every demo chart draws, and questions find the right answer.
Run with:  python tests/test_help.py"""

import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import help as H  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _pages():
    with open(os.path.join(ROOT, "app.py"), encoding="utf-8") as fh:
        block = fh.read().split("PAGES = {")[1].split("}")[0]
    return re.findall(r'"([^"]+)":', block)


def test_every_page_has_help():
    missing = [p for p in _pages() if p not in H.TOPICS and p != "❓ Help"]
    assert not missing, missing


def test_faq_sections_exist():
    for q, sec, a in H.FAQ:
        assert sec in H.TOPICS, (q, sec)


def test_demo_charts_draw():
    from jilfema.help_demos import DEMOS
    for topic, demos in DEMOS.items():
        assert topic in H.TOPICS, topic
        for title, where, example, fn in demos:
            out = fn()
            assert out is None or isinstance(out, str) or len(out.data) > 0, (topic, title)


def test_questions_find_the_right_answer():
    cases = {"how to get ec50 for daphnia": "EC50", "what is the lod of my calibration": "LOD",
             "can I predict metabolites of carbamazepine": "transformation products",
             "nist library": "spectral library", "half-life of pesticide in soil": "half-life",
             "does switching pages lose my data": "switch pages", "pfas homologues": "PFAS"}
    for q, expected in cases.items():
        title = H.ask(q, 1)[0][1]
        assert expected.lower() in title.lower(), (q, title)
    assert H.ask("banana", 1) == []


def test_help_exports_to_word():
    data = H.to_docx(H.full_markdown())
    assert data[:2] == b"PK" and len(data) > 10000


def test_assistant_conversation():
    import tempfile

    import pandas as pd

    from jilfema import assistant as A
    df = pd.DataFrame({"Lab": ["A"] * 6 + ["B"] * 6 + ["C"] * 6,
                       "Result": [1.0, 1.1, 0.9, 1.05, 0.95, 1.0, 1.3, 1.2, 1.25, 1.35, 1.3, 1.28, 1, 1.1, 1, 0.9, 1, 1.05]})
    ctx = {}
    assert "ANOVA" in A.reply("which test should I use?", ctx, df)["text"]
    r = A.reply("what can I do with my data?", ctx, df)
    assert "Lab" in r["text"] and r["actions"]
    r = A.reply("which chart is best to compare labs", ctx, df)
    assert r["actions"][0]["value"] == "Box plot"
    r = A.reply("my EC50 fit fails", ctx, df)
    assert r["text"].startswith("**What can I try if the EC50 fit")
    # a workflow, step by step
    A.reply("steps to identify an unknown peak in LC-HRMS", ctx, df)
    assert "step" in A.reply("next", ctx, df)["text"].lower()
    # questions outside the help: a question to copy, without the data values
    assert A.reply("who won the football world cup", {}, df)["online"]
    q = A.online_question("who won the football world cup", df)
    assert "Lab (text, 3 different values)" in q and "1.35" not in q
    # memory on disk, and forgetting
    path = os.path.join(tempfile.mkdtemp(), "mem.json")
    m = A.Memory(path)
    A.reply("how do I make a PCA?", {}, df, m)
    assert A.Memory(path).recent()[0]["q"] == "how do I make a PCA?"
    m.clear()
    assert not os.path.exists(path) and not A.Memory(path).items


def test_validation_guide_is_in_the_help_and_up_to_date():
    from jilfema import ai
    from jilfema import assistant as A
    secs = H.guide_sections()
    assert len(secs) > 30 and any(h.startswith("6.10 JILFEMA AI") for _, h, _ in secs)
    hit = H.ask("known limitations of this version", 1)[0]
    assert hit[4] == "guide" and hit[1].startswith("10. Known limitations")
    r = A.reply("what are the known limitations of this version", {})
    assert "validation guide" in r["text"] and r["actions"][0]["value"].startswith("📘")
    assert "10. Known limitations" in ai.messages("known limitations of the Waters reader")[0]["content"]
    assert "6.3 Ecotoxicology" in H.guide_markdown()
    try:  # the text inside JILFEMA must match docs/JILFEMA_validation_guide.docx (tools/guide_to_text.py)
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools"))
        import guide_to_text
        from jilfema.guide_text import SECTIONS
        assert guide_to_text.sections() == SECTIONS, "run python tools/guide_to_text.py"
    except ImportError:
        pass


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
