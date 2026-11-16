"""Modern desktop / legacy tablet rendering and two-level calibration regressions."""

import inspect
import sys
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.stats import f
from streamlit.testing.v1 import AppTest
from jilfema.streamlit_compat import responsive, html_frame
from jilfema.modules.calibration import mandel_test


def test_width_and_iframe_bridges():
    def modern(value, *, width="content"):
        return value, width

    def older(value, *, use_container_width=False):
        return value, use_container_width

    assert responsive(modern, 1) == (1, "stretch")
    assert responsive(modern, 1, stretch=False) == (1, "content")
    assert responsive(older, 1) == (1, True)
    assert responsive(older, 1, stretch=False) == (1, False)

    def integer_width(value, *, width=None, use_container_width=False):
        return value, width, use_container_width

    assert responsive(integer_width, 1) == (1, None, True)
    with patch("jilfema.streamlit_compat.st.iframe", create=True) as current:
        html_frame("<p>preview</p>", height=420)
        current.assert_called_once_with("<p>preview</p>", height=420)
    with (
        patch("jilfema.streamlit_compat.st.iframe", None, create=True),
        patch("streamlit.components.v1.html") as old,
    ):
        html_frame("<p>tablet</p>", height=420)
        old.assert_called_once_with("<p>tablet</p>", height=420, scrolling=True)

    def broken(*, width=None):
        raise TypeError("a real application error")

    try:
        responsive(broken)
    except TypeError as exc:
        assert "real application error" in str(exc)
    else:
        raise AssertionError("Renderer errors must not be swallowed")


def test_mandel_against_independent_lstsq():
    x = np.repeat(np.arange(1.0, 6.0), 3)
    noise = np.tile([-0.12, 0.03, 0.09], 5)
    y = 2 + 3 * x + 0.2 * x * x + noise
    got, reason = mandel_test(x, y)
    assert not reason
    # A large signal offset must not discard an otherwise estimable residual variance.
    assert mandel_test(x, y + 1e9)[0] is not None
    np.testing.assert_allclose(mandel_test(x, y * 1e-10)[0], got, rtol=1e-9)

    def ss(degree):
        X = np.vander(x, degree + 1, increasing=True)
        return np.sum((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]) ** 2)

    expected = (ss(1) - ss(2)) / (ss(2) / (len(x) - 3))
    np.testing.assert_allclose(got, (expected, f.sf(expected, 1, len(x) - 3)), rtol=1e-9)
    assert mandel_test([1, 1, 1, 2, 2, 2], [10, 11, 9, 20, 21, 19])[0] is None
    assert mandel_test([1, 2, 3], [2, 4, 6])[0] is None
    assert mandel_test(x, 3 * x + 2)[0] is None


def test_two_level_calibration_page_keeps_results():
    app = AppTest.from_string("""
import pandas as pd
from jilfema.modules.calibration import calibration
calibration(pd.DataFrame({'Concentration':[1.,1.,1.,2.,2.,2.],
                          'Response':[10.,10.1,9.9,20.,20.1,19.9]}))
""").run(timeout=60)
    assert not app.exception, app.exception
    assert any("three distinct" in item.value for item in app.info)
    assert len(app.metric) == 5
    assert any("Back-calculated" in list(item.value.columns) for item in app.dataframe)


def test_actual_responsive_commands_and_html_preview():
    app = AppTest.from_string("""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from jilfema.streamlit_compat import responsive, html_frame
from jilfema import i18n
i18n.install()
responsive(st.button, "Full width", key="full")
responsive(st.dataframe, pd.DataFrame({'x':[1,2]}))
responsive(st.image, np.zeros((8,8,3),dtype=np.uint8))
responsive(st.download_button, "CSV", "x\\n1", "example.csv")
with responsive(st.popover, "Options"):
    st.write("Controls")
responsive(st.plotly_chart, go.Figure(go.Scatter(x=[1,2],y=[3,4])), stretch=False)
html_frame("<html><body><p>Report preview</p></body></html>", height=300)
""").run(timeout=60)
    assert not app.exception, app.exception
    assert len(app.dataframe) == 1


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(function):
            function()
            print("passed:", name)
