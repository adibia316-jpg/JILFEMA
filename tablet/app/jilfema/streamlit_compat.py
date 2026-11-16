# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Small, feature-detected bridges for desktop Streamlit and older tablet runtimes."""

import inspect

import streamlit as st


def responsive(command, *args, stretch=True, **kwargs):
    """Prefer modern width, retaining legacy sizing only on older runtimes.

    Older dataframes already have an integer-only width parameter. Detect string
    sizing explicitly rather than checking only the parameter name.
    Inspect before calling: retrying after TypeError can hide an application error
    or register a widget twice. Bound column/container methods are supported.
    """
    parameters = inspect.signature(command).parameters
    width = parameters.get("width")
    modern_width = width is not None and (
        width.default in ("stretch", "content") or "stretch" in str(width.annotation)
    )
    if modern_width:
        kwargs["width"] = "stretch" if stretch else "content"
    elif "use_container_width" in parameters:
        kwargs["use_container_width"] = stretch
    return command(*args, **kwargs)


def html_frame(html, *, height=800, scrolling=True):
    """Render an isolated HTML preview, using the old component only on tablets.

    st.iframe accepts raw HTML. Its browser viewport scrolls naturally; the old
    component requires an explicit scrolling flag. Never fall back on an error
    inside the modern renderer.
    """
    iframe = getattr(st, "iframe", None)
    if callable(iframe):
        return iframe(html, height=height)
    from streamlit.components.v1 import html as legacy_html

    return legacy_html(html, height=height, scrolling=scrolling)
