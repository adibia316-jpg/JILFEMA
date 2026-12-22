# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Plain application labels and responsive branding; scientific data are untouched."""

import base64
import re
from pathlib import Path

_ATOM = r"[\U0001f000-\U0001faff\u2600-\u27bf\u23f0-\u23f3\u231a\u231b\u2b05-\u2b07\u2b1b\u2b1c\u2b50\u2b55\u25b6\u25c0\u25a6\u2139][\ufe0e\ufe0f]?"
_ICONS = re.compile(_ATOM + r"(?:\u200d" + _ATOM + r")*")
_ACTIONS = {
    "◀": "Previous",
    "▶": "Next",
    "🔄": "Refresh",
    "↑": "Move up",
    "↓": "Move down",
    "✕": "Close",
    "✖": "Close",
    "❌": "Close",
    "➕": "Add",
    "💾": "Save",
    "🗑": "Delete",
    "⬇": "Download",
    "📥": "Download",
    "🖨": "Print",
    "🔍": "Search",
    "✏": "Edit",
    "↩": "Back",
    "👀": "View",
}


def plain(text, action=False):
    if not isinstance(text, str):
        return text
    short = text.strip().replace("\ufe0f", "")
    if action and short in _ACTIONS:
        return _ACTIONS[short]
    if short in ("✅", "✓", "✔"):
        return "Pass" if not action else "Confirm"
    if short in ("✗", "✘", "❌"):
        return "Fail"
    # Preserve scientific arrows, Greek letters, units, signs and ordinary digits.
    result = re.sub(r"([0-9#*])[\ufe0f]?\u20e3", r"\1", text)
    result = _ICONS.sub("", result)
    result = re.sub(r"[↩↪][\ufe0f]", "", result)
    result = result.replace("\ufe0f", "").strip()
    return result or ("Action" if action else "")


def logo_path():
    return Path(__file__).with_name("assets") / "brand.png"


def header(project_name="Local workspace"):
    import html

    import streamlit as st

    image = base64.b64encode(logo_path().read_bytes()).decode("ascii")
    st.markdown(
        f"""<div class="jilfema-brandbar">
<div class="jilfema-wordmark"><img src="data:image/png;base64,{image}" alt="JILFEMA scientific badge">
<div><div class="jilfema-name">JILFEMA</div><div class="jilfema-tagline">Chemical analysis and statistics</div></div></div>
<div class="jilfema-project-name">{html.escape(str(project_name))}</div></div>""",
        unsafe_allow_html=True,
    )
    st.markdown(CSS, unsafe_allow_html=True)


CSS = """<style>
.jilfema-brandbar {position:fixed;top:0;left:0;right:0;z-index:10000;min-height:84px;padding:12px 28px;
 background:var(--background-color,#fff);color:var(--text-color,#263238);border-bottom:1px solid #d8dddf;
 display:flex;align-items:center;justify-content:space-between;gap:20px;box-sizing:border-box;}
.jilfema-wordmark {display:flex;align-items:center;gap:14px;min-width:0;}
.jilfema-wordmark img {width:56px;height:56px;flex-shrink:0;}
.jilfema-name {font-size:29px;font-weight:650;letter-spacing:.4px;line-height:1.2;}
.jilfema-tagline,.jilfema-project-name {font-size:14px;line-height:1.5;}
.jilfema-project-name {overflow-wrap:anywhere;max-width:35%;}
[data-testid="stHeader"] {background:transparent;height:0!important;pointer-events:none;}
[data-testid="stHeader"] button {pointer-events:auto;}
[data-testid="stToolbar"] {display:flex!important;}
[data-testid="stToolbarActions"],[data-testid="stMainMenu"],[data-testid="stAppDeployButton"],
[data-testid="stDecoration"],[data-testid="stStatusWidget"] {display:none!important;}
[data-testid="stExpandSidebarButton"]::after {content:"Navigation";font-size:12px;}
[data-testid="stExpandSidebarButton"] {width:auto!important;height:32px!important;background:var(--background-color,#fff);}
[data-testid="stSidebarCollapseButton"] [data-testid="stIconMaterial"],
[data-testid="stExpandSidebarButton"] [data-testid="stIconMaterial"] {display:none;}
[data-testid="stSidebarCollapseButton"] {opacity:1!important;visibility:visible!important;}
[data-testid="stMarkdownContainer"] {overflow-wrap:anywhere;}
[data-testid="stMainBlockContainer"],section.main .block-container {padding-top:112px;max-width:1800px;}
[data-testid="stSidebar"] {padding-top:84px;z-index:999;}
[data-testid="stSidebarHeader"] {height:36px;min-height:36px;}
[data-testid="stSidebarCollapseButton"] svg,
[data-testid="stSidebarCollapsedControl"] svg,
[data-testid="stExpandSidebarButton"] svg {display:none;}
[data-testid="stSidebarCollapseButton"] button::after {content:"Hide navigation";font-size:12px;}
[data-testid="stSidebarCollapsedControl"],[data-testid="stExpandSidebarButton"] {position:fixed;top:88px;left:12px;z-index:10001;}
[data-testid="stSidebarCollapsedControl"] button::after,
[data-testid="stExpandSidebarButton"] button::after {content:"Navigation";font-size:12px;}
[data-testid="stTooltipIcon"] svg {display:none;}
[data-testid="stFileUploader"] svg,[data-testid="stFileUploader"] [data-testid="stIconMaterial"] {display:none;}
[data-testid="stSidebar"] [data-testid="stSidebarContent"] {padding-top:0;}
[data-testid="stAlert"] [data-testid="stIconMaterial"],
[data-testid="stFileUploaderDropzone"] svg,[data-testid="stFileUploader"] button svg {display:none;}
[data-testid="stDataFrame"],[data-testid="stDataEditor"],[data-testid="stPlotlyChart"] {max-width:100%;}
.st-key-home_workflows [data-testid="stHorizontalBlock"] {flex-wrap:wrap;}
.st-key-home_workflows [data-testid="stColumn"] {min-width:min(100%,230px);flex:1 1 230px;}
[data-testid="stMain"] [data-testid="stCaptionContainer"],
[data-testid="stMain"] [data-testid="stCaptionContainer"] p,
[data-testid="stMain"] [data-testid="stCaptionContainer"] p span {
 color:var(--text-color,#344955)!important;opacity:.92;
}
[data-testid="stMain"] [data-testid="stVerticalBlockBorderWrapper"] {border-radius:10px;}
[data-testid="stMainBlockContainer"] {padding-left:clamp(16px,3vw,60px);padding-right:clamp(16px,3vw,60px);}
@media(max-width:1100px) {
 [data-testid="stHorizontalBlock"] {flex-wrap:wrap;}
 [data-testid="stHorizontalBlock"]>[data-testid="stColumn"] {min-width:min(100%,170px);}
}
@media(max-width:640px) {
 .jilfema-brandbar {padding:10px 16px;min-height:76px;}
 .jilfema-wordmark {gap:10px;}.jilfema-wordmark img {width:46px;height:46px;}
 .jilfema-name {font-size:25px;}.jilfema-tagline {display:none;}
 .jilfema-project-name {font-size:12px;max-width:38%;overflow:hidden;white-space:nowrap;text-overflow:ellipsis;}
 [data-testid="stMainBlockContainer"],section.main .block-container {padding:96px 16px 32px;}
 [data-testid="stSidebar"] {padding-top:76px;}
 [data-testid="stHorizontalBlock"]>[data-testid="stColumn"] {min-width:100%;}
}
</style>"""
