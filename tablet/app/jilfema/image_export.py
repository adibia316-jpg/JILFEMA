# Developed by Adibia .U. Nathan.
"""Shared raster resolution, physical sizing and file metadata. No extra dependencies."""
import io
import math

CSS_DPI = 96
MAX_PIXELS = 80_000_000


def geometry(w_cm, h_cm, dpi):
    """CSS dimensions for rendering, and exact rounded output pixel dimensions."""
    w_cm, h_cm, dpi = float(w_cm), float(h_cm), float(dpi)
    if not all(math.isfinite(v) and v > 0 for v in (w_cm, h_cm, dpi)):
        raise ValueError("Image size and DPI must be finite and positive.")
    w, h = round(w_cm / 2.54 * dpi), round(h_cm / 2.54 * dpi)
    check_pixels(w, h)
    return w * CSS_DPI / dpi, h * CSS_DPI / dpi, w, h


def check_pixels(w, h):
    if w < 1 or h < 1 or w > 32768 or h > 32768 or w * h > MAX_PIXELS:
        raise ValueError("Image exceeds the 80 megapixel / 32768-pixel-side limit. Reduce the physical size or use SVG/PDF; DPI is never silently reduced.")


def raster_bytes(data, dpi, fmt="PNG", expected=None):
    """Encode pixels with print-resolution metadata; JPEG/WebP are encoded once from PNG."""
    from PIL import Image
    fmt = fmt.upper().replace("JPG", "JPEG")
    if fmt not in ("PNG", "JPEG", "WEBP"):
        raise ValueError("Choose PNG, JPEG or WebP for a raster image.")
    with Image.open(io.BytesIO(data)) as original:
        check_pixels(*original.size)
        image = original.copy()
    if expected and image.size != expected:
        # Browser canvases can truncate one fractional CSS pixel after scaling.
        if max(abs(a-b) for a,b in zip(image.size, expected)) > 1:
            raise ValueError("The image renderer returned an unexpected pixel size; export was stopped.")
        image = image.resize(expected, Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    options = {"dpi": (float(dpi), float(dpi))}
    if fmt in ("JPEG", "WEBP"):
        if fmt == "JPEG" and image.mode in ("RGBA", "LA"):
            background = Image.new("RGB", image.size, "white")
            background.paste(image, mask=image.getchannel("A"))
            image = background
        elif fmt == "JPEG":
            image = image.convert("RGB")
        options["quality"] = 95
        if fmt == "WEBP":
            exif = Image.Exif()
            exif[282], exif[283], exif[296] = float(dpi), float(dpi), 2
            options = {"quality": 95, "exif": exif.tobytes()}
    image.save(buf, format=fmt, **options)
    return buf.getvalue()


def dpi_control(key, default=300, container=None, disabled=False):
    """Custom DPI remains editable; a labelled preset makes 600 DPI easy to find."""
    import streamlit as st
    target = container if container is not None else st
    if target.button("600 DPI", key=key+"_600", disabled=disabled,
                     help="Set the raster export resolution to 600 dots per inch."):
        st.session_state[key] = 600
    return target.number_input("Resolution (DPI)", 72, 1200,
                               int(st.session_state.get(key, default)), 50, key=key, disabled=disabled)


def svg_png(svg, w_cm, h_cm, dpi=600):
    """Rasterise an existing scientific SVG using the same optional chart engine."""
    import base64
    import plotly.graph_objects as go
    from jilfema import gallery
    source = 'data:image/svg+xml;base64,' + base64.b64encode(svg.encode()).decode()
    fig = go.Figure()
    fig.add_layout_image(source=source, xref='paper', yref='paper', x=0, y=1,
                         sizex=1, sizey=1, sizing='stretch', layer='above')
    fig.update_layout(margin=dict(l=0, r=0, t=0, b=0), paper_bgcolor='white',
                      xaxis=dict(visible=False, range=[0, 1]), yaxis=dict(visible=False, range=[0, 1]))
    return gallery.export(fig, 'PNG', w_cm, h_cm, dpi)[0]
