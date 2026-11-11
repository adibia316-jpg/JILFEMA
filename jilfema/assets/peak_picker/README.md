# Offline peak picker

The local Plotly.js bundle is copied from the Plotly Python package and retains its upstream MIT license header. The component loads no CDN resources. Rebuild the bundle from `plotly.offline.get_plotlyjs()` when updating the embedded renderer.

Desktop packaging includes this directory. The tablet build uses standard Streamlit single-click selection instead of loading this local component.
