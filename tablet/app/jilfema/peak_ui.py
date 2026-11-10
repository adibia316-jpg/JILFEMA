"""Offline chromatogram double-click component; standard selection remains available on tablets."""
import json
from pathlib import Path
import numpy as np
import streamlit as st
from jilfema.platform import IS_BROWSER


def valid_pick(event, context, rt_min, rt_max):
    """Reject stale selections from a different file/function or points outside the displayed run."""
    if not isinstance(event, dict) or event.get('context') != context:
        return None
    try:
        rt = float(event['rt'])
        mz = float(event['mz']) if event.get('mz') is not None else None
    except (KeyError, TypeError, ValueError):
        return None
    if not np.isfinite(rt) or not rt_min <= rt <= rt_max:
        return None
    index=event.get('point_index')
    if not isinstance(index,int) or isinstance(index,bool) or index<0:
        index=None
    return {'rt':rt,'mz':mz if mz is not None and np.isfinite(mz) and mz>0 else None,
            'point_index':index,'event_id':event.get('event_id')}


def double_click_chart(fig, key, context, height=430):
    from streamlit.components.v1 import declare_component
    component = declare_component('jilfema_peak_picker', path=str(Path(__file__).parent/'assets'/'peak_picker'))
    return component(figure=json.loads(fig.to_json()), context=context, height=height, key=key, default=None)
