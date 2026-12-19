# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Draw the same integration basis used by quantification, without changing results."""
import numpy as np
from . import quant as Q


def add_integration(fig, rt, y, row, baseline=None, model=None):
    if row is None or not row.get('Found'):
        return None
    t, values = np.asarray(rt, float), np.asarray(y, float)
    keep = np.isfinite(t) & np.isfinite(values) & (t >= row.get('Start', np.nan)) & (t <= row.get('End', np.nan))
    t, values = t[keep], values[keep]
    order = np.argsort(t, kind='stable')
    t, values = t[order], values[order]
    if len(t) < 2:
        return None
    baseline = baseline or row.get('Integration baseline', Q.BASELINES[0])
    model = model or row.get('Integration requested', Q.PEAK_MODELS[0])
    profile = Q.integration_profile(t, values, baseline, model)
    base, fitted = profile['baseline'], profile['fitted']
    top = base + (fitted if fitted is not None else profile['net'])
    fig.add_scatter(x=np.r_[t, t[::-1]], y=np.r_[top, base[::-1]], fill='toself',
                    fillcolor='rgba(255,255,255,0.8)', line=dict(color='#222', width=0.7),
                    name='Integrated region', hoverinfo='skip')
    fig.add_scatter(x=t, y=base, mode='lines', name='Integration baseline',
                    line=dict(color='#555', width=1, dash='dash'))
    if fitted is not None:
        fig.add_scatter(x=t, y=top, mode='lines', name='Accepted peak fit',
                        line=dict(color='#1f6f8b', width=1.5))
    profile['label'] = baseline + ' · ' + profile['used'] + ' · ' + profile['status']
    return profile
