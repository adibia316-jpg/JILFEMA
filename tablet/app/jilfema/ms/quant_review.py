"""Decide which method edits can safely reuse the extracted traces."""
import numpy as np
import pandas as pd
from .quant import polarity_policy


def method_changes(used, current):
    a, b = used.set_index('Compound'), current.set_index('Compound')
    changes = []
    for name in sorted(set(a.index) ^ set(b.index)):
        changes.append((name, 'Compound list', 'Re-extract'))
    for name in a.index.intersection(b.index):
        x, y = a.loc[name], b.loc[name]
        for field in ('m/z','Tolerance (ppm)','Tolerance (Da)','Qualifier m/z','MS level','Function',
                      'Precursor m/z','Q1 (MRM/SIR)','Q3 (MRM)','Qualifier Q3 (MRM)'):
            old, new = x.get(field,np.nan), y.get(field,np.nan)
            if not (pd.isna(old) and pd.isna(new)) and old != new:
                changes.append((name,field,'Re-extract'))
        if str(x.get('More qualifier m/z','') or '') != str(y.get('More qualifier m/z','') or ''):
            changes.append((name,'More qualifier m/z','Re-extract'))
        if 'Polarity' not in used or polarity_policy(x) != polarity_policy(y):
            changes.append((name,'Polarity policy','Re-extract'))
        old_rt,new_rt=x.get('RT (min)',np.nan),y.get('RT (min)',np.nan)
        if pd.notna(old_rt) and (pd.isna(new_rt) or
                new_rt-y['RT window (min)'] < old_rt-x['RT window (min)']-.5 or
                new_rt+y['RT window (min)'] > old_rt+x['RT window (min)']+.5):
            changes.append((name,'RT outside cached window','Re-extract'))
    return pd.DataFrame(changes,columns=['Compound','Changed setting','Action'])


def batch_overview(samples, method, results, traces, errors=None, stale=False):
    """One row per planned injection and target; absent measurements stay missing."""
    errors=errors or {}
    indexed={(r['File'],r['Compound']):r for _,r in results.iterrows()}
    rows=[]
    for _,sample in samples.iterrows():
        if sample.get('Type')=='Skip':continue
        name=sample['File']
        for compound in method['Compound']:
            r=indexed.get((name,compound))
            trace=traces.get(name,{}).get((compound,'quant'))
            state=('File error' if name in errors else 'Not processed' if name not in traces else
                   'Re-extraction needed' if stale else 'No extracted trace' if trace is None or not len(trace[0]) else
                   'Not processed' if r is None else 'Not found' if not r.get('Found',False) else
                   'Needs review' if str(r.get('Flags','')).strip() else 'Detected')
            valid=state in ('Detected','Needs review','Not found') and r is not None
            row={'File':name,'Compound':compound,'Type':sample.get('Type',''), 'Review status':state,
                 'Detail':errors.get(name,'') if state=='File error' else r.get('Detection status','') if valid else ''}
            for field in ('Area','Raw response','Calculated','RT','Points','Flags'):
                row[field]=r.get(field,np.nan) if valid else np.nan
            rows.append(row)
    return pd.DataFrame(rows)
