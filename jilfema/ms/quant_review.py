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
        if bool(x.get('Full-run RT fallback',False)) != bool(y.get('Full-run RT fallback',False)):
            changes.append((name,'Full-run RT fallback','Re-extract'))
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
            for field in ('Area','Raw response','Response','Calculated','Concentration','Concentration units','Dilution factor',
                          'Nominal','RT','Start','End','Points','Flags','Confirm','IS used','IS response',
                          'Integration baseline','Integration requested','Integration used','Integration status'):
                row[field]=r.get(field,np.nan) if valid else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def source_signatures(sources):
    """File metadata only (no scan re-reading); in-memory runs use their object identity."""
    import hashlib
    import os
    entries=list(sources.items()) if isinstance(sources,dict) else [(os.path.basename(str(p).rstrip('/\\')),p) for p in sources]
    names=[str(n).casefold() for n,_ in entries]
    if len(names)!=len(set(names)):raise ValueError('Duplicate injection filenames are ambiguous. Use unique filenames or process the folders separately.')
    result={}
    for name,source in entries:
        if isinstance(source,(str,os.PathLike)):
            path=os.path.normcase(os.path.abspath(os.fspath(source)))
            items=[]
            try:
                if os.path.isdir(path):
                    def onerror(error):raise error
                    for folder,dirs,files in os.walk(path,onerror=onerror):
                        for file in sorted(files):
                            full=os.path.join(folder,file);stat=os.stat(full)
                            items.append((os.path.relpath(full,path),stat.st_size,stat.st_mtime_ns))
                    items.sort()
                else:
                    stat=os.stat(path);items=[('',stat.st_size,stat.st_mtime_ns)]
                fingerprint=hashlib.sha256(repr(items).encode()).hexdigest()
                result[str(name)]=['file',path,fingerprint]
            except OSError as exc:result[str(name)]=['unavailable',path,str(exc)]
        else:
            result[str(name)]=['memory',id(source),len(getattr(source,'spectra',[])),len(getattr(source,'chromatograms',[]) or [])]
    return result


def portable_signatures(sources):
    """Retain file identity across project saves without storing the local directory."""
    import hashlib
    out = {}
    for name, signature in (sources or {}).items():
        if signature and signature[0] in ("file", "unavailable"):
            kind, path, detail = signature
            location = hashlib.sha256(path.encode("utf-8", "surrogatepass")).hexdigest()
            signature = [kind + "-reference", location, detail if kind == "file" else None]
        out[name] = signature
    return out


def changed_sources(previous,current,cached_files):
    return [name for name in current if name in cached_files and previous.get(name)!=current[name]]


def peak_view_range(rt, row, expected_rt=np.nan, window=.3):
    """Display range only: actual integration bounds plus context, or expected RT if no peak exists."""
    times=np.asarray(rt,float);times=times[np.isfinite(times)]
    if not len(times):return None
    if row is not None and row.get('Found',False) and np.isfinite(row.get('RT',np.nan)):
        center=float(row['RT']);left=row.get('Start',np.nan);right=row.get('End',np.nan)
        left=float(left) if np.isfinite(left) else center
        right=float(right) if np.isfinite(right) else center
        left,right=min(left,center,right),max(left,center,right)
        pad=max(.15,(right-left)*.5)
        lo,hi=left-pad,right+pad
    elif np.isfinite(expected_rt):
        half=max(.15,float(window));lo,hi=expected_rt-half,expected_rt+half
    else:return None
    lo,hi=max(float(times.min()),lo),min(float(times.max()),hi)
    return (lo,hi) if hi>lo else None


def peak_scan_support(rt, y, row):
    """Count original finite signal-bearing scan times, without interpolating a peak shape."""
    rt,y=np.asarray(rt,float),np.asarray(y,float)
    if row is None or not row.get('Found',False):return None
    if not np.isfinite(row.get('Start',np.nan)) or not np.isfinite(row.get('End',np.nan)):return None
    keep=np.isfinite(rt)&np.isfinite(y)&(rt>=row['Start'])&(rt<=row['End'])
    return {'Scans':int(len(np.unique(rt[keep]))),'With signal':int(len(np.unique(rt[keep & (y>0)])))}
