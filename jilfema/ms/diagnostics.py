# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Small, local-only selected-peak evidence exports; never include vendor raw files."""
import datetime as dt
import io
import json
import re
import zipfile
import numpy as np
import pandas as pd


def clean(value):
    if isinstance(value,dict):return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    if isinstance(value,np.generic):value=value.item()
    if value is None or value is pd.NA:return None
    if isinstance(value,float) and not np.isfinite(value):return None
    return value if isinstance(value,(str,int,float,bool)) else str(value)


def peak_zip(traces,compound,injection,processed,requested,result,settings):
    from jilfema import __version__
    output=io.BytesIO();count=0
    with zipfile.ZipFile(output,'w',zipfile.ZIP_DEFLATED) as z:
        for (name,kind),(times,values) in traces.items():
            if name!=compound or not re.fullmatch(r'quant|mz|qual\d*',kind):continue
            t,y=np.asarray(times,float),np.asarray(values,float)
            if t.ndim!=1 or y.ndim!=1 or t.shape!=y.shape:raise ValueError('Diagnostic traces must have matching time and value arrays.')
            frame=pd.DataFrame({'RT (min)':t,'Observed m/z' if kind=='mz' else 'Intensity':y})
            z.writestr(kind+'.csv',frame.to_csv(index=False));count+=1
        if not count:raise ValueError('No extracted traces are available for this compound.')
        doc={'Format':'JILFEMA selected peak diagnostics 1','JILFEMA':__version__,
             'Created (UTC)':dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'),
             'Compound':compound,'Injection':injection,'Processed method':processed,'Requested method':requested,
             'Result':result,'Settings':settings,'Units':{'Time':'min','Batch area':'intensity × s'},
             'Scope':'Extracted traces only; no vendor raw file. Excluded ions cannot be recovered from these traces.'}
        z.writestr('metadata.json',json.dumps(clean(doc),indent=2,ensure_ascii=False,allow_nan=False))
        z.writestr('README.txt','Selected injection and compound only. quant/qual CSV files contain original extracted intensities versus RT in minutes; mz.csv, if available, contains the observed mass trace. Metadata includes processed and requested method settings separately. No raw data files are included. Compare these results with your vendor export using the same mass window, scan/function selection, RT boundaries, baseline and area units. Creating this ZIP makes no network request.\n')
    return output.getvalue()
