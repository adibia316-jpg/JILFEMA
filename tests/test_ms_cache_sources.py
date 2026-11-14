"""Prevent cached peak areas from being reused for changed or inactive injections."""
import sys,tempfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q
from jilfema.ms.quant_review import source_signatures,changed_sources


def test_file_origin_changes_and_vendor_folder_changes():
    with tempfile.TemporaryDirectory() as folder:
        a=Path(folder)/'a';b=Path(folder)/'b';a.mkdir();b.mkdir()
        one=a/'same.mzML';two=b/'same.mzML';one.write_text('synthetic');two.write_text('synthetic')
        old=source_signatures([one]);new=source_signatures([two])
        assert changed_sources(old,new,{'same.mzML'})==['same.mzML']
        one.write_text('changed synthetic length')
        assert changed_sources(old,source_signatures([one]),{'same.mzML'})
        raw=a/'Waters.raw';raw.mkdir();dat=raw/'_FUNC001.DAT';dat.write_bytes(b'fixture')
        old=source_signatures([raw]);dat.write_bytes(b'longer fixture')
        assert changed_sources(old,source_signatures([raw]),{'Waters.raw'})
        try:Q.extract_many([str(one),str(two)],pd.DataFrame())
        except ValueError as exc:assert 'Duplicate' in str(exc)
        else:raise AssertionError('duplicate filenames overwrite traces')


def test_inactive_files_do_not_contribute_peak_rows():
    from jilfema.modules import quant_page as P
    m=Q.prepare_method(pd.DataFrame({'Compound':['A'],'m/z':[200.],'RT (min)':[1.]}))
    x={f:{('A','quant'):(np.array([.9,1.,1.1]),np.array([0.,10.,0.]))} for f in ['current','removed']}
    state={'qb_xics':x}
    with patch.object(P,'S',state):
        sample=pd.DataFrame({'File':['current','removed'],'Type':['Sample']*2})
        assert set(P._peak_table(m,sample,1,0).File)=={'current','removed'}
        assert set(P._peak_table(m,sample.iloc[:1],1,0).File)=={'current'}


def test_memory_source_replacement_is_detected():
    from jilfema.ms.io import Run
    first=Run('A',[], 'fixture');second=Run('A',[], 'fixture')
    old=source_signatures({'A':first});new=source_signatures({'A':second})
    assert changed_sources(old,new,{'A'})==['A']
    assert not changed_sources(old,new,{'not cached'})


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):fn();print('passed:',name,flush=True)
