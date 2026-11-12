"""Da and ppm target windows preserve existing ppm methods and match explicit bounds."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q
from jilfema.ms.io import Spectrum,Run


def method(**extra):
    d={'Compound':['diclo'],'m/z':[296.0240],'RT (min)':[1.], 'Function':[1.], 'Qualifier m/z':[150.]}
    d.update({k:[v] for k,v in extra.items()})
    return Q.prepare_method(pd.DataFrame(d))


def test_da_ppm_equivalence_and_existing_ppm_default():
    for width in (.1,.09,.05):
        m=method(**{'Tolerance (Da)':width})
        assert np.isclose(m['Tolerance (ppm)'].iloc[0],width/296.0240*1e6)
        wins=Q._windows(m)
        assert all(np.isclose(w[3],width) for w in wins)
    for ppm in (5.,10.,20.):
        m=method(**{'Tolerance (ppm)':ppm})
        wins=Q._windows(m)
        assert np.isclose(wins[0][3],296.0240*ppm*1e-6)
        assert np.isclose(wins[1][3],150.*ppm*1e-6)
    assert np.isclose(Q._windows(method())[0][3],296.0240*5e-6)


def test_explicit_da_windows_and_equivalent_ppm_extract_same_quantifier():
    target=296.0240
    masses=np.array([target-.11,target-.075,target,target+.075,target+.11])
    run=Run('synthetic',[Spectrum(mz=masses,intensity=np.array([10.,20.,30.,40.,50.]),
                                  rt=1.,ms_level=1,function=1)],'synthetic')
    narrow=Q.extract(run,method(**{'Tolerance (ppm)':5.}))[('diclo','quant')][1]
    assert narrow[0]==30.
    for da,expected in [(.1,90.),(.09,90.),(.05,30.)]:
        dm=method(**{'Tolerance (Da)':da,'Tolerance (ppm)':5.})
        pm=method(**{'Tolerance (ppm)':da/target*1e6})
        a=Q.extract(run,dm)[('diclo','quant')][1]
        b=Q.extract(run,pm)[('diclo','quant')][1]
        assert a[0]==expected and b[0]==expected
    # Clearing Da restores the stored ppm setting in the raw compound list.
    raw=pd.DataFrame({'Compound':['diclo'],'m/z':[target],'Tolerance (ppm)':[10.], 'Tolerance (Da)':[.1]})
    assert np.isclose(Q.prepare_method(raw)['Tolerance (ppm)'].iloc[0],.1/target*1e6)
    raw['Tolerance (Da)']=np.nan
    assert np.isclose(Q.prepare_method(raw)['Tolerance (ppm)'].iloc[0],10.)


def test_invalid_da_is_rejected_and_window_changes_need_reextraction():
    from jilfema.modules.quant_page import _needs_reprocess
    for value in (0.,-1.,np.inf,'bad'):
        try:method(**{'Tolerance (Da)':value})
        except ValueError:pass
        else:raise AssertionError(value)
    old=method();new=method(**{'Tolerance (Da)':.05})
    assert not _needs_reprocess(old.drop(columns=['Tolerance (Da)']),old)
    assert _needs_reprocess(old,new)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name)
