"""Clipboard formula counts and locale decimal inputs must retain chemical meaning."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import chem,quant as Q


def test_subscript_counts_and_unicode_whitespace():
    expected={'C':15,'H':12,'N':2,'O':1}
    for formula in ['C15H12N2O','C₁₅H₁₂N₂O',' C₁₅\u00a0H₁₂N₂O ','C15H12N2O\n']:
        assert chem.parse_formula(formula)==expected
    assert chem.parse_formula('Ca(OH)₂')=={'Ca':1,'O':2,'H':2}
    for unsupported in ['¹³C6H12O6','C15H12N2O⁺','C₁₅H₁₂N₂O!']:
        try:chem.parse_formula(unsupported)
        except ValueError:pass
        else:raise AssertionError('Unsupported isotope/charge notation was silently rewritten')


def method(mz=''):
    return pd.DataFrame({'Compound':['Carbamazepine'],'Formula':['C₁₅H₁₂N₂O'], 'Adduct':['[M+H]+'],
                         'm/z':[mz], 'RT (min)':['6,1'], 'RT window (min)':['0,5'],
                         'Tolerance (Da)':['0,05'], 'Function':['1'], 'MS level':['1']})


def test_exact_mass_from_formula_and_decimal_comma_fields():
    m=Q.prepare_method(method())
    assert np.isclose(m['m/z'].iloc[0],237.102239466,rtol=0,atol=1e-8)
    assert m['RT (min)'].iloc[0]==6.1 and m['RT window (min)'].iloc[0]==.5
    assert m['Tolerance (Da)'].iloc[0]==.05 and m.Function.iloc[0]==1
    assert Q.prepare_method(method('237,1022'))['m/z'].iloc[0]==237.1022
    assert Q.prepare_method(method('237.1022'))['m/z'].iloc[0]==237.1022
    no_adduct=method();no_adduct['Adduct']=None
    assert Q.prepare_method(no_adduct).Adduct.iloc[0]=='[M+H]+'
    copied_adduct=method();copied_adduct['Adduct']='[M+H]⁺'
    assert Q.prepare_method(copied_adduct).Adduct.iloc[0]=='[M+H]+'
    # An explicitly supplied, rounded m/z stays explicit; it is not silently replaced by a formula mass.
    assert Q.prepare_method(method('237,1'))['m/z'].iloc[0]==237.1
    assert np.isclose(Q.target_mz({'Formula':'C₁₅H₁₂N₂O','Adduct':None}),237.102239466,atol=1e-8)


def test_invalid_explicit_numbers_are_not_replaced_with_defaults():
    for field,value in [('m/z','237,10.22'),('RT (min)','six'),('Tolerance (Da)','0,0,5'),
                        ('Tolerance (ppm)','5 ppm'),('m/z',np.inf)]:
        raw=method();raw[field]=value
        try:Q.prepare_method(raw)
        except ValueError as error:assert field in str(error)
        else:raise AssertionError((field,value))


def test_compound_editor_accepts_clipboard_formula_without_error():
    from streamlit.testing.v1 import AppTest
    source='''
import pandas as pd
import streamlit as st
from jilfema.modules import quant_page as P
from jilfema.ms import quant as Q
if 'qb_method' not in st.session_state:
 st.session_state['qb_method']=pd.DataFrame({'Compound':['Carbamazepine'],'Formula':['C₁₅H₁₂N₂O'],
 'Adduct':['[M+H]+'],'m/z':[''],'RT window (min)':['0,5'],'Tolerance (Da)':['0,05'],
 'Is internal standard':[False]})
P.S=st.session_state
method=P._method_box()
if method is not None:
 st.write('Accepted exact mass: '+str(method['m/z'].iloc[0]))
'''
    at=AppTest.from_string(source,default_timeout=40).run()
    assert not at.exception and not at.error,str(at.exception)
    assert any('237.1022' in t.value for t in at.markdown)
    raw=at.session_state['qb_method'].copy();raw['m/z']='237,1'
    at.session_state['qb_method']=raw;at.session_state['qb_method_ver']=1
    at.run()
    assert not at.exception and not at.error
    assert any('Formula/adduct cross-check' in w.value for w in at.warning)
    assert any('Expected RT is blank' in w.value for w in at.warning)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name,flush=True)
