"""Independent response-ratio/blank arithmetic and unusable-measurement guards."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.ms import quant as Q


def batch():
    method=Q.prepare_method(pd.DataFrame({'Compound':['A','IS'],'m/z':[200.,250.],
        'Internal standard':['IS',''],'Is internal standard':[False,True]}))
    files=['Std1','Std2','Blank','Sample']
    samples=pd.DataFrame({'File':files,'Sample name':files,'Type':['Standard','Standard','Blank','Sample'],
        'Level':['1','2','',''],'Dilution factor':[1.,1.,1.,2.]})
    rows=[]
    for f,area,standard in zip(files,[10.,20.,1.,1.5],[10.,10.,10.,1.]):
        for c,v in [('A',area),('IS',standard)]:
            rows.append({'File':f,'Compound':c,'Found':True,'Area':v,'Height':v,'RT':1.,'S/N':20.,
                'Start':.9,'End':1.1,'Points':11,'Signal scans':11,'Trace points':101,'Points in RT window':21})
    return method,samples,pd.DataFrame(rows)


def results(m,s,p,**kw):
    return Q.quantify(p,s,m,weight='None',**kw)[1].set_index(['File','Compound'])


def test_is_low_signal_flag_reaches_affected_analyte():
    m,s,p=batch();r=results(m,s,p)
    # Standards have response ratios 1 and 2 at concentrations 1 and 2.
    # Sample ratio is 1.5/1 = 1.5; its low IS must be visible despite an in-range result.
    assert np.isclose(r.at[('Sample','A'),'Calculated'],1.5)
    assert np.isclose(r.at[('Sample','A'),'Concentration'],3.)
    assert 'IS < 50 % of standards (IS)' in r.at[('Sample','A'),'Flags']


def test_blank_arithmetic_preserves_raw_and_applies_dilution_last():
    m,s,p=batch();r=results(m,s,p,blank={'on':True})
    sample=r.loc[('Sample','A')]
    assert np.isclose(sample['Before blank'],1.5)
    assert np.isclose(sample['Blank subtracted'],.1)
    assert np.isclose(sample['Calculated'],1.4) and np.isclose(sample['Concentration'],2.8)
    assert sample['Blank correction status'].startswith('Applied:')
    assert np.isclose(r.at[('Std1','A'),'Calculated'],1.)


def test_missing_or_unusable_blank_never_becomes_zero_correction():
    for state in ['absent','missing injection','missing trace','missing IS','low IS','outside RT','sparse peak']:
        m,s,p=batch()
        if state=='absent':
            s=s[s.File!='Blank'];p=p[p.File!='Blank']
        elif state=='missing injection':
            p=p[p.File!='Blank']
        elif state=='outside RT':
            p['RT outside expected']=False
            p.loc[(p.File=='Blank')&(p.Compound=='A'),'RT outside expected']=True
        elif state=='sparse peak':
            p.loc[(p.File=='Blank')&(p.Compound=='A'),'Signal scans']=2
        elif state=='missing trace':
            mask=(p.File=='Blank')&(p.Compound=='A')
            p.loc[mask,['Found','Trace points','Points in RT window']]=[False,0,0]
        else:
            mask=(p.File=='Blank')&(p.Compound=='IS')
            p.loc[mask,'Area']=0. if state=='missing IS' else 1.
            if state=='missing IS':p.loc[mask,'Found']=False
        r=results(m,s,p,blank={'on':True});sample=r.loc[('Sample','A')]
        assert np.isclose(sample['Before blank'],1.5),state
        assert np.isnan(sample['Concentration']) and np.isnan(sample['Blank subtracted']),state
        assert 'blank correction unavailable' in sample['Flags'],state
        assert 'no usable calibration' not in sample['Flags'],state
        assert sample['Blank correction status'].startswith('Unavailable:'),state
        if state=='low IS':
            relaxed=results(m,s,p,blank={'on':True},is_min=5.)
            assert relaxed.at[('Sample','A'),'Blank correction status'].startswith('Applied:')
    m,s,p=batch();s.loc[s.Type=='Standard','Level']=''
    sample=results(m,s,p,blank={'on':True}).loc[('Sample','A')]
    assert 'no usable calibration' in sample['Flags'] and 'blank correction unavailable' in sample['Flags']


def test_acquired_nondetection_can_use_explicit_zero_assumption():
    m,s,p=batch();mask=(p.File=='Blank')&(p.Compound=='A')
    p.loc[mask,'Found']=False;p.loc[mask,'Area']=0.
    r=results(m,s,p,blank={'on':True});sample=r.loc[('Sample','A')]
    assert sample['Blank subtracted']==0 and np.isclose(sample['Concentration'],3.)
    assert sample['Blank correction status'].startswith('Applied:')


def test_bad_blank_must_be_reviewed_even_when_another_is_usable():
    m,s,p=batch()
    s=pd.concat([s,s[s.File=='Blank'].assign(File='Blank2',**{'Sample name':'Blank2'})],ignore_index=True)
    extra=p[p.File=='Blank'].copy();extra['File']='Blank2'
    extra.loc[extra.Compound=='IS','Area']=0.;extra.loc[extra.Compound=='IS','Found']=False
    p=pd.concat([p,extra],ignore_index=True)
    r=results(m,s,p,blank={'on':True})
    assert '1 of 2 blanks unusable' in r.at[('Sample','A'),'Blank correction status']
    assert np.isnan(r.at[('Sample','A'),'Concentration'])
    r=results(m,s,p,blank={'on':True,'skip_files':{'Sample'}})
    assert np.isclose(r.at[('Sample','A'),'Concentration'],3.)


def test_result_matrix_preserves_replicates_and_unavailable_measurements():
    frame=pd.DataFrame({'File':['f1','f2','f3'],'Sample name':['Repeated','Repeated','Unavailable'],
        'Compound':['A','A','B'],'Type':['Sample']*3,'Concentration':[1.,2.,np.nan]})
    matrix=Q.matrix(frame)
    assert matrix.loc[('Repeated','f1'),'A']==1
    assert matrix.loc[('Repeated','f2'),'A']==2
    assert ('Unavailable','f3') in matrix.index and 'B' in matrix.columns
    assert np.isnan(matrix.loc[('Unavailable','f3'),'B'])
    one=Q.matrix(frame.assign(**{'Sample name':['First','Second','Third']}))
    assert one.index.name=='Sample name' and list(one.index)==['First','Second','Third']


def test_matrix_view_keeps_missing_rows_and_file_identity():
    from streamlit.testing.v1 import AppTest
    code="""
import numpy as np
import pandas as pd
from jilfema.modules.quant_page import matrix_view
res=pd.DataFrame({'File':['f1','f2','f3'],'Sample name':['Repeated','Repeated','Unavailable'],
    'Compound':['A','A','B'],'Type':['Sample']*3,'Concentration':[1e-8,2.,np.nan],
    'Flags':['','','blank correction unavailable']})
cal=pd.DataFrame({'Compound':['A','B'],'Role':['Analyte','Analyte']})
matrix_view(res,cal)
"""
    at=AppTest.from_string(code,default_timeout=120).run()
    assert not at.exception,at.exception
    shown=at.dataframe[0].value
    assert shown.loc[('Repeated','f1'),'A']==1e-8
    assert shown.loc[('Repeated','f2'),'A']==2.
    assert ('Unavailable','f3') in shown.index
    assert np.isnan(shown.loc[('Unavailable','f3'),'B'])


def test_intentionally_unspiked_blank_can_use_explicit_external_mode():
    m,s,p=batch()
    s['Internal standard']=''
    s.loc[s.File=='Blank','Internal standard']=Q.NO_IS
    mask=(p.File=='Blank')&(p.Compound=='IS')
    p.loc[mask,'Found']=False;p.loc[mask,'Area']=0.
    r=results(m,s,p,blank={'on':True})
    assert r.at[('Blank','A'),'IS used']==''
    assert np.isclose(r.at[('Blank','A'),'Calculated'],.1)
    assert np.isclose(r.at[('Sample','A'),'Concentration'],2.8)
    assert r.at[('Sample','A'),'Blank correction status'].startswith('Applied:')


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name,flush=True)
