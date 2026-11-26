"""Independent references and invalid-input regressions from the cross-section review."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from jilfema import power as P, uncertainty as U, calibration_stats as C, doe_model as D
from jilfema.ms import transform as T


def rejects(fn, text=''):
    try:
        fn()
    except ValueError as exc:
        assert text in str(exc), str(exc)
    else:
        raise AssertionError('Invalid input accepted')


def test_two_sided_correlation_power_and_minimum_sample_size():
    assert np.isclose(P.correlation(0,n=20),.05)
    for r in (.03,.3,.8,-.3):
        n=20
        delta=np.arctanh(abs(r))*np.sqrt(n-3)
        critical=stats.norm.ppf(.975)
        expected=stats.norm.cdf(-critical-delta)+1-stats.norm.cdf(critical-delta)
        assert np.isclose(P.correlation(r,n=n),expected,rtol=1e-12)
        count=P.correlation(r,power=.8)
        assert P.correlation(r,n=count)>=.8-1e-12
        if count>4: assert P.correlation(r,n=count-1)<.8
    rejects(lambda:P.correlation(0,power=.8),'nonzero')
    rejects(lambda:P.correlation(.3,n=3),'three')


def test_decreasing_calibration_has_positive_limits():
    x=np.arange(1.,7.)
    noise=np.array([.1,-.1,.2,-.2,.1,-.1])
    y=10-2*x+noise
    predicted=10-2*x
    actual=C.diagnostics(x,y,predicted,np.ones(len(x)),2,-2)
    expected_sd=np.sqrt(np.sum(noise**2)/(len(x)-2))
    assert np.isclose(actual['LOD'],3.3*expected_sd/2)
    assert np.isclose(actual['LOQ'],10*expected_sd/2)
    mirrored=C.diagnostics(x,-y,-predicted,np.ones(len(x)),2,2)
    assert np.isclose(actual['LOD'],mirrored['LOD'])


def inputs(u=1.,dof=np.inf,kind='Standard uncertainty u'):
    return pd.DataFrame([{'Name':'a','Value':10.,'Uncertainty':u,'Type':kind,'k':2.,'DoF':dof}])


def test_uncertainty_rejects_invalid_variance_and_handles_zero():
    rejects(lambda:U.budget('2*a',inputs(-1)),'nonnegative')
    rejects(lambda:U.budget('2*a',inputs(dof=0)),'Degrees')
    rejects(lambda:U.monte_carlo('2*a',inputs(dof=2),n=100),'more than 2')
    rejects(lambda:U.monte_carlo('log(a)',inputs(u=100),n=1000),'nonfinite')
    result,table=U.budget('2*a',inputs(0,dof=4))
    assert result['u_c']==0 and np.isinf(result['nu_eff']) and result['U']==0
    result,table=U.budget('42',pd.DataFrame())
    assert result['y']==42 and result['u_c']==0 and table.empty
    result,draws=U.monte_carlo('42',pd.DataFrame(),n=100)
    assert result['mean']==42 and result['u']==0 and len(draws)==100
    result,draws=U.monte_carlo('2*a',inputs(0,kind='Triangular ± a (e.g. volumetric glassware)'),n=100)
    assert result['mean']==20 and result['u']==0
    assert U.standard_u(1,'Standard uncertainty u',np.nan)==1


def test_uncertainty_linear_model_matches_analytic_reference():
    data=pd.concat([inputs(1),inputs(2).assign(Name='b',Value=5.)],ignore_index=True)
    result,_=U.budget('a+b',data)
    assert np.isclose(result['u_c'],np.sqrt(5))
    mc,_=U.monte_carlo('a+b',data,n=50000)
    assert abs(mc['mean']-15)<.05
    assert abs(mc['u']-np.sqrt(5))<.03


def test_doe_press_unavailable_for_saturated_fit_and_matches_refits():
    x=np.arange(3.)
    saturated=sm.OLS([1.,3.,8.],np.column_stack([np.ones(3),x,x*x])).fit()
    with warnings.catch_warnings():
        warnings.simplefilter('error',RuntimeWarning)
        assert np.isnan(D.predicted_r2(saturated))
    x=np.arange(8.)
    design=sm.add_constant(x)
    y=1+2*x+np.array([.1,-.1,.3,-.2,.1,0,-.1,.2])
    model=sm.OLS(y,design).fit()
    predictions=[]
    for i in range(len(x)):
        keep=np.arange(len(x))!=i
        predictions.append(float(sm.OLS(y[keep],design[keep]).fit().predict(design[i:i+1])[0]))
    reference=1-np.sum((y-predictions)**2)/np.sum((y-y.mean())**2)
    assert np.isclose(D.predicted_r2(model),reference)


def test_tp_guards_and_known_reaction_mass_changes():
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    for smiles in ['C[N+](C)(C)CCO','CC(=O)[O-]','CCO.Cl','CC[13CH3]','[CH3]']:
        rejects(lambda:T.predict(smiles,generations=1))
    parent='CC(=O)Oc1ccccc1C(=O)O'
    pathway=T.predict(parent,generations=1,scenario='hydrolysis',collapse_isomers=False)
    assert 'C7H6O3' in set(pathway.nodes.Formula)  # aspirin hydrolysis -> salicylic acid
    for _,row in pathway.nodes.iterrows():
        molecule=Chem.MolFromSmiles(row.SMILES)
        assert Chem.GetFormalCharge(molecule)==0
        assert abs(row['Monoisotopic mass']-rdMolDescriptors.CalcExactMolWt(molecule))<1e-6
    assert pathway.nodes['Evidence type'].str.contains('not a confirmed').all()
    assert pathway.nodes['Score interpretation'].str.contains('not a calibrated').all()
    invalid=pd.DataFrame({'SMILES':['C[N+](C)(C)CCO'],'Monoisotopic mass':[104.1075]})
    rejects(lambda:T.annotation_suspects(invalid),'neutral')
    rejects(lambda:T.screen({},invalid,['[M+H]+']),'neutral')


def test_formula_hypotheses_have_unique_ids_and_nonempty_compositions():
    frame=T.predict_formula('C15H12N2O',generations=2)
    assert frame.ID.is_unique and frame.Formula.nunique()==len(frame)
    assert frame['Evidence type'].str.contains('Formula-only').all()
    small=T.predict_formula('H2',generations=1)
    assert small.Formula.str.len().gt(0).all()
    assert small['Monoisotopic mass'].gt(0).all()


def test_mixed_boundary_lrt_and_nonfinite_optimizer_are_handled():
    from unittest.mock import patch
    from jilfema import models as M
    df=pd.DataFrame({'y':[1.,2.,4.,3.,6.,5.], 'x':[0.,1.,2.,3.,4.,5.], 'g':['a']*3+['b']*3})
    null=sm.OLS(df.y,sm.add_constant(df.x)).fit()
    with patch.object(M,'mixed',return_value=(None,{'Log-likelihood':null.llf},None,None)):
        lr,p=M.lr_test_random(df,'y',['x'],'g')
        assert lr==0 and p==1  # the null mixture includes its point mass at zero
    with patch.object(M,'mixed',return_value=(None,{'Log-likelihood':np.inf},None,None)):
        rejects(lambda:M.lr_test_random(df,'y',['x'],'g'),'finite')
    data=M.example_repeated()
    fitted,*_=M.mixed(data,'log_OD',['Day'],'Flask',reml=False)
    class InvalidFit:
        converged=True
        llf=np.inf
        def __getattr__(self,name):return getattr(fitted,name)
    with patch.object(M.smf,'mixedlm') as factory:
        factory.return_value.fit.side_effect=[InvalidFit(),fitted]
        got,info,*_=M.mixed(data,'log_OD',['Day'],'Flask',reml=False)
        assert got is fitted and np.isfinite(info['Log-likelihood'])
        assert factory.return_value.fit.call_count==2
    rejects(lambda:M.mixed(df.assign(g='one'),'y',['x'],'g'),'two independent')


def test_parent_tp_peak_time_is_stable_and_matches_curve():
    from jilfema.modules.kinetics import parent_tp, parent_tp_peak_time
    for k1,k2 in [(0.1,0.1),(0.1,0.10000000000001),(0.2,0.04)]:
        peak=parent_tp_peak_time(k1,k2)
        t=np.array([peak*.99,peak,peak*1.01])
        values=parent_tp(np.r_[t,t],10,k1,k2,.8)[len(t):]
        assert values[1]>=values[0] and values[1]>=values[2]
        if abs(k2-k1)<1e-10:assert np.isclose(peak,1/k1)
    assert np.isinf(parent_tp_peak_time(.1,0))
    assert np.isnan(parent_tp_peak_time(0,.1))


if __name__=='__main__':
    for name,function in list(globals().items()):
        if name.startswith('test_'):
            function()
            print('passed:',name,flush=True)
