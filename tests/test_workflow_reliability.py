"""Regression checks for imported flags, invalid blanks and leakage-free PLS validation."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from sklearn.cross_decomposition import PLSRegression
from jilfema.calibkit import tidy, calibrate
from jilfema.chemometrics import Preprocess, fit_pls, validation_splits


def test_imported_flags_and_invalid_blanks():
    t = tidy(pd.DataFrame({'Use':['False', 'true', '0', 'yes'], 'Subtract blank':['no', '1', 'false', 'True']}))
    assert t.Use.tolist() == [False, True, False, True]
    assert t['Subtract blank'].tolist() == [False, True, False, True]
    try:
        tidy(pd.DataFrame({'Use':['maybe']}))
    except ValueError:
        pass
    else:
        raise AssertionError('Ambiguous boolean accepted')
    table = pd.DataFrame({'Type':['Standard']*3+['Blank','Sample'], 'Known':[1,2,3,np.nan,np.nan],
                          'Signal':[10,20,30,np.nan,15]})
    for mode in ['From the calculated amount of the samples', 'From the signal of every reading (standards too)']:
        try:
            calibrate(table, blank_on=True, blank_mode=mode)
        except ValueError:
            pass
        else:
            raise AssertionError('Missing blank silently accepted')
    table.loc[3, 'Signal'] = 2
    _, result = calibrate(table, blank_on=True)
    assert np.isclose(result.iloc[-1]['Result'], 1.3)


def test_pls_matches_manual_training_only_validation():
    rng = np.random.default_rng(4)
    X = rng.lognormal(size=(18, 4))
    y = 3*X[:,0] - X[:,1] + rng.normal(size=18)
    groups = np.repeat(np.arange(6), 3)
    for how in ['Autoscale (unit variance)', 'Pareto', 'Mean-centre only', 'None']:
        model, fitted, cv = fit_pls(X, y, 2, how, True, groups)
        manual = np.zeros(len(y))
        for train, test in validation_splits(X, groups):
            assert not set(groups[train]) & set(groups[test])
            prep = Preprocess(how, True).fit(X[train])
            pls = PLSRegression(n_components=2, scale=False).fit(prep.transform(X[train]), y[train])
            manual[test] = pls.predict(prep.transform(X[test])).ravel()
        assert np.allclose(cv, manual)
        assert np.allclose(model.predict(X).ravel(), fitted)
    try:
        fit_pls(X[:4], y[:4], 4)
    except ValueError:
        pass
    else:
        raise AssertionError('Too many components accepted')
    try:
        Preprocess(log=True).fit([[0,1],[1,2]])
    except ValueError:
        pass
    else:
        raise AssertionError('Nonpositive log input accepted')


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('passed:', name)
