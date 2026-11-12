"""Independent analytic checks for PMCMRplus-documented many-to-control methods."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from scipy import stats
from jilfema import ecotox as e


def test_dunn_ties_and_direction():
    x = np.repeat([0, 1, 2], 4)
    y = np.array([8, 8, 9, 10, 4, 5, 5, 7, 1, 2, 2, 3])
    # Hand-ranked groups: means 10.5, 6.5, 2.5. Three pairs of ties.
    variance = 13 - 18 / 132
    z = np.array([-4, -8]) / np.sqrt(variance / 2)
    expected = e.holm(stats.norm.cdf(z))
    t, info = e.noec_continuous(x, y, method='Dunn (Holm)')
    np.testing.assert_allclose(t['p (one-sided)'][1:], expected)
    assert t['MDD (%)'].isna().all()
    assert info['p_adjustment'] == 'Holm'
    reverse, _ = e.noec_continuous(x, -y, direction='increase', method='Dunn (Holm)')
    np.testing.assert_allclose(reverse['p (one-sided)'][1:], expected)


def test_welch_unequal_groups():
    groups = [np.array([8, 9, 10]), np.array([1, 4, 7, 8]), np.array([1, 2, 3, 4, 5])]
    x = np.concatenate([np.repeat(i, len(g)) for i, g in enumerate(groups)])
    t, _ = e.noec_continuous(x, np.concatenate(groups), method='Welch (Holm)')
    raw = []
    for g in groups[1:]:
        a, b = g.var(ddof=1)/len(g), groups[0].var(ddof=1)/3
        df = (a+b)**2/(a*a/(len(g)-1)+b*b/2)
        raw.append(stats.t.cdf((g.mean()-9)/np.sqrt(a+b), df))
    np.testing.assert_allclose(t['p (one-sided)'][1:], e.holm(raw))
    assert t['MDD (%)'].isna().all()


def test_input_guards():
    for x, y, method in [([0, 1], [2, 1], 'Dunn (Holm)'),
                          ([0, 0], [2, 3], 'Welch (Holm)'),
                          ([0, 0, 1, 1], [1, 2, 3, np.inf], 'Dunn (Holm)'),
                          ([0, 0, 1, 1], [1, 2, 3, 4], 'typo')]:
        try:
            e.noec_continuous(x, y, method=method)
        except ValueError:
            pass
        else:
            raise AssertionError('Invalid data accepted')


def test_rank_methods_allow_constant_group_responses():
    table, _ = e.noec_continuous([0, 0, 0, 1, 1, 1], [10, 10, 10, 2, 2, 2], method='Dunn (Holm)')
    assert np.isfinite(table['p (one-sided)'].iloc[1])
    assert table['Significant'].iloc[1]


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
            print('passed:', name)
