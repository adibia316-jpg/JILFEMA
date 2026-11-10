"""Checks of power and sample-size planning against G*Power and published tables. Run with:
python tests/test_power.py"""

import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import power as P  # noqa: E402

warnings.filterwarnings("ignore")


def test_sample_sizes_equal_gpower():
    # G*Power 3.1 (Faul et al. 2007): α 0.05 two-sided, power 0.80
    assert P.two_groups(0.5, power=0.8) == 64            # independent t-test, d 0.5
    assert P.two_groups(0.5, power=0.8, paired=True) == 34  # paired t-test, dz 0.5
    assert P.anova(0.25, 3, power=0.8) * 3 == 159        # one-way ANOVA, f 0.25, 3 groups
    assert P.proportions(0.5, 0.65, power=0.8) == 170    # arcsine h, 50 % vs 65 %
    assert P.correlation(0.3, power=0.8) == 85            # Fisher z, r 0.3
    assert abs(P.two_groups(0.5, n=64) - 0.80) < 0.01


def test_mdd_uses_dunnett_and_decreases_with_replicates():
    from jilfema import ecotox as E
    t = E.dunnett_critical(4, [4] * 5, 18)
    assert abs(P.mdd(4, 5, 10.0) - t * 10 * (0.5 ** 0.5)) < 1e-9
    assert P.mdd(8, 5, 10.0) < P.mdd(4, 5, 10.0) < P.mdd(4, 5, 10.0, power=0.8)
    n = P.reps_for_mdd(15, 5, 10.0)
    assert P.mdd(n, 5, 10.0) <= 15 < P.mdd(n - 1, 5, 10.0)


def test_ec50_simulation_covers_the_true_value():
    r = P.ec50_precision([1, 2, 4, 8, 16, 32], 3, 8.0, 2.0, 5.0, n_sim=150)
    assert 88 <= r["Coverage of the true EC50 (%)"] <= 99 and r["Median CI ratio (upper/lower)"] < 2


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
