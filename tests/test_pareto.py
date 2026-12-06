"""Unit tests for the Pareto dominance routine (run: python -m pytest tests  or  python tests/test_pareto.py)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from ecoefficiency_mc import pareto


def nd(cost, its, em=None, tol=0.0):
    c = np.array([cost], float); i = np.array([its], float)
    mins = [c] if em is None else [c, np.array([em], float)]
    return pareto(mins, [i], tol=tol)[0].tolist()


def test_clear_dominance():
    # B is more expensive and weaker than A -> B dominated
    assert nd([100, 120], [1.5, 1.2]) == [True, False]


def test_trade_off_both_nondominated():
    # A stronger, C cheaper -> neither dominates the other
    assert nd([100, 90], [1.5, 1.0]) == [True, True]


def test_identical_alternatives_both_nondominated():
    assert nd([100, 100], [1.5, 1.5]) == [True, True]


def test_negligible_difference_kept_by_strict_rule():
    # D: much more expensive and weaker, but 0,2 % lower emissions -> survives strict dominance
    assert nd([157, 234], [1.66, 1.12], em=[37.00, 36.93], tol=0.0) == [True, True]


def test_negligible_difference_removed_by_threshold():
    # same case with a 1 % indifference threshold -> the 0,2 % emission gain is a tie, D is dominated
    assert nd([157, 234], [1.66, 1.12], em=[37.00, 36.93], tol=0.01) == [True, False]


def test_differences_within_threshold_are_ties():
    # 0,5 % cheaper and 0,5 % weaker -> equivalent under 1 %: neither dominates
    assert nd([100, 99.5], [1.500, 1.4925], tol=0.01) == [True, True]


def test_real_difference_beyond_threshold():
    # 5 % cheaper and equally strong (within 1 %) -> the cheaper one dominates
    assert nd([100, 95], [1.50, 1.495], tol=0.01) == [False, True]


if __name__ == '__main__':
    fns = [v for k, v in dict(globals()).items() if k.startswith('test_')]
    for f in fns:
        f()
    print(f'{len(fns)} Pareto tests passed')
