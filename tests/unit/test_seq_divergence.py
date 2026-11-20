"""seq_divergence's JC69 distance d = -3/4 ln(1 - 4p/3) is defined for p < 0.75; at and above
it the distance saturates and the raw p is reported instead, as for an undefined K2P."""

import math

import pytest

from printe.seq_divergence import calculate_divergence


def test_jc69_follows_the_formula_up_to_p_075():
    raw, _, jc69, raw_t, _, jc69_t = calculate_divergence(35, 35, 30, 100, 1e-8)  # p = 0.70
    assert raw == pytest.approx(0.70)
    assert jc69 == pytest.approx(-0.75 * math.log(1 - 4 * 0.70 / 3))
    assert jc69_t == pytest.approx(jc69 / (2 * 1e-8))
    assert raw_t == pytest.approx(0.70 / (2 * 1e-8))


@pytest.mark.parametrize("n_ts,n_tv,nident", [(40, 35, 25), (50, 30, 20)])  # p = 0.75, 0.80
def test_jc69_saturates_at_p_075_and_above(n_ts, n_tv, nident):
    raw, _, jc69, *_ = calculate_divergence(n_ts, n_tv, nident, 100, 1e-8)
    assert jc69 == raw


def test_small_distances_are_unchanged():
    raw, k2p, jc69, *_ = calculate_divergence(3, 1, 96, 100, 1e-8)  # p = 0.04
    assert raw == pytest.approx(0.04)
    assert jc69 == pytest.approx(-0.75 * math.log(1 - 4 * 0.04 / 3))
    assert k2p == pytest.approx(-0.5 * math.log((1 - 2 * 0.03 - 0.01) * math.sqrt(1 - 2 * 0.01)))
