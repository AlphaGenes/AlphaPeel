"""Autosomal allele counts for the post-peeling frequency update."""

from types import SimpleNamespace

import numpy as np

from src.tinypeel.peeling.peeling_updates import add_founder_to_alt_allele_update


def estimate(*founders):
    """Pass phased posteriors in 00, 01, 10, 11 order and return unclipped estimates."""
    groups = {group for sources, _ in founders for group in sources}
    totals = {group: np.zeros(1) for group in groups}
    copies = dict.fromkeys(groups, 0)
    for sources, probs in founders:
        add_founder_to_alt_allele_update(
            SimpleNamespace(MetaFounder=sources),
            np.asarray(probs, dtype=float).reshape(4, 1),
            totals,
            copies,
        )
    return {group: totals[group][0] / copies[group] for group in groups}


def test_two_sources_all_certain_states():
    for state, probs in enumerate(np.eye(4)):
        result = estimate((["A", "B"], probs))
        assert result == {"A": state // 2, "B": state % 2}


def test_no_information_preserves_both_priors():
    p, q = 0.8, 0.6
    prior = [(1 - p) * (1 - q), (1 - p) * q, p * (1 - q), p * q]
    result = estimate((["A", "B"], prior))
    np.testing.assert_allclose([result["A"], result["B"]], [p, q])


def test_mixed_sources_weight_by_number_of_copies():
    # A supplies two reference copies to one founder and an alternate to the other.
    result = estimate((["A"], [1, 0, 0, 0]), (["A", "B"], [0, 0, 1, 0]))
    assert result == {"A": 1 / 3, "B": 0}


def test_single_source_keeps_half_dosage():
    for probs, frequency in zip(np.eye(4), [0, 0.5, 0.5, 1]):
        assert estimate((["A"], probs)) == {"A": frequency}
