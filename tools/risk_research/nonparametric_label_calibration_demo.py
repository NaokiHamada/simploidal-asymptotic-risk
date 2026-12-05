"""Replay matched reference positions for an unknown proxy accuracy function."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from math import ceil, log
from typing import Any

from tools.risk_research.position_dependent_chart_labels_demo import _integral, _omission_design

TRIALS = 192
SEED = 7_306_050
OMISSION = 0.2
KAPPA = 1.0
ACCURACY_LOWER = 0.4


def _check_alias() -> None:
    # A position-dependent change in label accuracy can hide each validation probability.
    cutoff = Fraction(1, 5)
    maximum_omission = Fraction(1, 8)
    for u in (Fraction(1, 10), Fraction(1, 5), Fraction(2, 5), Fraction(1)):
        omission = min(maximum_omission, maximum_omission * cutoff / u)
        alternative_accuracy = Fraction(3, 5) * u
        null_accuracy = alternative_accuracy * (1 - 2 * omission)
        assert Fraction(2, 5) * u <= null_accuracy <= Fraction(4, 5) * u
        assert (1 - null_accuracy) / 2 == (1 - alternative_accuracy) / 2 + alternative_accuracy * omission


def _accuracy(np: Any, u: Any) -> Any:
    # The retained-label rate changes abruptly at 1/4 and is unknown to the test.
    return np.where(u < 0.25, 0.42, 0.70) * u**KAPPA


def _matched_positions(np: Any, rng: Any, cutoff: float, reference_count: int, weight_integral: float) -> Any:
    shape = (16, reference_count)
    head_probability = cutoff ** (KAPPA + 1) / ((KAPPA + 1) * weight_integral)
    head = rng.random(shape) < head_probability
    quantile = rng.random(shape)
    # Kappa=1 in this fixture, so the tail law is log-uniform.
    return np.where(head, cutoff * quantile ** (1 / (KAPPA + 1)), cutoff ** (1 - quantile))


def main() -> None:
    _check_alias()
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    print("kappa omission reference_budget_scale normalized")
    for kappa in (0.5, 1.0, 2.0):
        for omission in (0.01, 0.0001):
            t, earlier_information = _omission_design(omission, kappa)
            weight_integral = t ** (kappa + 1) / (kappa + 1) + t ** (2 * kappa) * _integral(t, kappa)
            reference_scale = (weight_integral / (4 * earlier_information)) ** 2
            normalization = omission ** (-max(2, 2 * kappa))
            if kappa == 1:
                normalization *= log(1 / omission) ** 2
            print(f"{kappa:g} {omission:g} {reference_scale:.6g} {reference_scale / normalization:.6g}")

    cutoff, previous_information = _omission_design(OMISSION, KAPPA)
    variance = 4 * previous_information
    weight_integral = cutoff ** (KAPPA + 1) / (KAPPA + 1) + cutoff ** (2 * KAPPA) * _integral(cutoff, KAPPA)
    sites = ceil(8 / (ACCURACY_LOWER**2 * variance))
    references = ceil(8 * (weight_integral / variance) ** 2 / ACCURACY_LOWER**2)
    print(f"seed={SEED} trials={TRIALS} validation_sites={sites} references={references}")
    print("omission matched_reference_rejections distant_reference_rejections")
    for omitted_mass in (0.0, OMISSION):
        matched_rejections = distant_rejections = 0
        for _ in range(TRIALS // 16):
            positions = rng.random((16, sites))
            least_visible = (cutoff / np.maximum(positions, cutoff)) ** (2 * KAPPA)
            accuracy = _accuracy(np, positions)
            probability = (1 - accuracy) / 2 + (accuracy * least_visible if omitted_mass else 0)
            disagreements = rng.random(positions.shape) < probability
            weighted = (positions**KAPPA * least_visible * (disagreements - 0.5)).mean(axis=1)

            reference_positions = _matched_positions(np, rng, cutoff, references, weight_integral)
            reference_signs = rng.random(reference_positions.shape) < (1 + _accuracy(np, reference_positions)) / 2
            matched = weighted + weight_integral * (2 * reference_signs.mean(axis=1) - 1) / 2
            distant_accuracy = float(_accuracy(np, 1.0))
            distant_counts = rng.binomial(references, (1 + distant_accuracy) / 2, size=16)
            plug_in_scale = 2 * distant_counts / references - 1
            profile_weight = (positions ** (2 * KAPPA) * least_visible).mean(axis=1)
            distant = weighted + plug_in_scale * profile_weight / 2
            threshold = ACCURACY_LOWER * variance / 2
            matched_rejections += int((matched > threshold).sum())
            distant_rejections += int((distant > threshold).sum())
        print(f"{omitted_mass:g} {matched_rejections} {distant_rejections}")


if __name__ == "__main__":
    main()
