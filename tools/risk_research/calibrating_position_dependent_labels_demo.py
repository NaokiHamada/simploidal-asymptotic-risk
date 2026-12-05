"""Replay reference calibration and unlabeled repeat calibration of chart accuracy."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from math import ceil

from tools.risk_research.position_dependent_chart_labels_demo import _omission_design

TRIALS = 192
SEED = 1_937_814
KAPPA = 0.5
THETA = 0.56
SCALE_LOWER = 0.4
OMISSION = 0.08
REFERENCES = 9_000
REPEAT_SITES = 2_048


def _check_alias() -> None:
    scale = Fraction(11, 20)
    omission = Fraction(1, 10)
    null_scale = scale * (1 - 2 * omission)
    for position in (Fraction(0), Fraction(1, 3), Fraction(1)):
        null_match = (1 + null_scale * position) / 2
        alternative_match = (1 + scale * position * (1 - 2 * omission)) / 2
        assert null_match == alternative_match
    assert scale**2 != null_scale**2
    print(f"equal single-label laws at null scale {null_scale}, alternative scale {scale}, omission {omission}")
    print(f"different pair-product means at u=1: {null_scale**2}, {scale**2}")


def main() -> None:
    _check_alias()
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    cutoff, previous_information = _omission_design(OMISSION, KAPPA)
    variance_proxy = 4 * previous_information  # The earlier gamma profile used scale 1/2.
    weight_integral = cutoff ** (2 * KAPPA + 1) / (2 * KAPPA + 1) + cutoff ** (2 * KAPPA) * (1 - cutoff)
    sites = ceil(2.5 / (SCALE_LOWER**2 * variance_proxy))
    print(f"seed={SEED} trials={TRIALS} validation_sites={sites} reference_sites={REFERENCES} pair_sites={REPEAT_SITES}")
    print("omission rejections mean_reference_scale mean_pair_squared_scale")
    for omitted_mass in (0.0, OMISSION):
        rejections = 0
        reference_estimates = []
        pair_estimates = []
        for _ in range(TRIALS // 16):
            reference = rng.binomial(REFERENCES, (1 - THETA) / 2, size=16)
            estimate = 1 - 2 * reference / REFERENCES
            positions = rng.random((16, sites))
            fraction = (cutoff / np.maximum(positions, cutoff)) ** (2 * KAPPA)
            weight = positions**KAPPA * fraction
            baseline = (1 - THETA * positions**KAPPA) / 2
            probability = baseline + THETA * positions**KAPPA * fraction if omitted_mass else baseline
            disagreement = rng.random(positions.shape) < probability
            statistic = (weight * (disagreement - 0.5)).mean(axis=1) + estimate * weight_integral / 2
            rejections += int((statistic > SCALE_LOWER * variance_proxy / 2).sum())

            pair_coordinates = rng.uniform(0.5, 1, (16, REPEAT_SITES))
            pair_fraction = (cutoff / np.maximum(pair_coordinates, cutoff)) ** (2 * KAPPA) if omitted_mass else 0
            latent_sign = np.where(rng.random(pair_coordinates.shape) < pair_fraction, -1, 1)
            signed_mean = latent_sign * THETA * pair_coordinates**KAPPA
            proxy_sign = np.where(rng.random((*pair_coordinates.shape, 2)) < (1 + signed_mean[:, :, None]) / 2, 1, -1)
            pair_estimate = (proxy_sign.prod(axis=-1) / pair_coordinates ** (2 * KAPPA)).mean(axis=-1)
            reference_estimates.extend(estimate.tolist())
            pair_estimates.extend(pair_estimate.tolist())
        reference_mean = sum(reference_estimates) / TRIALS
        pair_mean = sum(pair_estimates) / TRIALS
        assert abs(reference_mean - THETA) < 0.01
        assert abs(pair_mean - THETA**2) < 0.01
        print(f"{omitted_mass:g} {rejections} {reference_mean:.5f} {pair_mean:.5f}")


if __name__ == "__main__":
    main()
