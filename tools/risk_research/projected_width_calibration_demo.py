"""Replay the matched-budget partial-calibration width comparison."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from math import sqrt
from statistics import NormalDist


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(618012)
    blocks = 16_000
    trials = 256
    width = Fraction(2, 5)
    sensitivity = Fraction(1, 10)
    shape_variance = Fraction(1, 2)
    reading_variance = Fraction(1, 10)
    residual_variance = shape_variance * width**2 / 4
    a_variance = 2 * reading_variance
    d_variance = reading_variance * (sensitivity**2 + 1 + (1 - sensitivity) ** 2)
    covariance = reading_variance * (2 * sensitivity - 1)

    a_scale = sqrt(2 * a_variance)
    d_shared_scale = float(2 * covariance) / a_scale
    d_separate_scale = sqrt(2 * d_variance - d_shared_scale**2)
    d_scale = sqrt(2 * d_variance)
    cross_null_scale = sqrt(4 * d_variance * (a_variance + residual_variance))
    full_null_scale = float(2 * d_variance)
    cut = NormalDist().inv_cdf(0.95) / sqrt(blocks)

    print(f"seed=618012 blocks={blocks} trials={trials} numpy={np.__version__}")
    print("condition partial_rejections full_rejections")
    for alternative in (False, True):
        reject_partial = reject_full = 0
        for _ in range(trials):
            labels = rng.integers(-1, 3, (2, blocks))
            labels[labels == 2] = 0
            latent_a = float(width / 2) * (labels[0] - labels[1])
            latent_d = float(2 * sensitivity) * latent_a if alternative else 0.0

            shared = rng.standard_normal(blocks)
            a = latent_a + a_scale * shared
            d_first = (
                latent_d
                + d_shared_scale * shared
                + d_separate_scale * rng.standard_normal(blocks)
            )
            d_second = latent_d + d_scale * rng.standard_normal(blocks)
            reject_partial += int(np.mean(a * d_second) > cut * cross_null_scale)
            reject_full += int(np.mean(d_first * d_second) > cut * full_null_scale)
        label = "alternative" if alternative else "null"
        print(label, reject_partial, reject_full)

    ratio = d_variance / (4 * sensitivity**2 * (a_variance + residual_variance))
    print(f"reference_block_count_ratio={ratio} ({float(ratio):.6f})")


if __name__ == "__main__":
    main()
