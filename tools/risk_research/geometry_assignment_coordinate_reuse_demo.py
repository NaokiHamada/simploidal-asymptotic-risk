"""Replay same-reading assignment bias and calibrated correction at equal cost."""

from importlib import import_module
from math import pi, sqrt
from statistics import NormalDist
from typing import Any

SEED = 610_327
TRIALS = 4096
READINGS = 480
SEPARATION = 0.4
CONTRAST = 0.1


def _case(np: Any, rng: Any, rho: float) -> None:
    normal = NormalDist()
    lam = 2 * normal.cdf(SEPARATION) - 1
    kappa = 2 * normal.pdf(SEPARATION)
    residual_variance = 1 - rho**2
    corrected_variance = ((1 - lam**2) * (CONTRAST - rho * SEPARATION) ** 2 + residual_variance) / lam**2
    assignment_variance = (1 + SEPARATION**2 - (lam * SEPARATION + kappa) ** 2) / lam**2
    fresh_variance = (1 + (1 - lam**2) * CONTRAST**2) / lam**2
    bias = rho * kappa / lam
    raw_variance = (1 + CONTRAST**2 - (lam * CONTRAST + rho * kappa) ** 2) / lam**2

    def calibrated_mse(pairs: int) -> float:
        sites = READINGS - 2 * pairs
        return corrected_variance / sites + residual_variance / (pairs - 2) * (kappa**2 / lam**2 + assignment_variance / sites)

    pairs = min(range(3, READINGS // 2), key=calibrated_mse)
    asymptotic_share = sqrt(2 * residual_variance) * (kappa / lam)
    asymptotic_share /= sqrt(corrected_variance) + asymptotic_share
    print("rho pairs calibration_share limiting_share", rho, pairs, f"{2 * pairs / READINGS:.6f}", f"{asymptotic_share:.6f}")

    sites = READINGS - 2 * pairs
    labels = rng.choice([-1, 1], (TRIALS, READINGS))
    x_error = rng.standard_normal(labels.shape)
    y_error = rng.standard_normal(labels.shape)
    assignment = SEPARATION * labels + x_error
    signed = np.where(assignment >= 0, 1, -1)
    response = CONTRAST * labels + rho * x_error + sqrt(residual_variance) * y_error
    ordinary = (signed * response).mean(axis=1) / lam

    fresh_n = READINGS // 2
    fresh_y = CONTRAST * labels[:, :fresh_n] + rng.standard_normal((TRIALS, fresh_n))
    fresh = (signed[:, :fresh_n] * fresh_y).mean(axis=1) / lam

    # The differences divided by sqrt(2) have the same Gaussian noise law.
    calibration_x = rng.standard_normal((TRIALS, pairs))
    calibration_y = rho * calibration_x + sqrt(residual_variance) * rng.standard_normal(calibration_x.shape)
    fitted = (calibration_x * calibration_y).sum(axis=1) / np.square(calibration_x).sum(axis=1)
    corrected_y = response[:, :sites] - fitted[:, None] * assignment[:, :sites]
    calibrated = (signed[:, :sites] * corrected_y).mean(axis=1) / lam + fitted * SEPARATION

    print("method analytic_bias simulated_bias analytic_mse simulated_mse")
    for name, estimates, target_bias, mse in (
        ("reuse", ordinary, bias, raw_variance / READINGS + bias**2),
        ("fresh", fresh, 0.0, fresh_variance / fresh_n),
        ("calibrated", calibrated, 0.0, calibrated_mse(pairs)),
    ):
        errors = estimates - CONTRAST
        mean = float(errors.mean())
        observed = float(np.square(errors).mean())
        assert abs(mean - target_bias) < 5 * sqrt(mse / TRIALS)
        assert abs(observed / mse - 1) < 0.12
        print(name, f"{target_bias:.6f}", f"{mean:.6f}", f"{mse:.6f}", f"{observed:.6f}")


def _displaced_threshold(np: Any, rng: Any) -> None:
    normal = NormalDist()
    offset, rho = 0.2, 0.85
    upper = 2 * normal.cdf(SEPARATION - offset) - 1
    lower = 2 * normal.cdf(-SEPARATION - offset) - 1
    attenuation = (upper - lower) / 2
    expected_bias = rho * (normal.pdf(SEPARATION - offset) + normal.pdf(-SEPARATION - offset)) / attenuation
    labels = rng.choice([-1, 1], size=(TRIALS, READINGS))
    x_error = rng.standard_normal(labels.shape)
    a = SEPARATION * labels + x_error
    y = CONTRAST * labels + rho * x_error + sqrt(1 - rho**2) * rng.standard_normal(labels.shape)
    score = (np.where(a >= offset, 1, -1) - (upper + lower) / 2) / attenuation
    raw = (score * y).mean(axis=1)
    corrected = (score * (y - rho * a)).mean(axis=1) + rho * SEPARATION
    assert abs(raw.mean() - CONTRAST - expected_bias) < 5 * raw.std() / sqrt(TRIALS)
    assert abs(corrected.mean() - CONTRAST) < 5 * corrected.std() / sqrt(TRIALS)
    print("displaced_threshold", f"offset={offset}", f"analytic_reuse_bias={expected_bias:.6f}",
          f"simulated_reuse_bias={raw.mean() - CONTRAST:.6f}", f"corrected_bias={corrected.mean() - CONTRAST:.6f}")


def _posterior_scores(np: Any) -> None:
    nodes, weights = np.polynomial.hermite.hermgauss(80)
    normal = NormalDist()
    rho = 0.85
    print("separation sign_variance posterior_variance variance_ratio")
    for a in (0.02, 0.1, 0.4, 1.0, 2.0):
        m2 = float(weights @ np.tanh(a * (sqrt(2) * nodes + a)) ** 2 / sqrt(pi))
        attenuation = 2 * normal.cdf(a) - 1
        centered_contrast = CONTRAST - rho * a
        second_moment = centered_contrast**2 + 1 - rho**2
        sign = second_moment / attenuation**2 - centered_contrast**2
        posterior = second_moment / m2 - centered_contrast**2
        assert posterior < sign
        if a == 0.02:
            assert abs(sign / posterior - pi / 2) < 1e-3
        print(a, f"{sign:.6f}", f"{posterior:.6f}", f"{sign / posterior:.6f}")


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    print(f"seed={SEED} trials={TRIALS} reading_budget={READINGS} true_contrast={CONTRAST}")
    for rho in (0.0, 0.55, 0.85):
        _case(np, rng, rho)
    _displaced_threshold(np, rng)
    _posterior_scores(np)


if __name__ == "__main__":
    main()
