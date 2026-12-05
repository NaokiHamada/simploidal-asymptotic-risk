"""Replay noise calibration after selecting sites by their first response."""

from __future__ import annotations

from importlib import import_module
from math import sqrt
from typing import Any

SEED = 5_930_117
TRIALS = 131_072
SITES = 16


def _report(label: str, values: Any) -> None:
    error = values.std(ddof=1) / sqrt(len(values))
    print(f"{label} mean={values.mean():.7g} Monte_Carlo_SE={error:.7g}")


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    first = rng.standard_normal((TRIALS, SITES))
    selected_index = np.argmax(np.abs(first), axis=1)
    selected = first[np.arange(TRIALS), selected_index]

    follow_up = rng.standard_normal((TRIALS, 4))
    reused_variance = (selected - follow_up[:, 0]) ** 2 / 2

    large = np.abs(selected) >= 2.2
    degrees = np.where(large, 3, 1)
    short = follow_up[:, :2]
    short_scatter = ((short - short.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)
    long_scatter = ((follow_up - follow_up.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)
    fresh_variance = np.where(large, long_scatter, short_scatter) / degrees

    primary_second = (first**2).mean(axis=1)
    primary_fourth = (first**4).mean(axis=1)
    corrected_fourth = (
        primary_fourth - 6 * fresh_variance * primary_second
        + 3 * degrees / (degrees + 2) * fresh_variance**2
    )

    print(f"seed={SEED} trials={TRIALS} sites={SITES} target_noise_variance=1")
    print(f"fraction_four_reading_calibration={large.mean():.7g}")
    _report("reused_variance", reused_variance)
    _report("fresh_variance", fresh_variance)
    _report("reused_corrected_second", primary_second - reused_variance)
    _report("fresh_corrected_second", primary_second - fresh_variance)
    _report("fresh_corrected_fourth", corrected_fourth)


if __name__ == "__main__":
    main()
