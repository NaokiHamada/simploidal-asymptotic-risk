"""Replay support-testing rates near a coordinate with uninformative proxy labels."""

from __future__ import annotations

from importlib import import_module
from math import ceil, exp, expm1, isclose, log
from typing import Any

TRIALS = 192
SEED = 5_163_901


def _integral(t: float, power: float) -> float:
    exponent = 1 - power
    return -log(t) if exponent == 0 else -expm1(exponent * log(t)) / exponent


def _cutoff(omission: float, power: float) -> float:
    left, right = 0.0, 1.0
    for _ in range(100):
        cutoff = (left + right) / 2
        mass = cutoff + cutoff**power * _integral(cutoff, power)
        if mass >= omission:
            right = cutoff
        else:
            left = cutoff
    return right


def _omission_design(omission: float, kappa: float) -> tuple[float, float]:
    power = 2 * kappa
    cutoff = _cutoff(omission, power)
    tail = _integral(cutoff, power)
    information = (cutoff ** (power + 1) / (power + 1) + cutoff ** (2 * power) * tail) / 4
    return cutoff, information


def _check_integrals(integrate: Any, omission: float, kappa: float, cutoff: float, information: float) -> None:
    power = 2 * kappa
    # Under u = exp(x), the tail integrands are smooth even when the cutoff is small.
    mass_tail, _ = integrate.quad(lambda x: cutoff**power * exp((1 - power) * x), log(cutoff), 0, epsabs=1e-15)
    information_tail, _ = integrate.quad(
        lambda x: cutoff ** (2 * power) * exp((1 - power) * x) / 4, log(cutoff), 0, epsabs=1e-15
    )
    head_information, _ = integrate.quad(lambda u: u**power / 4, 0, cutoff, epsabs=1e-18)
    assert isclose(cutoff + mass_tail, omission, rel_tol=1e-8)
    assert isclose(head_information + information_tail, information, rel_tol=1e-8)


def _rejections(np: Any, rng: Any, kappa: float, sites: int, cutoff: float, information: float, alternative: bool) -> int:
    decisions = 0
    for _ in range(TRIALS // 24):
        coordinate = rng.random((24, sites))
        gamma = coordinate**kappa / 2
        retained_probability = (1 - gamma) / 2
        omission = (cutoff / np.maximum(coordinate, cutoff)) ** (2 * kappa)
        probability = retained_probability + gamma * omission if alternative else retained_probability
        disagreement = rng.random(coordinate.shape) < probability
        statistic = (gamma * omission * (disagreement - retained_probability)).mean(axis=1)
        decisions += int((statistic > information / 2).sum())
    return decisions


def main() -> None:
    integrate = import_module("scipy.integrate")
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    print("kappa omission saturation_cutoff inverse_information normalized")
    for kappa in (0.25, 0.5, 1.0):
        for omission in (0.1, 0.001, 0.00001):
            cutoff, information = _omission_design(omission, kappa)
            _check_integrals(integrate, omission, kappa, cutoff, information)
            scale = omission ** (-max(2, 2 * kappa + 1))
            if kappa == 0.5:
                scale *= log(1 / omission)
            print(f"{kappa:g} {omission:g} {cutoff:.6g} {1 / information:.6g} {1 / (information * scale):.6g}")
    print("active_positions kappa omission cutoff inverse_information normalized")
    for kappa in (0.5, 1.0, 2.0):
        for omission in (0.1, 0.001, 0.00001):
            cutoff = _cutoff(omission, kappa)
            normalizer, _ = integrate.quad(lambda x: exp((1 - kappa) * x), log(cutoff), 0, epsabs=1e-15)
            assert isclose(cutoff + cutoff**kappa * normalizer, omission, rel_tol=1e-8)
            information = cutoff ** (2 * kappa) / 4
            scale = omission ** (-max(2, 2 * kappa))
            if kappa == 1:
                scale *= log(1 / omission) ** 2
            print(f"{kappa:g} {omission:g} {cutoff:.6g} {1 / information:.6g} {1 / (information * scale):.6g}")
    print(f"seed={SEED} trials_per_hypothesis={TRIALS} omission=0.2")
    print("kappa sites null_reject alternative_reject")
    for kappa in (0.25, 0.5, 1.0):
        cutoff, information = _omission_design(0.2, kappa)
        sites = ceil(2.25 / information)
        null = _rejections(np, rng, kappa, sites, cutoff, information, False)
        alternative = _rejections(np, rng, kappa, sites, cutoff, information, True)
        print(kappa, sites, null, alternative)


if __name__ == "__main__":
    main()
