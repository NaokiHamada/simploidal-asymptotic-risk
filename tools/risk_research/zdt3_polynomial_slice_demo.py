"""Replay box-feasible polynomial gradient contrasts and slice calibration."""

from __future__ import annotations

from importlib import import_module
from math import cos, pi, tan
from statistics import median
from typing import Any

SEED = 3_760_926
DIMENSION = 6
DEGREE = 4
STEPS = 6
PAIRS_PER_DIRECTION = 16
TRIALS = 64
NOISE = 0.006
CURVATURE = 9 / DIMENSION
SMOOTHNESS = 2.0
QUARTIC = 1 / (3 * DIMENSION)


def _nodes(np: Any, degree: int) -> Any:
    shift = cos(pi / (2 * degree))
    extrema = np.cos(pi * np.arange(degree - 1, -1, -1) / degree)
    return (extrema + shift) / (1 + shift)


def _derivative_weights(np: Any, nodes: Any) -> Any:
    weights = []
    for i, node in enumerate(nodes):
        other = np.delete(nodes, i)
        weights.append(np.prod(-other / (node - other)) / node)
    return np.array(weights)


def _repeats(np: Any, weights: Any, budget: int) -> Any:
    repeats = np.ones(len(weights), dtype=int)
    for _ in range(budget - len(weights)):
        index = np.argmax(weights**2 / (repeats * (repeats + 1)))
        repeats[index] += 1
    return repeats


def _checks(np: Any) -> None:
    for degree in range(1, 13):
        nodes = _nodes(np, degree)
        weights = _derivative_weights(np, nodes)
        vandermonde = nodes[:, None] ** np.arange(1, degree + 1)
        np.testing.assert_allclose(weights @ vandermonde, np.eye(degree)[0], atol=1e-10)
        np.testing.assert_allclose(np.abs(weights).sum(), degree / tan(pi / (4 * degree)))


def _potential(points: Any, target: Any, rotation: Any) -> Any:
    difference = points - target
    rotated = difference @ rotation.T
    return (difference**2).sum(axis=-1) / 2 + (QUARTIC / 4) * (rotated**4).sum(axis=-1)


def _estimate(
    np: Any,
    signs: Any,
    position: Any,
    target: Any,
    rotation: Any,
    nodes: Any,
    weights: Any,
    counts: Any,
    rng: Any,
    residual: float = 0.0,
) -> tuple[Any, int]:
    endpoints = np.stack((0.5 + 0.5 * signs, 0.5 - 0.5 * signs))
    projections = np.zeros(len(signs))
    calls = 0
    for node, weight, count in zip(nodes, weights, counts, strict=True):
        points = (1 - node) * position + node * endpoints
        assert ((points >= 0) & (points <= 1)).all()
        potential = _potential(points, target, rotation) + residual * np.sin(2 * pi * points[..., 0])
        means = 1 + CURVATURE * potential
        shape = (*means.shape, count)
        readings = np.broadcast_to(means[..., None], shape)
        if rng is not None:
            readings = readings + rng.normal(0, NOISE, size=shape)
        projections += weight * (readings[0] - readings[1]).mean(axis=-1)
        calls += readings.size
    return signs.T @ projections / (CURVATURE * len(signs)), calls


def main() -> None:
    np = import_module("numpy")
    linalg = import_module("scipy.linalg")
    _checks(np)
    rng = np.random.default_rng(SEED)
    signs = linalg.hadamard(8)[:, :DIMENSION]
    rotation, _ = np.linalg.qr(rng.normal(size=(DIMENSION, DIMENSION)))
    target = rng.uniform(0.03, 0.97, DIMENSION)
    seeds = rng.integers(0, 2**63 - 1, TRIALS)
    expected_calls = 2 * len(signs) * PAIRS_PER_DIRECTION
    print(f"seed={SEED} dimension={DIMENSION} degree={DEGREE} calls={expected_calls * STEPS} trials={TRIALS}")
    print("stencil repeats gradient_variance median_squared_slice_error")
    for name, nodes in (("equally_spaced", np.arange(1, DEGREE + 1) / DEGREE), ("chebyshev", _nodes(np, DEGREE))):
        weights = _derivative_weights(np, nodes)
        counts = _repeats(np, weights, PAIRS_PER_DIRECTION)
        boundary = np.arange(DIMENSION) % 2
        gradient, calls = _estimate(np, signs, boundary, target, rotation, nodes, weights, counts, None)
        difference = boundary - target
        truth = difference + QUARTIC * ((difference @ rotation.T) ** 3) @ rotation
        np.testing.assert_allclose(gradient, truth, atol=1e-13)
        assert calls == expected_calls
        residual = 0.001
        perturbed, _ = _estimate(np, signs, boundary, target, rotation, nodes, weights, counts, None, residual)
        assert np.linalg.norm(perturbed - truth) <= 2 * residual * np.abs(weights).sum()
        variance = 2 * NOISE**2 * float((weights**2 / counts).sum()) / (CURVATURE**2 * len(signs))
        errors = []
        for seed in seeds:
            trial = np.random.default_rng(seed)
            position = np.full(DIMENSION, 0.5)
            total_calls = 0
            for _ in range(STEPS):
                gradient, calls = _estimate(np, signs, position, target, rotation, nodes, weights, counts, trial)
                position = np.clip(position - gradient / SMOOTHNESS, 0, 1)
                total_calls += calls
            assert total_calls == STEPS * expected_calls
            errors.append(float(np.square(position - target).sum()))
        print(name, counts.tolist(), f"{variance:.8g}", f"{median(errors):.8g}")


if __name__ == "__main__":
    main()
