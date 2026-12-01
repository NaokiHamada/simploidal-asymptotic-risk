"""An exact reference for the conditional energies of assembled lattice nodes."""

from collections.abc import Sequence
from fractions import Fraction


def _inverse(matrix: Sequence[Sequence[Fraction]]) -> list[list[Fraction]]:
    size = len(matrix)
    augmented = [list(row) + [Fraction(i == j) for j in range(size)] for i, row in enumerate(matrix)]
    for column in range(size):
        pivot = next((row for row in range(column, size) if augmented[row][column]), None)
        if pivot is None:
            raise ValueError("the lattice evaluation matrix is singular")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        current = augmented[column]
        scale = current[column]
        augmented[column] = current = [value / scale for value in current]
        for row, values in enumerate(augmented):
            if row != column and values[column]:
                multiplier = values[column]
                augmented[row] = [value - multiplier * top for value, top in zip(values, current, strict=True)]
    return [row[size:] for row in augmented]


def squared_cardinal_energies(
    evaluation: Sequence[Sequence[Fraction]], gram: Sequence[Sequence[Fraction]]
) -> tuple[Fraction, ...]:
    """Return the diagonal of A^(-T) G A^(-1) in lattice observation order."""
    size = len(evaluation)
    if not size or len(gram) != size or any(len(row) != size for row in (*evaluation, *gram)):
        raise ValueError("the evaluation and Gram matrices must be square and have matching positive sizes")
    if any(not isinstance(entry, Fraction) for row in (*evaluation, *gram) for entry in row):
        raise ValueError("the evaluation and Gram matrix entries must be fractions")
    inverse = _inverse(evaluation)
    energies = []
    for cardinal in zip(*inverse, strict=True):
        image = (sum((entry * value for entry, value in zip(row, cardinal, strict=True)), Fraction(0)) for row in gram)
        energies.append(sum((a * b for a, b in zip(cardinal, image, strict=True)), Fraction(0)))
    return tuple(energies)
