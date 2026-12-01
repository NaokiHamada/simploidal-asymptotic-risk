"""Validate the proportional crossover enclosure and incomplete-search behavior."""

import pytest

from tools.risk_research.proportional_crossover import (
    LOWER_MARGIN,
    positive_rate_bound,
    verify_interior_saddle,
    verify_positive_intermediate,
    verify_upper,
)


def test_proportional_crossover_signs() -> None:
    assert positive_rate_bound() > LOWER_MARGIN
    assert verify_upper() > 1


def test_proportional_crossover_incomplete_search_fails() -> None:
    with pytest.raises(ArithmeticError, match="not certified within the box budget"):
        verify_upper(max_boxes=1)


def test_proportional_crossover_positive_intermediate() -> None:
    assert verify_positive_intermediate() > 1


def test_proportional_crossover_interior_saddle() -> None:
    assert verify_interior_saddle() > 1
