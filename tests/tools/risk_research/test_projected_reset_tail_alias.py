import pytest

from tools.risk_research.projected_reset_tail_alias import chi_squared_leading_coefficient


@pytest.mark.parametrize(
    "modes, expected",
    [("TR", 0), ("TT", 1), ("TRR", 0), ("TTR", 4), ("TRT", 4), ("RTT", 4), ("TTT", 18)],
)
def test_rare_tail_difference_law(modes: str, expected: int) -> None:
    assert chi_squared_leading_coefficient(modes) == expected
