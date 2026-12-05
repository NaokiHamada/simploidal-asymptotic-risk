from tools.risk_research.projected_width_thresholds import certify_threshold


def test_first_ten_width_threshold_certificates() -> None:
    first_lower, first_upper = certify_threshold(1)
    assert first_lower == first_upper
    assert 3 * first_lower == 1

    previous = first_lower
    for k in range(2, 11):
        lower, upper = certify_threshold(k)
        assert 0 < lower <= upper < previous
        previous = lower
