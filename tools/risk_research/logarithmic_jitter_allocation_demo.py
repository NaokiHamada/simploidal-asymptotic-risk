"""Replay budget allocation between two acceptance laws with the same power."""

from math import log, sqrt


def _log_term(negative_log_epsilon: float, share: float) -> float:
    return negative_log_epsilon + log(2) + 0.5 - log(share) / 2


def _normalized_cost(negative_log_epsilon: float, share: float) -> float:
    return 1 / (1 - share) + 1 / (share * _log_term(negative_log_epsilon, share))


def _optimal_share(negative_log_epsilon: float) -> float:
    lower, upper = 0.0, 1.0
    for _ in range(56):
        share = (lower + upper) / 2
        term = _log_term(negative_log_epsilon, share)
        if (1 - share) ** -2 < (term - 0.5) / (share * term) ** 2:
            lower = share
        else:
            upper = share
    return (lower + upper) / 2


def main() -> None:
    print("negative_log_epsilon optimal_log_site_share scaled_share scaled_cost equal_share_cost")
    for negative_log_epsilon in (10.0, 100.0, 1000.0, 1e6):
        share = _optimal_share(negative_log_epsilon)
        scaled_share = share * sqrt(negative_log_epsilon)
        cost = _normalized_cost(negative_log_epsilon, share)
        equal = _normalized_cost(negative_log_epsilon, 0.5)
        assert 0 < share < 0.5
        assert 1 < cost < equal
        print(f"{negative_log_epsilon:g} {share:.8g} {scaled_share:.8g} {cost:.8g} {equal:.8g}")
    assert abs(scaled_share - 1) < 0.003
    assert abs(cost - 1) < 0.003


if __name__ == "__main__":
    main()
