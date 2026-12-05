## Summary

Bound the rational arithmetic of the optional two-family chart frontier before building cumulative masses and moments. The prefix denominators divide the square of a common denominator for the input chart scales and probability bounds. Larger inputs keep the existing exact separation path.

This ports the arithmetic guard from opthub-org/pytorch-bsf#814.

## Verification

- All 110 overlapping chart budget tests passed, and research mypy passed.
- A regression checks individually large entries and large combined denominators.
- In the 3,000-chart prime-denominator example, the exact allocation stayed at 837 and 849 rows while local runtime went from about 11.8 seconds to 0.72 seconds.
