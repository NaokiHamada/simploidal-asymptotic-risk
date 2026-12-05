Use exact integer updates for the two-face chart dominance index when the optional capacities lie on a common probability grid.

- Accumulate integer chart counts for equal capacities or integer grid units for a bounded common denominator.
- Keep exact rational updates when a common denominator would be too large.
- Skip the prefix sort for distinct two-face profiles with equal coefficient totals.
- Document the scaling argument and cover grids whose common denominator is absent from the input.

Validation: 109 overlapping chart budget tests passed before the base update. The 3,203-chart regression asserts all dominated caps are exactly zero on a common grid whose reduced denominators are only 4, 6, and 3.
