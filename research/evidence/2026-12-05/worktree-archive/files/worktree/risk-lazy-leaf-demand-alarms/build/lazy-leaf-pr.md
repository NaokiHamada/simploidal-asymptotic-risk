## Result

- Combine the leaf demands at one attachment by their maximum when row prices are one.
- Use lazy edge alarms to keep residual demands exact without rescanning every surviving edge at a shifted attachment. A surviving alarm reduces the positive residual by at least half.
- Show that disconnected demand components admit independent normalization and solver choices.

## Verification

- All 21 focused graph tests and 146 tests across the two related research modules passed.
- Independent verification covered 700 small graphs and 4,096 four-vertex demand assignments.
- The type check and strict Sphinx LaTeX build passed.
