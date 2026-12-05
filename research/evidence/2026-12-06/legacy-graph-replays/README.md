# Legacy graph-design research replays

This local snapshot preserves 60 Python sources, 12 Markdown notes, and eight logs from 12 standalone scratch directories formerly at the top level of `Documents/git`. The experiments concern fixed-charge allocation, graph transport, and combinatorial certificates. The three manuscript packages carry their own independent replays.

The source directory names and file bytes are preserved in `snapshot/`. The original checkouts or source commits for the scratch files were not uniformly recorded. The base of this archive branch is the research monograph at `9bfa6eabae61ade10224245f46c71907f339becd`; it is the destination baseline rather than historical provenance for the scratch files. Use `SHA256SUMS.txt` to identify the captured files. Python bytecode caches were omitted.

All 60 Python sources parsed with Python 3.12.4. For a representative replay, change to the script's directory under `snapshot/` and run `python -B <script-name>`. The preserved logs are historical outputs. The following spot checks were run on the captured source.

- `risk-cactus-fixed-charge-scratch/check_cactus_fixed_charge.py` passed: 170 arbitrary symmetric graph families: bridge intervals pairwise overlap; 65 cactus profiles and recovered flows match exact subset/flow
- `risk-pseudoforest-fixed-charge-scratch/check_pseudoforest_fixed_charge_fptas.py` passed: 124 exact pseudoforests, two FPTAS tolerances and integer budget kernel: infeasible/zero/positive [54, 47, 23]
- `risk-theta-fixed-charge-scratch/check_theta_fixed_charge.py` passed: 110 fixed-upper paths (12462 port pairs, 55 extra cap splits), 28 nested-band paths (1504 port pairs), and 32 exact theta minima plus 96 budget probes passed
