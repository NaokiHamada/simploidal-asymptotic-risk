## Result

Compute the exact two-port cost of a path with varying demands using four endpoint-conditioned matching weights. Alternating intervals determine the sign of the interaction, and greedy reconstruction attains both the real and integral optima.

For odd paths, funded port floors and a single ordinary edge preserve the optimum. Even paths reduce to funded floors and one private vertex. Both operations can be combined over paths whose private vertices belong to only one path, with shared ports allowed. Caps at the largest original incident demand remain valid through compression.

## Verification

- Independently check 7,038 path states by enumerating matching classes and computing the exact private optimum by count dynamic programming.
- Check 150 mixed networks with parallel paths and common ports by enumerating port allocations with and without the original incident caps.
- Build the monograph with strict Sphinx LaTeX settings.

