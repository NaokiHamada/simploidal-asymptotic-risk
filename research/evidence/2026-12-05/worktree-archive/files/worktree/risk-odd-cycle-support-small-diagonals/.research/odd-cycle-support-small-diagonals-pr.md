## Result

In reciprocal clone transport with equal integer margins and paid increments at most two, each feasible fixed mode has a symmetric witness whose nonintegral edges are vertex-disjoint odd cycles. The proof cancels even cycles and any two edge-disjoint odd cycles meeting at a vertex by alternating half-unit adjustments.

Search over these cycle collections gives an exact algorithm parameterized by the number of simple odd cycles. A supplied odd-cycle transversal bounds the number of cycles in one collection, so fixed transversal size also suffices on supports with polynomially many odd cycles. In particular, a cactus can have arbitrarily many even cycle blocks while a bounded number of odd blocks guarantees polynomial time.

The corollary `cor-finite-design-odd-cycle-support-small-diagonals` includes a polynomial-delay odd-cycle listing proof using prescribed-parity paths along the block-cut tree.

## Validation

- The independent replay compared 170 odd-cycle listings and 1,548 simple-path parity queries against exhaustive enumeration. It includes bridge, triangle, and mixed-block routes and a cactus with 34 even blocks and three odd blocks.
- A separate reciprocal clone replay checked 1,000 fixed modes over 171 instances against the restricted disjoint-odd-cycle search, including the two odd cycles meeting at a common vertex.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `549ec2ac555c30019386c4b4c394a3f801ea7666`. The review found no defects and checked unique odd-cycle enumeration on all 1,024 simple graphs on five vertices.
