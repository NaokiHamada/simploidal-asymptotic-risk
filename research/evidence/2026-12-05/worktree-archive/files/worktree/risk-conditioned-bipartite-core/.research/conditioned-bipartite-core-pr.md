## Result

- Fix each core count in turn while solving its private bipartite components before the core cut.
- Use signed threshold increments to represent the resulting unary costs, including nonmonotone costs.
- Derive the real optimum by solving on the doubled count grid.

## Verification

- An independent rational min-cut implementation matched direct enumeration on 110 instances with heterogeneous prices and floors.
- A four-cycle core with a triangular attachment gives a nonmonotone unary cost and exact price 15.
- Passed native proof review and strict Sphinx LaTeX.

