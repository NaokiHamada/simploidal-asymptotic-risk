from fractions import Fraction as Q
from directed_oracle import exact

for reversed_capacity in (0, 1):
    for scale in (Q(1), Q(1, 3)):
        data = [(3, 3, 1, 0), (1, 1, 0, 0), (1, 1, 0, 0), (2, 2, 0, 1)]
        data = [tuple(scale * x for x in m) for m in data]
        caps = {(0, 1): scale, (1, 2): scale, (2, 0): scale,
                (0, 3): scale, (3, 0): scale}
        if reversed_capacity:
            caps[1, 0] = scale
        fee = Q(7, 5)
        # Label 2 forces cycle reservations in either support. In the attached
        # tree at label 0 the root can carry load one or two, but the closed
        # leaf needs two while the parent-edge cap is one. Omitting the bound
        # on this edge gives the zero-fee witness at load two.
        assert exact(data, caps, (None, None, None, fee)) == fee
        assert exact(data, caps, (None, None, None, None)) is None
        caps[0, 3] = caps[3, 0] = 2 * scale
        assert exact(data, caps, (None, None, None, fee)) == 0

print("Four exact tests (one-way or reciprocal block, integer or rational): clipped root tree requires payment 7/5; uncapped gives zero")
