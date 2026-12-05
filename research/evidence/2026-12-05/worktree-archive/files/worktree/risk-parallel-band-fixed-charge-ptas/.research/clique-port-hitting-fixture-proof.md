# Clique port hitting witness family

Use the same cyclic fixture specified in small-boundary-tight-cover-draft.rst,
with equal shore size s >= 3. Let q=floor(s/3). On the left-free side the
q triangles beginning at 0,3,...,3q−3 have disjoint port triples, so every
hit set has at least q vertices. Selecting those starts hits all triangles.
The only possible extra left-only triangle is at 3q when s mod 3 is nonzero;
it wraps through port 0 and is already hit.

On the right-free side the q triangles beginning at 1,4,...,3q−2 have
disjoint triples, including when the last wraps to 0 at s=3q: the preceding
triples start at 1 and omit 0. Selecting those starts hits all triangles
except possibly the extra start at 3q+1, present at s=3q+2; this wraps through
port 1 and is also hit. The corresponding four-clique port set always
contains the triangle port set, and pieces meeting both shores are
already hit by either fully chosen shore. Both shores therefore have
hitting optimum q.

The full vertex cover optimum is 6s+floor(s/3), and the public integer
increment is 15s+floor(s/3), since the same saturated dual establishes
the all-3/2 fractional optimum. With 72s floor rows the exact public
total is 87s+floor(s/3). This verifies even the larger scratch fixtures
without requiring exhaustive enumeration of their boundary masks.

Measured current production 371b31b794 admits the 28-hub s=14 case at
additional caps 214/213 on both original and Random(3) block labels,
with accepted total 1222. Discovery quotes from the direct graph replay
were 1480 and 1446 within 1680, and the full cover/recovery quotes were
8032 and 7998. The larger cases below are scratch results only. In
particular s=32 (64 hubs) gave 490/489 with total 2794; the prior public
route hit its work limit. The production scope remains above its old
26-hub limit through 28 hubs. The generic fallback handles shapes or
shore certificates that fail and keeps its original solve meter.

