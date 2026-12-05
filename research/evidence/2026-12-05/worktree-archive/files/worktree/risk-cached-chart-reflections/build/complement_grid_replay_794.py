
from fractions import Fraction as F
from random import Random
from subprocess import check_output
from time import perf_counter
import runpy
from typing import cast
import pytest
from tools.risk_research import overlapping_chart_budgets as c

sha = "79465e0a6e8f1a5adb8469e9c80ee71cca324473"
path = "tools/risk_research/overlapping_chart_budgets.py"
s = check_output(["git", "show", f"{sha}:{path}"]).decode()
body = s[s.index("def _chart_family_grid_total("):s.index("def _chart_family_column_groups(")]
base = dict(vars(c))
exec(body, base)
original = base["_chart_family_grid_total"]

def comparison(a, b, left, right, other_a, other_b):
    lw = (left.bit_length() + 63) // 64
    rw = (right.bit_length() + 63) // 64
    raw = a * rw + b * lw
    complement = other_a * rw + other_b * lw
    return (complement, True) if complement < raw else (raw, False)

overlay = body.replace("    comparison_work =", """    available_gap = available_den - available_rem
    available_gap_words = (available_gap.bit_length() + 63) // 64
    comparison_work =""", 1)
overlay = overlay.replace(
    "                if den == required_den:",
    """                gap = den - remainder
                gap_words = (gap.bit_length() + 63) // 64
                if den == required_den:""",
    1,
)
start = overlay.index("                work = (")
stop = overlay.index("                # Keep the unshifted scheduling", start)
overlay = overlay[:start] + """                work, use_gap = comparison(
                    remainder_words, knot_remainder_words, left, right, available_gap_words, gap_words
                )
                unshifted_charge = work
                already_reduced = den == required_den or den == speculative_den
                if not already_reduced:
                    unshifted_charge, _ = comparison(
                        remainder_words, knot_remainder_words, available_den, den, available_gap_words, gap_words
                    )
""" + overlay[stop:]
overlay = overlay.replace(
    "remainder_words + knot_remainder_words > comparison_work",
    "min(remainder_words + knot_remainder_words, available_gap_words + gap_words) > comparison_work",
)
start = overlay.index("                        work = (")
stop = overlay.index("                        unshifted_charge = work", start)
overlay = overlay[:start] + """                        work, use_gap = comparison(
                            remainder_words, knot_remainder_words, left, right, available_gap_words, gap_words
                        )
""" + overlay[stop:]
overlay = overlay.replace(
    "                borrow = available_rem * right < remainder * left",
    """                meter.append((work, use_gap))
                borrow = gap * left < available_gap * right if use_gap else available_rem * right < remainder * left""",
)
raw = body.replace("                borrow = available_rem * right < remainder * left",
                   """                meter.append((work, False))
                borrow = available_rem * right < remainder * left""")
base_metered = dict(vars(c), meter=[])
exec(raw, base_metered)
variant = dict(vars(c), comparison=comparison, meter=[])
exec(overlay, variant)
optimized = variant["_chart_family_grid_total"]

def run(label, ks, available, grid):
    expected = sum(k.first_mass(available) * grid // 1 for k in ks)
    for name, ns in (("raw", base_metered), ("dual", variant)):
        ns["meter"].clear()
        t = perf_counter()
        result = ns["_chart_family_grid_total"](iter(ks), available, grid)
        duration = perf_counter() - t
        assert result is None or result == expected
        print(label, name, result, "seconds", round(duration, 6),
              "cost", sum(work for work, _ in ns["meter"]),
              "gap", sum(gap for _, gap in ns["meter"]), flush=True)

def four_geometry(a, s):
    u = 1 - F(1, a*s)
    d = 1 << 56
    xs = [F(3,4) + F(r,d) - F(1,p) for r,p in zip((14,12,9,5), (s,(a+2)*s,3*a*s,s))]
    return u, d, xs

a = (1 << 768000) - 1
s = 1 << 512000
u, d, xs = four_geometry(a,s)
lo = u - (F(3,4)+F(15,d)); hi = F(1,4)-F(2,d)
ks = [c._ChartFamilyKnot(lo,False), *[c._ChartFamilyKnot(x,True) for x in xs], c._ChartFamilyKnot(hi,False)]
run("four", ks, u, 1 << 130)

# The public grouping on this native geometry eliminates the artificial four-knot tie.
u, d, xs = four_geometry((1 << 7680) - 1, 1 << 5120)
z = F(0)
bs = [z, *reversed(xs), F(3,4)+F(15,d)]
rows = [(F(2),F(4)), *[(F(3),F(3))]*(len(bs)-1), (z,z)]
lower = [z]*(len(rows)-1)+[1-u]
upper = [F(1,4)-F(2,d), *[q-p for p,q in zip(bs,bs[1:])], 1-u]
untouched = c._chart_family_grid_total

def exercise(name, method, fn):
    calls = []
    with pytest.MonkeyPatch.context() as patch:
        def wrapped(knots, mass, grid):
            knots = tuple(knots)
            nonzero = [k for k in knots if k.reflected and k.mass.denominator != mass.denominator]
            v = method(iter(knots), mass, grid)
            calls.append((len(knots),len(nonzero),v is not None))
            return v
        patch.setattr(c, "_chart_family_grid_total", wrapped)
        t = perf_counter()
        result = fn(patch)
        print(name, method.__globals__ is variant, result, calls, round(perf_counter()-t,5), flush=True)

tests=runpy.run_path("tests/tools/risk_research/test_overlapping_chart_budgets.py")
for method in (original, optimized):
    exercise("four public", method, lambda _: c.minimum_chart_box_profile_counts(rows,[1,1],lower,upper,F(1,2),22))
    for key in (
        "test_chart_family_rounds_a_wide_two_endpoint_tie_on_the_public_path",
        "test_chart_family_retains_an_admissible_grid_mean_on_an_off_center_tie",
    ):
        exercise(key, method, tests[key])
assert c._chart_family_grid_total is untouched

rng = Random(84011)
lost, gained, checked, reverse = 0, 0, 0, 0
for _ in range(10000):
    bits = rng.randrange(10, 210)
    shift = rng.randrange(30, 500)
    odd = (1<<bits) + rng.choice((-1,1))
    A = odd<<shift
    avail = 1 - F(rng.randrange(1,20), A) if rng.randrange(2) else F(rng.randrange(1,A),A)
    grid = 1<<rng.randrange(1,130)
    native = []
    for i in range(rng.randrange(1,10)):
        den = rng.choice((A, A-1, 3*A, A<<1, A>>1, odd, 1<<shift, 5, 17))
        f = F(rng.randrange(den+1), den)
        if rng.randrange(2):
            f = (f.limit_denominator(64) - F(rng.randrange(1,20),den)) % 1
        if f < avail:
            native.append(c._ChartFamilyKnot(f,True))
    native.sort(key=lambda k:k.mass,reverse=True)
    budget = rng.randrange(5,700)
    reserve = rng.randrange(20,2400)
    for ns in (base,variant):
        ns["_CHART_FAMILY_GRID_COMPARISON_WORK"] = budget
        ns["_CHART_FAMILY_GRID_REDUCTION_WORK"] = reserve
    a0 = original(iter(native),avail,grid)
    a1 = optimized(iter(native),avail,grid)
    exact = sum((avail-k.mass)*grid//1 for k in native)
    assert a0 is None or a0 == exact
    assert a1 is None or a1 == exact
    lost += a0 is not None and a1 is None
    gained += a0 is None and a1 is not None
    checked += 1
    reverse += (a0 if a0 is not None else a1)==exact
    variant["meter"].clear()
print("seeded",checked,"unconditional lost/gained",lost,gained,"raw-first replay admissions",reverse,flush=True)
