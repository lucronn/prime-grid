"""Adaptive column limits for the fixed shift-four generalized Fermat inventory."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import gcd, prod

from flint import arb, ctx, fmpz
from gmpy2 import jacobi

import gfn_wave_selberg as selberg
from gfn_quarter_grh import kernel


A = 1 << 24
START = 1 << 55
K = 13 << 56
YEAR = 31_557_600


def finite_policies():
    """Compare literal stopping and all-miss slates under correlated column hits."""
    rows = (0, 1, 2)
    moduli = (5, 7, 11)
    edges = ((0, 1), (1, 2), (2, 0))
    gates = {}
    for outcome in product(range(3), repeat=3):
        probability = F(1)
        strikes = []
        for gate, item in enumerate(outcome):
            k = moduli[gate]
            probability *= F(k-2 if item == 0 else 1, k)
            strikes.append(-1 if item == 0 else edges[gate][item-1])
        gates[outcome] = probability, tuple(strikes)
    assert sum(p for p, _ in gates.values()) == 1
    marginal = F(1, 7)
    rates = [marginal/prod(F(k-1, k) for edge, k in zip(edges, moduli, strict=True) if row in edge)
             for row in rows]
    terminal = []
    for flags in product((False, True), repeat=3):
        weight = prod(v if hit else 1-v for v, hit in zip(rates, flags, strict=True))
        terminal.append((weight, flags))
    policies = leaves = cases = changed = stopped = 0
    for initial, order, branches in product(rows, permutations(rows), product((1, 2), repeat=3)):
        slates = defaultdict(F)
        for condition, (probability, strikes) in gates.items():
            first = next(i for i in order if i != strikes[initial])
            second_gate = (initial+branches[condition[initial]]) % 3
            blocked = (first, strikes[initial], strikes[second_gate])
            second = next((i for i in order if i not in blocked), None)
            slate = (first,) if second is None else (first, second)
            unseen = 3-initial-second_gate
            leaf = (strikes[initial], second_gate, strikes[second_gate], slate, unseen)
            for weight, flags in terminal:
                winners = {row for row in rows if flags[row] and row not in strikes}
                # Run the real stopping rule without using the hypothetical second action.
                chosen = next(row for row in order if row != strikes[initial])
                found = chosen in winners
                stopped += found
                if not found:
                    query = (initial+branches[condition[initial]]) % len(moduli)
                    eligible = set(rows)-{chosen, strikes[initial], strikes[query]}
                    next_row = next((row for row in order if row in eligible), None)
                    found = next_row in winners
                assert found == any(i in winners for i in slate)
                if found:
                    slates[leaf] += probability*weight
                cases += 1
        assert len(slates) == 9
        for (hit1, j, hit2, slate, unseen), mass in slates.items():
            def chance(gate, hit):
                k = moduli[gate]
                return F(k-2 if hit == -1 else 1, k)

            actual = mass/(chance(initial, hit1)*chance(j, hit2))
            miss = F(1)
            for row in slate:
                survivor = row != hit1 and row != hit2
                lift = prod(F(moduli[g], moduli[g]-1) for g in (initial, j) if row in edges[g])
                miss *= 1-marginal*lift*survivor
            difference = abs(actual-(1-miss))
            assert difference <= F(1, moduli[unseen]**2)
            changed += difference > 0
            leaves += 1
        policies += 1
    assert changed and 0 < stopped < cases
    print("Policies, hidden outcomes, transcripts, nonzero dependence, early stops",
          policies, cases, leaves, changed, stopped)

    # Without binary feedback the next index can reveal an unseen positive.
    assert 1-F(9, 10)**2 < F(1, 2) < 1-F(9, 10)**10
    # Two different rates can meet the same marginal floor.
    assert F(1, 10) < F(1, 2) and 1-F(1, 2)**2 > F(1, 2)


def feedback_controls():
    """Count adaptive trees including stop and full disclosure at each node."""
    k = 7
    independent = {bits: (k-1)**bits.count(False) for bits in product((False, True), repeat=3)}
    for name, strikes in (
        ("exclusive", [(x == 0, x == 1, x == 2) for x in range(k)]),
        ("pairwise", [(x == 0, y == 0, (x+y) % k == 0) for x, y in product(range(k), repeat=2)]),
    ):
        actual = Counter(strikes)
        scale = k**3//len(strikes)
        for i in range(3):
            assert sum(bits[i] for bits in strikes)*k == len(strikes)
            for j in range(i):
                pair = sum(bits[i] and bits[j] for bits in strikes)
                assert pair*k*k <= len(strikes)
                assert (pair*k*k == len(strikes)) == (name == "pairwise")

        def trees(prefix, remaining):
            def matches(bits):
                return all(bits[row] == hit for row, hit in prefix)

            outcomes = [bits for bits in independent if matches(bits)]
            mass = scale*sum(actual[bits] for bits in outcomes)
            other = sum(independent[bits] for bits in outcomes)
            gap = abs(mass-other)
            # Conditional completion uses the original distribution in either
            # world. On an impossible prefix choose any matching completion.
            if mass:
                recovered = sum(abs(scale*actual[b]*(mass-other)) for b in outcomes)
                assert recovered == gap*mass
            else:
                assert outcomes and gap == other
            counts = Counter({gap: 2})
            for row in remaining:
                rest = remaining-{row}
                miss = trees(prefix+[(row, False)], rest)
                hit = trees(prefix+[(row, True)], rest)
                for left, a in miss.items():
                    for right, b in hit.items():
                        counts[left+right] += a*b
            return counts

        for depth in (1, 2, 3):
            gaps = trees([], set(range(depth)))
            maximum = F(max(gaps), 2*k**3)
            assert maximum <= F(depth*(depth-1), k**2)
            if name == "pairwise":
                assert (maximum > 0) == (depth == 3)
            print(name, "rows, trees, maximum variation", depth, sum(gaps.values()), maximum)

    # One winning node, uniformly distributed on a complete binary tree.
    for height in range(1, 9):
        for winner in range(1, 2**height):
            node = 1
            for bit in bin(winner)[3:]:
                node = 2*node+int(bit)
            assert node == winner and node.bit_length() <= height


def residue_controls():
    classes = prime_checks = panels = 0
    for shift, d in product((8, 16, 32), (1, 3, 5, 7, 15, 21, 35)):
        allowed = 0
        for k in range(2*d):
            q = 1+shift*k
            if gcd(d, q) == 1:
                allowed += jacobi(q, d) == (-1)**k
                classes += 1
        assert allowed == sum(gcd(i, d) == 1 for i in range(d))
        compatible = []
        for k in range(128, 2048):
            q = 1+shift*k
            if fmpz(q).is_prime():
                predicted = jacobi(q, d) == (-1)**k
                assert predicted == (jacobi(2*d, q) == (-1)**k)
                prime_checks += 1
                if predicted:
                    compatible.append(k)
        for count in (1, 4, 16, 64):
            selected = compatible[:count]
            direct = sum(F(1, k) for k in selected)
            # Integrate the finite staircase exactly, including its last ray.
            integral = sum(i*(F(1, a)-F(1, b))
                           for i, (a, b) in enumerate(zip(selected, selected[1:]), 1))
            integral += F(len(selected), selected[-1])
            assert integral == direct
            correction = sum(F(1, 2*k*(k-1)) for k in selected)
            assert correction <= F(1, 2*127)
            panels += 1
    print("Reduced classes, prime checks, reciprocal panels", classes, prime_checks, panels)


@cache
def first_integral(start, intervals):
    """Bound the early part of the integral over the selected progression."""
    log2 = arb(2).log()
    r = arb(2*selberg.LAST_D).log()/log2
    bits = arb(start).log()/log2
    if not intervals:
        return 4*(2*r/bits).log()
    assert bits+12 < 2*r
    width = arb(12)/intervals
    charge = 4*(2*r/(bits+12)).log()
    for j in range(1, intervals+1):
        fraction = 1-arb(2)**(-j*width)
        first = bits+(j-1)*width+fraction.log()/log2
        assert A*fraction > 1 and first > 0
        charge += 4*fraction*(1+width/first).log()
    return charge


def sieve_exposure(h, method, intervals):
    """Layer-cake integral for a budget of 2^h, including the free earlier interval."""
    archive = method in ("archive", "signed archive")
    start = K if archive else START
    split = h+12
    if method in ("signed", "signed archive"):
        charge = selberg.integral(start, intervals, split)
    else:
        r = arb(2*selberg.LAST_D).log()/arb(2).log()
        assert 2*r < split
        charge = first_integral(start, intervals)+2*((split-r)/r).log()
    early = arb(".11846039550956") if archive else arb(0)
    tail = arb(2)**-12
    if not archive:
        tail += K*arb(2)**(-split)
    return early+(1+1/arb(start))*charge+tail+1/arb(2*(START-1))


def grh_error():
    """Use the earlier kernel and exterior rather than interior ramps."""
    eta = arb(".00036")
    coefficient = kernel(eta, A)
    extra = (arb(1)/2+arb(1)/A)/(START-1)
    for v in (79*arb(2).log()-eta, 256*arb(2).log()):
        extra += A*coefficient*(-v/2).exp()/v
        extra += A*(-v).exp()/(v*(1-(-2*v).exp()))+eta/(2*v)
    assert extra < arb(".000060")
    print("Exterior ramps, zeros, local correction", extra.str(16))


def exposure(h, method, intervals):
    if method == "GRH":
        assert h+47 >= 256
        return (arb(h+47)/79).log()+arb(".000060")+arb(2)**-23
    if h is None:
        return arb(".11846039550956")+1/arb(2*(START-1))
    return sieve_exposure(h, method, intervals)


def row_ceiling(h, method, rho, intervals):
    rate = arb("1.781072417990198")*79*rho/332_192_807
    lifted = rate*exposure(h, method, intervals).exp()
    assert 0 < lifted < 1
    return lifted


def chance(h, method, rho, jobs, intervals=0, feedback=False):
    lifted = row_ceiling(h, method, rho, intervals)
    multiplier = jobs*(jobs-1) if feedback else 1
    return 1-(1-lifted)**jobs+arb(256*multiplier)/(K-1)


def crossing(method, rho, jobs, intervals=0, feedback=False):
    def ceiling(h):
        return chance(h, method, rho, jobs, intervals, feedback)

    lower, upper = (256, 10_000_000) if method == "GRH" else (80, 15000)
    half = arb(1)/2
    while upper-lower > 1:
        mid = (lower+upper)//2
        if ceiling(mid) < half:
            lower = mid
        else:
            upper = mid
    before = ceiling(lower)
    after = ceiling(upper)
    assert before < half < after
    # Sum contributions on disjoint cost intervals over the last 32 powers of two.
    truncated = sum((half-ceiling(lower-j))*arb(2)**(-j-1) for j in range(32))
    expected = lower+truncated.log()/arb(2).log()
    print(method, rho.str(4), jobs, lower, before.str(15), after.str(15), "mean log2 >", expected.str(12))
    return lower


def study():
    optimistic = 332_192_433*arb(".00648008869930816857")
    assert 14*optimistic < YEAR < 15*optimistic
    print("Seconds per full job, primary with/without replay", optimistic.str(18), 13, 14)
    grh_error()
    for method in ("archive", "BT", "GRH"):
        for jobs, density in ((14, arb(1)), (13, arb(1)), (14, arb(".99"))):
            h = crossing(method, density, jobs)
            if jobs == 14 and density == 1:
                assert h == {"archive": 7750, "BT": 6981, "GRH": 9_008_883}[method]
            intervals = 0 if method == "GRH" else 192
            print("Interval refinement with row feedback", intervals)
            refined = crossing(method, density, jobs, intervals, True)
            assert refined >= h
            if jobs == 14 and density == 1:
                assert refined == {"archive": 8109, "BT": 7332, "GRH": 9_008_883}[method]
            assert chance(refined+1, method, density, jobs, intervals) > arb(1)/2
            if method != "GRH":
                signed = "signed archive" if method == "archive" else "signed"
                limit = crossing(signed, density, jobs, intervals, True)
                assert limit > refined and chance(limit+1, signed, density, jobs, intervals) > arb(1)/2
                if jobs == 14 and density == 1:
                    assert limit == (12565 if method == "archive" else 11742)
    half = arb(1)/2
    for h in (None, 80, 128, 256, 512, 1000, 2000, 4096, 6000):
        p = chance(h, "signed archive", arb(1), 14, 192, True)
        bits = 0
        while 2**bits*p < half:
            bits += 1
        info = ((half/p).log()+(half/(1-p)).log())/(2*arb(2).log())
        print("Columns h, gross, message bits, information bits", h, p.str(14), bits, info.str(12))
    for jobs, symbols in ((14, 2), (13, 3)):
        nominees = sum(symbols**j for j in range(jobs))
        ceiling = chance(None, "signed archive", arb(1), nominees, 192, True)
        assert ceiling < half
        print("Jobs, symbols, nominees, feedback ceiling", jobs, symbols, nominees, ceiling.str(15))
    for h in (4096, 7750, 9_000_000):
        print("GRH", h, chance(h, "GRH", arb(1), 14).str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the exact controls and interval checks")
    with ctx.workprec(224):
        finite_policies()
        feedback_controls()
        residue_controls()
        selberg.finite_weights()
        selberg.certify_constants()
        study()
