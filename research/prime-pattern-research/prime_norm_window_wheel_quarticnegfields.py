"""Check uniform twist signs on pairs and triples of native quartic fields."""

from argparse import ArgumentParser
from collections import defaultdict
from decimal import Decimal, localcontext
from itertools import product
from math import lcm, prod

from flint import fmpz, nmod_poly

from prime_norm_window_wheel_quarticrecheck import widths
from prime_norm_window_wheel_quarticwide import bounds_for, m, q


PRIMARY_ORDER = 2*m.SHORT
JOINT_ORDER = lcm(PRIMARY_ORDER, 2*m.WIDE)
MAX_STEPS = 40_000
TRIPLE_ORDER = 1 << 32


def scan(order, rows, count, target, steps):
    """Keep the largest primes giving the target character at every signed root."""
    top = (1 << 64)//order
    active = set(rows)
    fields = defaultdict(list)
    primes = checks = 0
    for step in steps:
        p = order*(top-step)-1
        if not fmpz(p).is_prime():
            continue
        primes += 1
        x = nmod_poly([0, 1], p)
        for v in tuple(active):
            checks += 1
            polynomial = nmod_poly([1, 0, v % p, 1, 1], p)
            character = pow(x, (p-1)//2, polynomial)
            if character.degree() != 0:
                continue
            t = target if int(character[0]) == 1 else -target
            assert int(character[0]) == (target*t) % p
            selected = fields[v, t]
            if len(selected) == count:
                continue
            roots = sorted(int(r) for r, _ in polynomial.roots())
            assert len(set(roots)) == 4
            selected.append((p, roots))
            if len(selected) == len(fields[v, -t]) == count:
                active.remove(v)
        if not active:
            break
    print("order, steps, primes, polynomial checks", order, step-steps.start+1, primes, checks)
    if active:
        raise RuntimeError(f"uncovered signed rows: {sorted(active)}")
    return fields


def catalog(order, rows):
    assert order % PRIMARY_ORDER == 0
    return scan(order, rows, 2, -1, range(MAX_STEPS))


def positive_triples(rows):
    return scan(TRIPLE_ORDER, rows, 3, 1, range(2, 1 << 16))


def endpoints(v, t, length):
    first = q.START + (q.high_sign(v, q.START % 2) != t)
    last = q.START+length-1
    last -= q.high_sign(v, last % 2) != t
    assert first <= last and (last-first) % 2 == 0
    return first, last


def verify_fields(fields, order, rows):
    lengths = (m.SHORT, m.WIDE) if order % JOINT_ORDER == 0 else (m.SHORT,)
    generators = {}
    twists = 0
    assert set(fields) == set(product(rows, (-1, 1)))
    for (v, t), pair in sorted(fields.items()):
        assert len(pair) == 2 and pair[0][0] > pair[1][0]
        first, last = endpoints(v, t, rows[v])
        for p, values in pair:
            if p not in generators:
                assert p < 2**64 and (p+1) % order == 0
                # Since p = 3 mod 4, each strong test has one odd-exponent step.
                assert all(pow(a, (p-1)//2, p) in (1, p-1)
                           for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37))
                generators[p] = q.exact_root(p, order, (2, 3))
            for root in values:
                x = t*root % p
                assert (x**4+t*x**3+v*x*x+1) % p == 0
                assert pow(x, (p-1)//2, p) == p-1
                for a, n in product((first, last), lengths):
                    h, zeta, sign = q.twist(p, generators[p], order, n, a, x)
                    assert sign == 1
                    assert q.old.mul((h[0], -h[1]), zeta, p) == h
                    twists += 1
    print("distinct primes, minimum prime, verified endpoint twists",
          len(generators), min(generators), twists)


def capacity_check(fields, rows):
    capacities = {}
    losses = {}
    for v, length in rows.items():
        bounds = bounds_for(v, q.IDENTITY)
        for t in (-1, 1):
            pair = fields[v, t]
            capacity = prod(p for p, roots in pair)
            capacities[v, t] = capacity
            first, last = endpoints(v, t, length)
            assert m.cycle(m.WIDE, 2*last)*max(s for s, _, _ in bounds) < capacity
            if m.range_test(capacity, last, bounds, 6) < 1:
                continue
            # Find the first admissible endpoint stepping back on this parity.
            lo, hi = 0, (last-first)//2+1
            while hi-lo > 1:
                mid = (hi+lo)//2
                if m.range_test(capacity, last-2*mid, bounds, 6) < 1:
                    hi = mid
                else:
                    lo = mid
            losses[v, t] = hi
    print("minimum product / 2^128", Decimal(min(capacities.values()))/2**128)
    print("signed rows, deficient, lost positions, largest loss",
          len(capacities), len(losses), sum(losses.values()), max(losses.values(), default=0))
    return losses


def tf17_losses(losses, rows):
    primes = q.primes_to(1 << 17)
    count = 0
    for (v, t), missing in losses.items():
        _, last = endpoints(v, t, rows[v])
        for a in range(last, last-2*missing, -2):
            for p in primes:
                x = pow(2, a, p)
                if (x**4+t*x**3+v*x*x+1) % p == 0:
                    break
            else:
                count += 1
    return count


def check_digit_reduction(primes):
    """Exercise the unsigned carry and borrow corrections at each transition."""
    word = 1 << 64
    mask = word-1
    checks = 0
    for p in primes:
        k = (mask-p)//TRIPLE_ORDER
        gap = 1+k*TRIPLE_ORDER
        assert p+gap == word
        for hi in (-65536, -32768, -1, 0, 1, 32768, 65535):
            magnitude = gap*abs(hi)
            assert magnitude < p and mask+magnitude < 2*p
            # Probe either side of the word boundary and the modular correction.
            transitions = (0, p, -hi*gap, p-hi*gap)
            probes = {(edge-delta) & mask for edge in transitions for delta in (0, 1)}
            for low in probes:
                if hi < 0:
                    z = (low-magnitude) & mask
                    if low < magnitude:
                        z -= gap
                else:
                    z = (low+magnitude) & mask
                    if z < low:
                        z += gap
                if z >= p:
                    z -= p
                assert z == (hi*word+low) % p
                checks += 1
    return checks


def check_triples():
    from prime_norm_window_wheel_quartictriple import N, END, ROWS, triangle

    assert len(ROWS) == 159 and N == 1 << 20
    fields = positive_triples(ROWS)
    assert set(fields) == set(product(ROWS, (-1, 1)))
    generators = {}
    capacities = {}
    twists = 0
    for (v, t), records in sorted(fields.items()):
        primes = [p for p, _ in records]
        assert len(primes) == 3 and primes == sorted(set(primes), reverse=True)
        capacity = prod(primes)
        capacities[v, t] = capacity
        cap = max(triangle(q.row(w, t, v)) for w in q.IDENTITY)
        assert cap*m.cycle(N, 2*END)+primes[0]*primes[1] < capacity//2
        for p, roots in records:
            if p not in generators:
                assert (TRIPLE_ORDER-1)**2 > p and (p+1) % TRIPLE_ORDER == 0
                generators[p] = q.exact_root(p, TRIPLE_ORDER, (2,))
            for r in roots:
                x = t*r % p
                assert (x**4+t*x**3+v*x*x+1) % p == 0
                assert pow(x, (p-1)//2, p) == 1
                for a in (q.START, END):
                    h, _, sign = q.twist(p, generators[p], TRIPLE_ORDER, N, a, x)
                    assert sign == 0 and h[1] == 0
                    twists += 1
    smallest = min(generators)
    largest = ((1 << 64)-1-smallest)//TRIPLE_ORDER
    print("signed triples, distinct primes, endpoint twists", len(fields), len(generators), twists)
    print("largest k, limiting rows", largest,
          [row for row, records in fields.items() if records[-1][0] == smallest])
    print("minimum product / 2^192", Decimal(min(capacities.values()))/2**192)
    print("largest absolute digit adjustment", (largest*TRIPLE_ORDER+1)*2**16)
    print("unsigned digit probes", check_digit_reduction(generators))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--triple", action="store_true", help="Only check the 2^20 three-field plan")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 60
        if args.triple:
            check_triples()
            raise SystemExit
        panel = widths()
        assert PRIMARY_ORDER == 3 << 20
        assert JOINT_ORDER == 27 << 20
        for order in (3 << 33, PRIMARY_ORDER, JOINT_ORDER):
            fields = catalog(order, panel)
            verify_fields(fields, order, panel)
            lost = capacity_check(fields, panel)
            if order == 3 << 33:
                print("TF17 losses", tf17_losses(lost, panel))
            else:
                assert not lost
