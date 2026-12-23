"""Independent binary composition, census and timings for class_jump.py."""

from collections import Counter
from math import gcd, isqrt
from time import perf_counter

from binary_rank import timed
from class_jump import (ambiguity, decode_form, first_jumps, first_residue,
                        from_product, jump, locate_residue, tight_jumps, window)
from class_orbit import lifted_form, orbit, reduce_form
from dyadic import N_BITS, prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def bezout(a, b):
    """Return coefficients of gcd(a,b), allowing signed b and a positive."""
    g = gcd(a, b)
    y = pow(b // g, -1, a // g)
    return g, (g - y*b) // a, y


def compose(q, left, right):
    """Multiply two ideal bases and remove the content before reducing."""
    a, c = left[0], right[0]
    b, d = (left[1]-1)//2, (right[1]-1)//2
    common, x, y = bezout(a, c)
    content, z, w = bezout(common, b+d+1)
    constant = z*(x*a*d + y*c*b) + w*(b*d - q)
    lead = a*c // (content*content)
    root, rem = divmod(constant, content)
    assert not rem
    root %= lead
    last, rem = divmod(root*root + root + q, lead)
    assert not rem
    return reduce_form(lead, 2*root+1, last)


def binary_power(e, a, t):
    q = a << e
    form = 1, 1, q
    prime = 2, 1, q//2
    for bit in bin(t)[2:]:
        form = compose(q, form, form)
        if bit == "1":
            form = compose(q, form, prime)
    return form


def census():
    counts = Counter()
    examples = {}
    for e in range(3, 17):
        for a in range(3, 64, 2):
            q = a << e
            order, _, factor_found = orbit(q)
            counts["orders"] += 1
            width = e // (4*a.bit_length())
            end = 4*width*e
            cap = (3*e // (4*a.bit_length()) + 1)*e
            for name, hit, limit in (("jumps", first_jumps(e, a), end),
                                     ("residue", first_residue(e, a), cap)):
                assert hit == (order if order < limit else None), (e, a, order, hit)
                if hit:
                    counts[name] += 1
                    examples.setdefault((name, order % 2), (e, a, order))
                    assert ambiguity(e, a, hit) == factor_found
                    counts[name + " even"] += hit % 2 == 0
            for t in (3*width*e, 3*width*e + e//2, 7*e + a):
                form = jump(e, a, t)
                assert form == binary_power(e, a, t) == lifted_form(q, t)
                distance = decode_form(e, a, form)
                if distance is not None:
                    assert (t - distance) % order == 0
                    counts["decodable"] += 1
                counts["cross checks"] += 1
            if not width:
                continue
            counts["positive width"] += 1
            for center in (7*order, 13*order + (31*a + e) % order):
                expected = set(range(((center-width*e+order-1)//order)*order,
                                     center+width*e, order))
                assert window(e, a, center, binary_power) == expected
                counts["far occupied" if expected else "far empty"] += 1
    print("census", dict(counts), "examples", examples)


def tight_residue(e, a):
    """Use integer comparisons of the exact two bounds for this toy range."""
    q = a << e
    power = a
    top = 0
    while power < 1 << e:
        bits = e - power.bit_length()
        if bits < 1 or (power + (1 << (bits-1)))**2 >= q << (2*bits):
            break
        top += 1
        power *= a
    if not top:
        return None
    return locate_residue(e, a, top, e - (power // a).bit_length())


def extended():
    counts, examples = Counter(), {}
    primes = primes_through(1024)
    factors = []
    for e in range(3, 129):
        for a in range(3, 128, 2):
            counts["cases"] += 1
            for locate in (first_jumps, first_residue, tight_residue, tight_jumps):
                order = locate(e, a)
                if order is None:
                    continue
                counts[locate.__name__, order % 2] += 1
                examples.setdefault((locate.__name__, order % 2), (e, a, order))
                assert binary_power(e, a, order)[0] == 1
                assert all(binary_power(e, a, order // p)[0] != 1
                           for p, _ in factor(order, primes))
                if order % 2 == 0:
                    divisor = ambiguity(e, a, order)
                    assert divisor
                    if locate == tight_jumps:
                        value = (a << (e+2)) - 1
                        smallest = next(p for p in primes if value % p == 0)
                        factors.append((e, a, order, divisor, smallest))
    print("extended cases", dict(counts), "examples", examples)
    print("even jump hits: e, a, order, divisor, smallest prime", factors)


def reconstruction():
    valid, tested = {}, set()
    for e in range(3, 13):
        for a in range(3, 32, 2):
            powers = {a**q: q for q in range(1, 7)}
            for r in range(1, e):
                for u in range(1, 16, 2):
                    for v in range(-15, 16, 2):
                        norm = (u*u << r) - u*v + (a*v*v << (e-r))
                        if norm not in powers:
                            continue
                        key = e, a, powers[norm], u*v
                        tested.add(key)
                        if gcd(u, a) == 1 and (v - (u << r)) % a == 0:
                            valid.setdefault(key, set()).add(powers[norm]*e + r)
    for key in tested:
        order = from_product(*key)
        if order:
            assert binary_power(*key[:2], order)[0] == 1
            assert order in valid[key]
        else:
            assert key not in valid
    mixed = 0
    for p, q in ((3, 5), (5, 7), (7, 11)):
        a = p*q
        for e in range(a.bit_length(), 13):
            root = -p * pow(p, -1, q) % a
            form = reduce_form(a, 2*root+1, ((root*root+root) // a) + (1 << e))
            assert form[0] == a and decode_form(e, a, form) is None
            mixed += 1
    print("reconstruction keys, valid, mixed rejected", len(tested), len(valid), mixed)


def compare():
    times, tests, hits = Counter(), Counter(), Counter()
    available = Counter()
    with timed(times, "shared"):
        base = primes_through(64)
    with timed(times, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
    primes = primes_through(isqrt(127 << 19))
    for n in range(9, 20, 2):
        e = n - 2
        with timed(times, "shared"):
            pool = [k for k in range(7, 128, 6)
                    if gcd(n, *(power for _, power in factor(k, base))) == 1
                    and all(((k << n)-1) % p for p in base)]
        with timed(times, "TF997"):
            deeper = [k for k in pool if all(((k << n)-1) % p for p in extra)]
        with timed(times, "complete"):
            walked = [k for k in pool if orbit(k << e)[2] is None]
        picks = {"uniform": pool, "TF997": deeper, "complete": walked}
        for name, locate in (("jumps", first_jumps), ("residue", first_residue)):
            with timed(times, name):
                picks[name] = [k for k in pool if ambiguity(e, k, locate(e, k)) is None]
        correct = [k for k in pool if factor((k << n)-1, primes) == [((k << n)-1, 1)]]
        available["jumps"] += sum(e >= 4*k.bit_length() for k in pool)
        available["residue"] += sum(3*e >= 4*k.bit_length() for k in pool)
        assert all(tight_jumps(e, k) is None and tight_residue(e, k) is None for k in pool)
        for name, selection in picks.items():
            with timed(times, name):
                positives = [k for k in selection if prove(n, k)]
                assert all(replay(n, k) for k in positives)
            assert positives == correct
            hits[name] += len(positives)
            tests[name] += len(selection)
    for name in tests:
        print("method, tests, hits, seconds", name, tests[name], hits[name],
              times["shared"] + times[name])
    print("positive-width locators", dict(available))


def scaling():
    a = 2**28 - 1
    for e in (256, 512, 1024, 2048, 4096, 8192):
        center = 3*(e // (4*a.bit_length()))*e
        start = perf_counter()
        residue = first_residue(e, a)
        first = perf_counter()
        direct = [jump(e, a, t) for t in (center, center + e//2)]
        second = perf_counter()
        powered = [binary_power(e, a, t) for t in (center, center + e//2)]
        end = perf_counter()
        assert powered == direct
        if residue:
            assert jump(e, a, residue)[0] == 1
        print("e, residue, two jumps, two binary powers (seconds)",
              e, first-start, second-first, end-second)


def sensitivity():
    max_e = N_BITS + 26
    # Even the tightened width has 4Te < e²/log₂(a) + 2e.
    assert 2*max_e**2 + 6*max_e < 3 * 2**57
    assert 57 + 57 + 5 + 23 - 256 == -114
    print("conditional union exponent under a 256-bit log2 exponent floor", -114)


if __name__ == "__main__":
    census()
    extended()
    reconstruction()
    compare()
    scaling()
    sensitivity()
