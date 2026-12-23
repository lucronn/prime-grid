"""Check the information left by a single modular squaring and two Fourier readouts."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from math import gcd, prod
from pathlib import Path
import sys

from flint import acb, arb, ctx, fmpz


HERE = Path(__file__).resolve().parent
RANKING = HERE.parents[1] / "broad-screen" / "ranking.json"


def units(n):
    return [x for x in range(1, n) if gcd(n, x) == 1]


def roots(n):
    return [x for x in range(1, n) if x*x % n == 1]


def phase(xs, signed):
    """A sign mask with a cross term for two registers."""
    if not signed:
        return 1
    parity = sum((x ^ ((x >> 2) & x)).bit_count() for x in xs)
    if len(xs) == 2:
        parity += (xs[0] & xs[1]).bit_count()
    return (-1)**parity


def groups_of_squares(n, copies, signed, oriented):
    """Discarding the result sums amplitudes only within each square fiber."""
    labels = units(n)
    if oriented:
        labels = [x for x in labels if x < n-x]
    groups = defaultdict(list)
    for xs in product(labels, repeat=copies):
        key = tuple(x*x % n for x in xs)
        groups[key].append((xs, phase(xs, signed)))
    return groups.values(), len(labels)**copies


def walsh_checks(p, copies, signed):
    n = 2**p - 1
    size = 2**((p-1)*copies)
    groups, count = groups_of_squares(n, copies, signed, oriented=True)
    masses = [0]*size
    for group in groups:
        terms = [(sum(x << (i*(p-1)) for i, x in enumerate(xs)), s)
                 for xs, s in group]
        for k in range(size):
            amplitude = sum(s if (k & x).bit_count() % 2 == 0 else -s
                            for x, s in terms)
            masses[k] += amplitude**2
    assert sum(masses) == count*size

    # Independently reconstruct all coefficients using roots of 1 and CRT signs.
    oriented = [x for x in units(n) if x < n-x]
    signs = [h for h in roots(n) if h < n-h]
    coefficients = [0]*size
    for xs in product(oriented, repeat=copies):
        for hs in product(signs, repeat=copies):
            raw = [(x*h) % n for x, h in zip(xs, hs)]
            ys = tuple(min(y, n-y) for y in raw)
            mask = sum((x ^ y) << (i*(p-1)) for i, (x, y) in enumerate(zip(xs, ys)))
            coefficients[mask] += phase(xs, signed)*phase(ys, signed)
    assert coefficients[0] == count
    width = 1
    while width < size:
        for start in range(0, size, 2*width):
            for j in range(start, start+width):
                a, b = coefficients[j], coefficients[j+width]
                coefficients[j], coefficients[j+width] = a+b, a-b
        width *= 2
    assert masses == coefficients
    tv = Fraction(sum(abs(m-count) for m in masses), 2*count*size)
    if len(signs) == 1:
        assert tv == 0
    return dict(n=n, copies=copies, signed=signed, outputs=size, tv=str(tv))


def mask_checks(p):
    n = 2**p-1
    values = units(n)
    labels = [x for x in values if x < n-x]
    pairs = splits = 0
    for h in roots(n):
        d = n//gcd(h-1, n)
        e = n//d
        if d == 1 or d > e:
            continue
        splits += 1
        length = d.bit_length()
        assert e.bit_length()-1 == p-length
        raw, folded = Counter(), Counter()
        for x in labels:
            y = h*x % n
            z = x ^ y
            b = x & z
            a = x-b
            assert (2*b-z) % e == 0 and (2*a+z) % d == 0
            raw[z] += 1
            folded[x ^ min(y, n-y)] += 1
            pairs += 1
        for z, count in raw.items():
            w = z.bit_count()
            doubled = z | (z << p)
            assert all((doubled >> j) & (2**length-1) for j in range(p))
            assert w*length >= p
            determined = ((w*(p-length)+p-1)//p
                          + ((p-w)*(length-1)+p-1)//p)
            assert count <= 2**(p-determined)
        assert all(count == raw[z]+raw[n ^ z] for z, count in folded.items())
    return splits, pairs


def additive_checks(n, copies, signed):
    """Two ways to evaluate the distribution, using interval arithmetic."""
    size = n**copies
    labels = list(product(range(n), repeat=copies))
    groups, count = groups_of_squares(n, copies, signed, oriented=False)
    omega = [acb(0, 2*arb.pi()*i/n).exp() for i in range(n)]

    def dot(xs, ks):
        return sum(x*k for x, k in zip(xs, ks)) % n

    probabilities = []
    for ks in labels:
        mass = arb(0)
        for group in groups:
            amplitude = sum(s*omega[dot(xs, ks)] for xs, s in group)
            mass += amplitude.real*amplitude.real + amplitude.imag*amplitude.imag
        probabilities.append(mass / (size*count))
    assert abs(sum(probabilities)-1) < arb(2)**-100

    differences = Counter()
    supports = {}
    values = units(n)
    for hs in product(roots(n), repeat=copies):
        orders = tuple(n//gcd(h-1, n) for h in hs)
        assert orders not in supports
        local = Counter()
        for xs in product(values, repeat=copies):
            ys = tuple(h*x % n for h, x in zip(hs, xs))
            ds = tuple((x-y) % n for x, y in zip(xs, ys))
            local[ds] += 1
            differences[ds] += phase(xs, signed)*phase(ys, signed)
        assert len(local) == prod(int(fmpz(d).euler_phi()) for d in orders)
        assert len(set(local.values())) == 1
        supports[orders] = len(local)
    errors = [size*t-1 for t in probabilities]
    deviation = sum(error*error for error in errors) / size
    exact = Fraction(sum(x*x for x in differences.values()), count**2)-1
    cap = sum(Fraction(1, length) for length in supports.values())-1
    assert exact <= cap and (signed or exact == cap)
    assert abs(deviation-arb(exact.numerator)/exact.denominator) < arb(2)**-100
    return dict(n=n, copies=copies, signed=signed, outputs=size,
                chi_square=str(exact), cap=str(cap))


def bounds():
    lead = json.loads(RANKING.read_bytes())["leaders"][0]
    p, bits = lead["p"], lead["bits"]
    assert (p, bits) == (337223773, 84) and fmpz(p).is_prime()
    factors = p//bits
    assert factors < 2**(bits-2) and p > 2
    rate = arb(factors)/(2**bits-1)
    limits = {}
    for copies, upper in [(1, "2.28e-10"), (10**9, "7.21e-6")]:
        tv = ((rate*copies).exp()-1).sqrt()/2
        assert tv < arb(upper)
        limits[copies] = upper
    assert bits % 6 == 0
    euler_log2 = arb(factors)/(2**(bits//6)*arb(2).log())
    exponent = (arb(2)*(p+1)/3).sqrt()
    assert euler_log2 < arb("353.504") and exponent > arb("14993.86")
    assert 3 + euler_log2 - exponent < -14637
    # For t < 1/2, exp(t)-1 < 2t. Bound t by 2^30 times delta^2.
    assert 10**9 < 2**30 and 30-2*14637 < -1
    assert 30-2*14637+1-2 < -2*14622
    return dict(p=p, assumed_trial_bits=bits, max_distinct_prime_factors=factors,
                additive_tv_upper={str(k): v for k, v in limits.items()},
                walsh_log2_delta_upper=-14637, billion_copy_walsh_log2_tv_upper=-14622)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the initial calculation")
    ctx.prec = 192
    masks = [mask_checks(p) for p in range(3, 16)]
    walsh = [walsh_checks(p, m, signed)
             for m, largest in [(1, 11), (2, 6)] for p in range(3, largest+1)
             for signed in (False, True)]
    fourier = [additive_checks(n, m, signed)
               for m, sizes in [(1, [7, 9, 15, 21, 25, 35, 45, 63, 105]), (2, [15])]
               for n in sizes for signed in (False, True)]
    result = dict(bounds=bounds(), splits=sum(s for s, _ in masks),
                  mask_pairs=sum(c for _, c in masks), walsh=walsh, additive=fourier)
    path = HERE / "square_state.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["bounds"], result["splits"], result["mask_pairs"])
    print("Walsh outcomes", sum(r["outputs"] for r in walsh))
    print("Additive outcomes", sum(r["outputs"] for r in fourier))
    print([r for r in walsh if r["n"] == 2047])


if __name__ == "__main__":
    main()
