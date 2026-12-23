"""Read both outputs of a one-square quantum experiment on odd semiprimes."""

from collections import defaultdict
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import sys

from flint import acb, arb, ctx, fmpz

from square_state import RANKING, roots, units


HERE = Path(__file__).resolve().parent


def cosine_sign(t, n):
    return -1 if n < 4*(t % n) < 3*n else 1


def recover(n, choose):
    """Use the optimal decision only at squares of powers of two."""
    width = n.bit_length()
    prefix = 0
    for j in range(width-1):
        t = 1 << j
        combined_sign = 1 if choose(t*t % n) else -1
        changed = combined_sign*cosine_sign(t, n) < 0
        prefix = 2*prefix + ((prefix & 1) ^ changed)
    # The first bit of h/n is 0 for the smaller representative.
    return (prefix*n + (1 << width)-1) >> width


def norm_squared(z):
    return z.real*z.real + z.imag*z.imag


def transform(n, labels):
    amplitudes = [acb(0) for _ in range(n)]
    for x in labels:
        amplitudes[x] = acb(1)
    return acb.dft(amplitudes)


def decimal(value):
    """The whole interval must round to the same 12-place decimal."""
    scaled = (value*10**12 + arb("0.5")).floor().unique_fmpz()
    assert scaled is not None
    return f"{int(scaled)//10**12}.{int(scaled)%10**12:012d}"


def check(q, r):
    n = q*r
    assert 2 < q < r and fmpz(q).is_prime() and fmpz(r).is_prime()
    opposite = roots(n)
    h = min(set(opposite) - {1, n-1})
    assert len(opposite) == 4
    # Construct conditional distributions from literal square fibers.
    fibers = defaultdict(list)
    for x in units(n):
        fibers[x*x % n].append(x)
    decisions = {}
    tv = gap = arb(0)
    outcomes = 0
    # Multiplying k by any unit root of y reduces the law to y=1.
    # Use every y for small n and one representative at n=2047.
    rows = list(fibers) if n < 2047 else [1]
    for y in rows:
        xs = fibers[y]
        full = transform(n, xs)
        pairs = [transform(n, [x, n-x]) for x in xs if x < n-x]
        assert len(xs) == 4 and len(pairs) == 2
        true_mass = base_mass = arb(0)
        for k in range(n):
            actual = norm_squared(full[k])/(4*n)
            reference = sum(norm_squared(pair[k]) for pair in pairs)/(4*n)
            true_mass += actual
            base_mass += reference
            difference = actual-reference
            t = k*xs[0] % n
            z = k*k*y % n
            prediction = (2*arb.pi()*t/n).cos()*(2*arb.pi()*(h*t % n)/n).cos()
            assert abs(n*difference - 2*prediction) < arb(2)**-100
            assert difference > 0 or difference < 0
            positive = difference > 0
            assert decisions.setdefault(z, positive) == positive
            assert positive == (cosine_sign(t, n)*cosine_sign(h*t, n) > 0)
            tv += abs(difference)/(2*len(rows))
            if positive:
                gap += difference/len(rows)
            outcomes += 1
        assert abs(true_mass-1) < arb(2)**-100 and abs(base_mass-1) < arb(2)**-100
    assert tv > arb("0.25") and abs(tv-gap) < arb(2)**-100

    # Feed only the learned sign table to each decoder.
    recovered = recover(n, decisions.__getitem__)
    assert recovered == h
    signs = [acb(-1 if decisions[t*t % n] else 1) for t in range(n)]
    frequencies = acb.dft(signs)
    target = {(s*(1+v*h)) % n for s in (-1, 1) for v in (-1, 1)}
    assert len(target) == 4 and all(1 < gcd(a, n) < n for a in target)
    on_target = sum(norm_squared(frequencies[k]) for k in target) / (n*n)
    split = sum(norm_squared(z) for k, z in enumerate(frequencies)
                if 1 < gcd(k, n) < n) / (n*n)
    assert on_target > 4*tv*tv - arb(2)**-100
    assert split > on_target - arb(2)**-100
    return dict(n=n, factors=[q, r], fibers_used=len(rows), outcomes=outcomes,
                joint_tv=decimal(tv), decoded_root=recovered, bit_queries=n.bit_length()-1,
                phase_target_mass=decimal(on_target), phase_factor_mass=decimal(split))


def inspect_bits(p):
    """Evaluate the best one- and two-bit decisions and check the Gauss sums."""
    n = 2**p-1
    hs = roots(n)
    assert len(hs) == 4 and all(e == 1 for _, e in fmpz(n).factor())
    h = min(set(hs) - {1, n-1})
    phases = [acb(0, 2*arb.pi()*t/n).exp() for t in range(n)]
    signal = [arb(0) for _ in range(n)]
    for frequency in (1-h, 1+h):
        bins = [acb(0) for _ in range(n)]
        for t in range(n):
            bins[t*t % n] += phases[frequency*t % n]
        for a, value in enumerate(acb.dft(bins)):
            g = gcd(a, n)
            expected = n*g if frequency % g == 0 else 0
            assert abs(norm_squared(value)-expected) < arb(2)**-100
        for z, value in enumerate(bins):
            signal[z] += value.real/n

    top_sign = [acb(1 if x < 2**(p-1) else -1) for x in range(n)]
    for a, coefficient in enumerate(acb.dft(top_sign)):
        if a:
            assert abs(coefficient)*min(a, n-a) < n
    for j in range(p):
        for x in range(n):
            rotated = x*2**(p-1-j) % n
            assert (rotated >= 2**(p-1)) == bool(x & (1 << j))

    best = {}
    for width in (1, 2):
        gaps = []
        for indices in combinations(range(p), width):
            mask = sum(1 << j for j in indices)
            by_pattern = defaultdict(arb)
            for z, contrast in enumerate(signal):
                by_pattern[z & mask] += contrast
            gaps.append(sum(abs(x) for x in by_pattern.values())/2)
        best[str(width)] = decimal(max(gaps))
    return dict(p=p, n=n, gauss_checks=2*n, bit_rotation_checks=p*n,
                full_tv=decimal(sum(abs(x) for x in signal)/2), best_fixed_bit_tv=best)


def bit_bound():
    ranking = json.loads(RANKING.read_bytes())
    p = ranking["leaders"][0]["p"]
    assert p == 337223773
    assert 4+2*p*arb(2).log() < 2**29
    bounds = {}
    for width in (64, 1024, 2048):
        length = (p+width-1)//width
        assert width & (width-1) == 0
        twice_power = 2*((8*width).bit_length()-1+29*width) - length
        bounds[str(width)] = -((-twice_power)//2)
    assert bounds["2048"] == -22924
    return dict(p=p, adaptive_bit_log2_gap_below=bounds)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first run")
    ctx.prec = 192
    cases = [(3, 5), (3, 7), (3, 11), (5, 7), (3, 13), (3, 17), (5, 11),
             (5, 13), (7, 11), (7, 13), (11, 13), (11, 17), (7, 73), (23, 89)]
    rows = [check(q, r) for q, r in cases]
    bits = [inspect_bits(p) for p in (4, 9, 11)]
    for row in bits:
        direct = next(r for r in rows if r["n"] == row["n"])
        assert row["full_tv"] == direct["joint_tv"]
    result = dict(examples=rows, total_outcomes=sum(r["outcomes"] for r in rows),
                  continuum_tv=decimal(4/(arb.pi()*arb.pi())), bits=bits, bounds=bit_bound())
    path = HERE / "keep_square.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["total_outcomes"], rows[-1])
    print(bits[-1], result["bounds"])


if __name__ == "__main__":
    main()
