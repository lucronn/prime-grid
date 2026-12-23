"""Direct power-residue checks in small dyadic cyclotomic fields."""

from collections import Counter
import json
from math import gcd, prod
from pathlib import Path

from flint import fmpz, nmod_poly


HERE = Path(__file__).resolve().parent


def residue_degree(q, order):
    degree = 1
    while pow(q, degree, order) != 1:
        degree += 1
    return degree


def numerators(m, k, s, lift, x):
    """The root x has order lift * d. None requests an exact order check."""
    d = 1 << s
    i = x ** (lift * d // 4)
    yield "1-i", 1 - i, 0
    yield "k(1+i)", k * (1 + i), 0
    if k % 5 == 0:
        yield "2+i", 2 + i, 0
    if m > 4 and s >= m - 1:
        old_root = x ** (lift * d // (1 << (m - 2)))
        yield "1-old_root", 1 - old_root, 0

    # For s above the boundary the result specifies the order of the phase.
    expected = None
    if s <= m - 2:
        expected = 0
    elif s == m - 1:
        expected = d // 2
    yield "1-x", 1 - x, expected
    yield "1/(1-x)", 1 - x, expected
    if lift == 2 and s <= m - 1:
        yield "1-x^2", 1 - x**2, 0


def symbols(m, k, factors, s, lift, counts):
    """Factor Phi_(lift*d) over every residue field and keep all prime ideals."""
    d = 1 << s
    order = lift * d
    totals = Counter()
    required = {}
    gaussian = []
    for q, multiplicity in factors:
        x = nmod_poly([0, 1], q)
        phi = x ** (order // 2) + 1
        leading, pieces = phi.factor()
        assert int(leading) == 1
        assert prod(factor**e for factor, e in pieces) == phi
        degree = residue_degree(q, order)
        size = q**degree
        for factor, exponent in pieces:
            assert exponent == 1 and factor.degree() == degree
            counts["prime_ideals"] += 1
            # Identify each residue root with the same abstract zeta_d.
            root = x.pow_mod(lift, factor)
            assert root.pow_mod(d // 2, factor) == -1 % q
            powers = [nmod_poly([1], q)]
            for _ in range(1, d):
                powers.append(powers[-1] * root % factor)
            for name, value, target in numerators(m, k, s, lift, x):
                if name == "1/(1-x)":
                    value = value.pow_mod(size - 2, factor)
                    assert (value * (1 - x)) % factor == 1
                phase = value.pow_mod((size - 1) // d, factor)
                index = powers.index(phase)
                totals[name] += multiplicity * index
                required[name] = target
                counts["local_symbols"] += 1
                counts["nontrivial_local_symbols"] += int(index != 0)
                if name == "2+i" and s == 2 and lift == 1:
                    gaussian.append([q, int(factor[0]), multiplicity, index])

    for name, target in required.items():
        residue = totals[name] % d
        if target is None:
            assert d // gcd(d, residue) == 1 << (s - m + 2)
            counts["above_boundary_order_checks"] += 1
            continue
        assert residue == target, (m, k, s, lift, name, residue, target)
        counts["exact_phase_checks"] += 1
        counts["minus_one_products"] += int(target != 0)
        if target == 0 and totals[name] != 0:
            counts["cancellations"] += 1
        if s >= m and name in ("1-i", "k(1+i)", "2+i", "1-old_root"):
            counts["small_field_above_boundary"] += 1
    assert (totals["1-x"] + totals["1/(1-x)"]) % d == 0
    return sorted(gaussian)


def gaussian_power(n):
    """Compute ((2-i)/(2+i))^((n+1)/4) independently by integer pairs."""
    scale = pow(5, -1, n)
    real, imag = 1, 0
    for _ in range((n + 1) // 4):
        real, imag = (scale * (3*real + 4*imag) % n,
                      scale * (3*imag - 4*real) % n)
    return [real, imag]


def run():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    counts = Counter()
    examples = []
    for m in (4, 5, 6):
        for k in range(1, 32, 2):
            n = (k << m) - 1
            factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
            assert prod(q**e for q, e in factors) == n
            assert all(fmpz(q).is_prime() for q, _ in factors)
            counts["inputs"] += 1
            counts["primes"] += int(fmpz(n).is_prime())
            counts["repeated_prime_inputs"] += int(any(e > 1 for _, e in factors))
            # A 2-adic root u modulo 256 maps to -n modulo 2^(m+6).
            lifts = [u for u in range(1, 256, 4)
                     if (pow(u, 1 << (m - 2), 1 << (m + 6)) + n) % (1 << (m + 6)) == 0]
            assert len(lifts) == 1 and lifts[0] % 8 == 5
            for s in range(2, m + 2):
                for lift in (1, 2):
                    rows = symbols(m, k, factors, s, lift, counts)
                    if rows and n in (79, 319):
                        power = gaussian_power(n)
                        assert (power == [1, 0]) == bool(fmpz(n).is_prime())
                        examples.append(dict(n=n, quartic_rows=rows, gaussian_power=power))

    block = json.loads((HERE / "sieve.json").read_bytes())
    m = block["m"]
    assert m == 332192808 and block["k0"] % 2 == 1 and block["stride"] % 2 == 0
    assert len(examples) == 2
    return dict(block=dict(m=m, boundary_s=m-1, degree_exponent=m-2),
                counts=dict(sorted(counts.items())), examples=examples)


if __name__ == "__main__":
    actual = run()
    assert actual == json.loads((HERE / "reciprocal_phase.json").read_bytes())
    print(actual["counts"])
    print(actual["examples"])
