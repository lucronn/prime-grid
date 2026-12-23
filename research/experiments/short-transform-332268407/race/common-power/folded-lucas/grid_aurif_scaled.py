"""Small exact checks for the scaled-base selector for signed Aurifeuillean labels."""

from collections import Counter
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz

from grid_aurif_order import check_order, smooth
from grid_aurif_quintic import label, prediction


def crt(residues, moduli, product):
    value = 0
    for residue, n in zip(residues, moduli, strict=True):
        part = product // n
        value += residue * part * pow(part, -1, n)
    return value % product


def check_batch(ts):
    """Compare the four common powers, direct comparisons, and FLINT labels."""
    y = gcd(*ts)
    assert ts and y % 4 == 0 and -40 not in ts and len(ts) == len(set(ts))
    assert all(t and smooth(abs(t)) for t in ts)
    labels = [label(t) for t in ts]
    expected = prod(n for n in labels if fmpz(n).is_prime())
    all_labels = prod(labels)
    kept = []
    for t, n in zip(ts, labels, strict=True):
        if gcd(all_labels // n, n) == 1:
            kept.append(t)
        else:
            # A shared prime is at most the nonzero difference of tenth powers.
            assert (max(map(abs, ts)) // y)**10 < min(labels)
            assert not fmpz(n).is_prime()
    counts = Counter(inputs=len(ts), shared=len(ts) - len(kept), kept=len(kept))
    if not kept:
        assert expected == 1
        return counts

    moduli = [label(t) for t in kept]
    product = prod(moduli)
    bases = [pow(3, abs(t) // y, n) for t, n in zip(kept, moduli, strict=True)]
    base = crt(bases, moduli, product)
    target = crt(map(prediction, kept), moduli, product)
    u1 = pow(base, y // 2, product)
    u2 = pow(u1, y, product)
    u3 = pow(u2, y, product)
    u4 = pow(u3, y, product)
    comparison = 1
    cyclotomic = 1
    for t, n in zip(kept, moduli, strict=True):
        h = abs(t) // y
        common = pow(u4, 5 * h**3, product) * pow(u2, 3 * h, product) % product
        signed = pow(u3, 5 * h**2, product) * u1 % product
        term = (common * signed - target if t > 0 else common - target * signed) % product
        comparison = comparison * term % product

        # Independent direct powering, including every comparison at every label.
        exponent, remainder = divmod(n - 1, 10 * h)
        assert not remainder
        power = pow(base, exponent, product)
        assert power % n == pow(3, (n - 1) // 10, n)
        multiplier = 1 if t > 0 else signed
        assert term == (power - target) * multiplier % product
        phi10 = power**4 - power**3 + power**2 - power + 1
        cyclotomic = cyclotomic * phi10 % product
        for other in moduli:
            match = gcd(term, other)
            if n == other:
                assert match == (n if fmpz(n).is_prime() else 1)
                counts["prime"] += match == n
            else:
                counts["cross"] += 1
                if match != 1:
                    assert match == other and fmpz(other).is_prime()
                    counts["cross_prime_matches"] += 1
    assert gcd(comparison, product) == gcd(cyclotomic, product) == expected
    return counts


def controls():
    # Both unscaled cross matches occur at a proper divisor of a composite.
    n = label(20)
    for t in (-2500, 5 * 2**24):
        other = label(t)
        assert gcd(n, other) == 1 and 1 < 101 < other
        assert pow(3, (n - 1) // 10, 101) == prediction(t) % 101 == 65
        assert gcd(other, pow(3, (n - 1) // 10, other) - prediction(t)) == 101
        scaled = pow(3, (abs(t) // 20) * ((n - 1) // 10), other)
        assert gcd(other, scaled - prediction(t)) == 1
        assert check_batch([20, t])["prime"] == 1
    # Dropping a factor from the order really can admit a composite.
    for t, y, q, r, w in [(4, 2, 11, 751, -80),
                          (-500, 100, 154501, 10093001, 1170186548804)]:
        assert label(t) == q * r and fmpz(q).is_prime() and fmpz(r).is_prime()
        assert (q - 1) % (5 * y) == (r - 1) % (5 * y) == 0
        assert check_order(q * r, 5 * y, [2, 5], w) == (True, True)
    # A match at a different prime is harmless and can actually occur.
    prime_cross = check_batch([-4, 1000])
    assert prime_cross["prime"] == prime_cross["cross_prime_matches"] == 1
    print("Two proper-divisor matches rejected, one prime cross match accepted")


def grids():
    totals = Counter()
    rectangles = [
        (9, 13, 1, 2), (8, 11, 2, 4), (10, 14, 2, 4), (14, 19, 3, 5),
        (18, 23, 3, 5), (20, 25, 5, 7), (18, 24, 7, 9), (24, 33, 6, 9),
        (11, 14, 0, 2),
    ]
    for a0, a1, b0, b1 in rectangles:
        ts = [sign * 2**a * 5**b for b in range(b0, b1)
              for a in range(a0, a1) for sign in (-1, 1)]
        counts = check_batch(ts)
        totals.update(counts)
        totals["batches_with_prime"] += counts["prime"] > 0
    print("Rectangles", len(rectangles), dict(totals))
    # The lower bound for the common scale on the full level-five grid.
    assert 132876 - (5**16299).bit_length() + 1 >= 95000
    assert 10 * (83_368_225 - 625 * 95000) < 4 * 83_048_224


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    controls()
    grids()
    print("CPU seconds", round(process_time() - start, 3))
