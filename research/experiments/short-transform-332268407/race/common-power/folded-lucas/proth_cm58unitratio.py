"""Check a denominator-free count of prime labels by short consecutive runs."""

from collections import Counter
from math import comb, factorial, gcd, prod
from time import process_time

from flint import ctx, fmpz

from proth_cm58renew import BITS, MOD, decode, weight


def valuation(value):
    assert value
    return (value & -value).bit_length() - 1


def coefficients(half_width):
    return [(-1)**j * comb(half_width - 1, j) for j in range(half_width)]


def run_score(n, x, scores):
    """One residue, using only gcds. All primes of n exceed the run width."""
    anchor = gcd(n, x)
    if anchor == 1:
        return 0
    covered = anchor
    last = 0
    for offset in range(1, 2 * len(scores)):
        if covered == n:
            break
        slot = gcd(n, x + offset)
        if slot > anchor:
            return 0
        if slot > 1:
            last = offset
            covered *= slot
    return scores[last // 2] if covered == n else 0


def witness(n, divisor):
    """Turn a supplied proper divisor of a non-power into a two-slot root."""
    left, right = divisor, n // divisor
    while True:
        if left > right:
            left, right = right, left
        assert left > 1 and left != right
        unitary = left
        while True:
            expanded = gcd(n, unitary * unitary)
            if expanded == unitary:
                break
            unitary = expanded
        if unitary < n:
            smaller, larger = sorted((unitary, n // unitary))
            return larger * (-pow(larger, -1, smaller) % smaller)
        common = gcd(left, right)
        if common < left:
            # At least one nontrivial quotient omits a prime of n.
            left, right = left // common, right // common
        else:
            right //= left


def witness_checks():
    scores = coefficients(73)
    checked = 0
    for a in range(1, 7):
        for b in range(1, 7):
            if gcd(a, b) != 1:
                continue
            n = 149**a * 151**b
            for i in range(a + 1):
                for j in range(b + 1):
                    divisor = 149**i * 151**j
                    if 1 < divisor < n:
                        x = witness(n, divisor)
                        assert 0 < x < n and run_score(n, x, scores) == 1
                        assert gcd(n, x) * gcd(n, x + 1) == n
                        checked += 1
    print("Proper divisor to nonzero witness checks", checked)


def direct_scans():
    scores = coefficients(73)
    width = 2 * len(scores)
    scans = products = canonical = 0
    for n, omega in [(149, 1), (233, 1), (149**2, 1), (149 * 151, 2)]:
        raw = Counter()
        anchored = Counter()
        total = 0
        # Rolling integer product, independent of the gcd stopping rule.
        window = 0
        for x in range(n):
            if x == 1:
                window = factorial(width)
            elif x > 1:
                window = window // (x - 1) * (x + width - 1)
            score = run_score(n, x, scores)
            total += score
            if window % n:
                assert score == 0
                continue
            remainder = 1
            length = 0
            while remainder:
                remainder = remainder * (x + length) % n
                length += 1
                assert length <= width
            raw[length] += 1
            if score:
                assert score == scores[(length - 1) // 2]
                anchored[length] += 1
                if x:
                    assert 1 < gcd(n, x) < n
        for z in range(1, width + 1):
            assert raw[z] == z**omega - (z - 1)**omega
            previous = (z - 1)**(omega - 1) if z > 1 else 0
            assert anchored[z] == z**(omega - 1) - previous
        assert total == int(omega == 1)
        scans += n
        products += sum(raw.values())
        canonical += sum(anchored.values())
    print("Full width, residues, covered, anchored", width, scans, products, canonical)


def overlapping_scan():
    labels = [17, 65, 145]
    weights = [3, 5, 7]
    scores = coefficients(2)
    modulus = prod(labels)
    total = 0
    for x in range(modulus):
        for n, mark in zip(labels, weights):
            total += mark * run_score(n, x, scores)
    assert total == 3 * (modulus // 17)
    assert total % 8 == 3
    print("Width-four overlapping scan, modulus, total, residue", modulus, total, total % 8)


def finite_differences():
    scores = coefficients(73)
    assert valuation(factorial(145)) == BITS - 1
    assert valuation(factorial(146)) == BITS
    assert valuation(factorial(73)) + 73 == BITS
    assert valuation(factorial(127)) == 120
    assert valuation(factorial(128)) == 127
    # Direct root counts by CRT compared with independent Stirling recurrence.
    stirling = [1] + [0] * 73
    exponents = list(range(1, 258)) + [13_841_369]
    for omega in exponents:
        residue = 0
        previous = 0
        for j, coefficient in enumerate(scores, 1):
            current = pow(2 * j, omega - 1, 2 * MOD)
            residue += coefficient * (current - previous)
            previous = current
        assert residue % MOD == int(omega == 1)
        if omega <= 257:
            expected = int(omega == 1) + (2**(omega - 1) * factorial(73) * stirling[73])
            assert (residue - expected) % (2 * MOD) == 0
            if omega == 74:
                assert residue % (2 * MOD) == MOD
            stirling = [0] + [stirling[k - 1] + k * stirling[k] for k in range(1, 74)]
    print("Exponent controls, sharp error valuation at omega=74", len(exponents), BITS)


def reduced_family():
    # The nonprime labels share 157 or 191. Verify each factor before using CRT.
    rows = [(i, None) for i in [73, 89, 167, 168, 173]]
    rows += [(185, 191), (637, 191), (3172, 157), (3486, 157)]
    labels = []
    totals = []
    for i, divisor in rows:
        n = 1 + (29 * (3073 + 6 * i)**2 << 295)
        labels.append(n)
        if divisor is None:
            assert fmpz(n).is_prime()
            choices = [0]
        else:
            q, remainder = divmod(n, divisor)
            assert not remainder and q > divisor > 146
            assert fmpz(q).is_prime() and fmpz(divisor).is_prime()
            # The larger component anchors slot 0. Put the smaller in each slot.
            inverse = pow(q, -1, divisor)
            choices = [q * (-offset * inverse % divisor) for offset in range(146)]
        scores = coefficients(73)
        terms = [run_score(n, x, scores) for x in choices]
        assert all(terms) and sum(terms) == int(divisor is None)
        totals.append(weight(i) * sum(terms))

    full = (1 << len(rows)) - 1
    for mask in range(1, full + 1):
        chosen = [j for j in range(len(rows)) if mask >> j & 1]
        modulus = prod(labels[j] for j in chosen)
        value = sum(totals[j] * (modulus // labels[j]) for j in chosen) % MOD
        primes = sorted(rows[j][0] for j in chosen if rows[j][1] is None)
        assert value == sum(map(weight, primes)) % MOD
        count, decoded = decode(value)
        assert count == len(primes)
        assert decoded == (primes if count <= 4 else None)
    print("M=295, canonical roots, subsets, full product bits", 5 + 4 * 146, full, modulus.bit_length())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct_scans()
    witness_checks()
    overlapping_scan()
    finite_differences()
    reduced_family()
    print("CPU seconds", round(process_time() - start, 6))
