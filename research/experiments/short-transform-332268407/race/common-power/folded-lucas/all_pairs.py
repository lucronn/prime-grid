"""Dyadic aggregate sign test. Small exact counts and an integer benchmark bound."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import cos, gcd, log, prod, sqrt, tau
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
STEPS = 4


def negative(t, n):
    """One bit for the open negative-cosine arc on an odd grid."""
    return n < 4*(t % n) < 3*n


def hyperbola(n, t, m):
    """The sign disagreement word using only the modulus, start and length."""
    if n < 3 or n % 2 == 0 or m < 1 or gcd(t, n) != 1:
        raise ValueError("need an odd modulus, a unit start and a positive length")
    # I contains the negative-cosine representatives in the lower half.
    lo, hi = n//4+1, n//2
    bits = [negative(t << j, n) for j in range(m)]
    squares = [((t << j)**2) % n for j in range(m)]
    units = 0
    for x in range(lo, hi+1):
        try:
            inv = pow(x, -1, n)
        except ValueError:
            # A nonunit cannot occur in a product equal to a unit.
            continue
        units += 1
        for j, z in enumerate(squares):
            bits[j] ^= lo <= (z*inv) % n <= hi
    return "".join(str(int(bit)) for bit in bits), units


def screen(n, t, m):
    """Return one-sided rejection and the work performed by the small evaluator."""
    g = gcd(t, n)
    if g != 1:
        return dict(reject=g < n, method="gcd", inversions_attempted=0, products=0)
    word, units = hyperbola(n, t, m)
    return dict(reject="1" in word, method="hyperbola", word=word,
                inversions_attempted=n//2-n//4, products=units*m)


def prime_powers(n):
    """Used exclusively by independent controls on small odd numbers."""
    powers = []
    d = 3
    while d*d <= n:
        power = 1
        while n % d == 0:
            n //= d
            power *= d
        if power > 1:
            powers.append(power)
        d += 2
    if n > 1:
        powers.append(n)
    return powers


def signed_roots(n, powers):
    """Generate one representative of each opposite pair by CRT."""
    basis = [(n//q)*pow(n//q, -1, q) for q in powers]
    roots = []
    for signs in product((1, -1), repeat=len(basis)-1):
        h = (basis[0]+sum(s*a for s, a in zip(signs, basis[1:]))) % n
        roots.append(min(h, n-h))
    assert roots[0] == 1
    assert sorted(roots) == [a for a in range(1, n//2+1) if a*a % n == 1]
    return roots


def literal_table(n, negatives, discrepancy):
    """Count every ordered pair without testing invertibility or finding roots."""
    interval = range(n//4+1, n//2+1)
    parity = bytearray(n)
    for x in interval:
        for y in interval:
            parity[x*y % n] ^= 1
    for t in range(n):
        if gcd(t, n) == 1:
            assert parity[t*t % n] == negatives[t] ^ discrepancy[t]
    return len(interval)**2


def fourier_check(n, powers, roots):
    """Check the CRT cosine product and its absolute-mean bound at every frequency."""
    # At t, frequency k depends only on t*k mod n. Tabulate each product once.
    transform = []
    for k in range(n):
        direct = sum(cos(tau*((k*h) % n)/n) for h in roots)/len(roots)
        factors = [cos(tau*((k*pow(n//q, -1, q)) % q)/q) for q in powers]
        assert abs(direct-prod(factors)) < 1e-12
        transform.append(abs(direct))
    for k in range(1, n):
        mean = sum(transform[(k*t) % n] for t in range(n))/n
        assert mean <= 2**(-sum(k % q != 0 for q in powers)/2) + 1e-12
    return n-1


def audit(n, trial):
    powers = prime_powers(n)
    roots = signed_roots(n, powers)
    negatives = bytearray(negative(t, n) for t in range(n))
    # The reference sign cancels the h=1 term.
    discrepancy = bytearray(n)
    for h in roots[1:]:
        for t in range(n):
            discrepancy[t] ^= negatives[t*h % n]
    histogram = [0]*(1 << STEPS)
    for t in range(n):
        word = 0
        for j in range(STEPS):
            word = 2*word + discrepancy[(t << j) % n]
        histogram[word] += 1
        if t == 1:
            assert trial["word"] == format(word, f"0{STEPS}b")
    assert sum(histogram) == n
    assert screen(n, 0, STEPS)["reject"] is False
    error = max(abs(Fraction(freq, n)-Fraction(1, len(histogram))) for freq in histogram)
    row = dict(n=n, powers=powers, pairs=len(roots), trial=trial,
               histogram=histogram, max_error=round(float(error), 12))
    if len(powers) == 1:
        assert histogram[0] == n and not trial["reject"]
    else:
        assert screen(n, powers[0], STEPS)["reject"]
        small = Fraction(2*(len(roots)-1)*(2**STEPS-1), max(powers))
        # A numerical cross-check. The large-size certificate below uses integers.
        large = 2/n + 2*(1+log(n))*prod((1+(sqrt(2)-1)/q)/sqrt(2) for q in powers)
        assert error <= small and float(error) <= large
        row.update(grid_bound=round(float(small), 12), fourier_bound=round(large, 12))
    if n <= 1155:
        row["literal_pairs"] = literal_table(n, negatives, discrepancy)
        row["fourier_checks"] = fourier_check(n, powers, roots)
    return row


def benchmark():
    """Certify a per-word error below 2^-600 in the two factor-count ranges."""
    p, m, split = 337_223_773, 128, 2048
    # With omega < split, Qmax > 2^floor((p-1)/split).
    q_bits = (p-1)//split
    grid_exponent = split-1 + m - q_bits
    assert grid_exponent < -600
    # sqrt(2) < 1.415, hence (1+sqrt(2))/3 < 161/200.
    assert 1415**2 > 2*1000**2 and 1415+1000 == 3*805
    assert 2*(1+p) < 2**30
    assert (161**split << (30+610)) < 200**split
    assert p > 612
    return dict(p=p, m=m, split=split, grid_error_exponent=grid_exponent,
                fourier_term_exponent=-610, per_word_error_exponent=-600,
                total_variation_exponent=m-1-600, inversions_exponent=p-2)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for initial run only")
    start = perf_counter()
    moduli = [2**p-1 for p in (3, 5, 7, 9, 11, 13, 15)]
    moduli += [15, 45, 49, 105, 273, 315, 1155, 3465, 15015, 15135, 210315]
    # Run before the factor-aware audit. Every proposed start is the unit 1.
    trials = [screen(n, 1, STEPS) for n in moduli]
    repeat = screen(273, 2, STEPS)
    assert not trials[moduli.index(273)]["reject"] and repeat["word"] == "0001"
    screen_seconds = perf_counter()-start
    rows = [audit(n, trial) for n, trial in zip(moduli, trials)]
    stats = Counter()
    for row in rows:
        stats["all_starts"] += row["n"]
        stats["literal_pairs"] += row.get("literal_pairs", 0)
        stats["fourier_checks"] += row.get("fourier_checks", 0)
        if row["pairs"] > 1:
            stats["eligible_composites"] += 1
            stats["rejected_at_one"] += row["trial"]["reject"]
            if row["pairs"] > 2 and row["trial"]["reject"]:
                stats["rejected_three_or_more"] += 1
        for name in ("inversions_attempted", "products"):
            stats[name] += row["trial"][name]
    assert stats["rejected_three_or_more"] > 0
    result = dict(steps=STEPS, stats=dict(stats), benchmark=benchmark(), controls=rows,
                  second_start=dict(n=273, t=2, trial=repeat))
    elapsed = perf_counter()-start
    file = HERE/"all_pairs.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(dict(result=result, seconds=dict(screen=screen_seconds, all=elapsed)), out, indent=2)
            out.write("\n")
    saved = json.loads(file.read_bytes())
    assert saved["result"] == result
    print(result["stats"], result["benchmark"])
    print(f"Screen {screen_seconds:.4f}s, all checks {elapsed:.4f}s")


if __name__ == "__main__":
    main()
