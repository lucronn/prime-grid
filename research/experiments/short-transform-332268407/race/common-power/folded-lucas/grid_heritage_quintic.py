"""A necessary quintic equation for 1+127*4^k and bounds on shifted roots."""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from math import gcd, isqrt
from statistics import median
from time import process_time

import gmpy2 as g
from flint import acb_mat, arb, ctx, fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly, nmod_poly

from grid_heritage_binary import H, P
from grid_heritage_sanity import FIRST, LIMIT, matched_screen, small_primes, strikes, digest
from grid_heritage_rebase import EXTENDED_DIGEST

F = [-1, 3, 1, -2, -1, 1]
# j-invariant as a polynomial in a root of F. Checked below over Z.
J = [-2498978340797625, -228151545142500, 1793693985906375,
     546885844320375, -808391288281500]


def field_check():
    f = fmpz_poly(F)
    h = fmpz_poly.hilbert_class_poly(-P)
    assert h.degree() == f.degree() == 5 and f.discriminant() == P**2
    assert len(nmod_poly(F, 2).factor()[1]) == 1
    assert h(fmpz_poly(J)) % f == 0
    assert f(-1) == -3
    assert all(abs(z) < 1.5 for z, _ in f.complex_roots())
    print("Quintic discriminant, Hilbert polynomial composition remainder",
          f.discriminant(), h(fmpz_poly(J)) % f)


def norm_bounds():
    f = fmpz_poly(F)
    # All ideal classes have representatives below 8. Check every possible
    # prime norm there, then bound interpolation after rescaling by units.
    assert (4/arb.pi())**2 * 120 * P / 5**5 < 8
    for q, coeffs in [(3, [-1, -1]), (5, [-1, -1, 1]), (7, [-1, -1, 0, 1])]:
        assert f.resultant(fmpz_poly(coeffs)) == -q
        assert sorted(a.degree() for a, _ in nmod_poly(F, q).factor()[1]) == [1, 2, 2]
    assert f(1) == 1 and f(0) == -1
    roots = sorted((z for z, _ in f.complex_roots()), key=lambda z: float(abs(z)))
    assert roots[0].imag.contains(0) and abs(roots[0]) < 1
    assert 1 < abs(roots[1]) and abs(roots[2]) < arb(7)/5 and abs(roots[3]) > arb(7)/5
    logs = [(abs(z).log(), abs(1-z).log()) for z in roots]
    assert not (logs[0][0]*logs[1][1]-logs[0][1]*logs[1][0]).contains(0)
    inv = acb_mat([[z**k for k in range(5)] for z in roots]).inv()
    caps = [((abs(a)+abs(b))/2).exp() for a,b in logs]
    bounds = [sum(abs(inv[i,k])*caps[k] for k in range(5)) for i in range(5)]
    assert all(b < arb(307)/100 for b in bounds)
    print("Rescaled coefficient bound", max(float(b) for b in bounds))

    # Parseval bound for a mixed-radix relation with one word at each shift.
    weights = [16, 1, 1, arb(1)/4, arb(1)/4]
    values = []
    for signs in product((-1, 1), repeat=5):
        value = sum(w*abs(sum(s*z**k for k,s in enumerate(signs)))**2
                    for w,z in zip(weights, roots))
        assert value < 98
        values.append(float(value))
    assert 1 + 1_457_533/(2*arb(P).log()) < 151_000
    assert 254**4 * (98 * 151_000)**2 < 5**2 * 2**75
    print("Maximum across the 32 sign choices", max(values))


def generate():
    """Produce labels by norms alone and apply the direct prime check last."""
    f = fmpz_poly(F)
    hits = Counter()
    examples = {}
    start = process_time()
    for words in product(range(-7, 8), repeat=5):
        if words <= (0, 0, 0, 0, 0):
            continue
        norm = abs(int(f.resultant(fmpz_poly(list(words)))))
        q, remainder = divmod(norm-1, P)
        if remainder or q <= 1 or q & (q-1):
            continue
        j = q.bit_length()-1
        if j % 2 or gcd(*words) != 1:
            continue
        hits[j] += 1
        if j not in examples or max(map(abs, words)) < max(map(abs, examples[j])):
            examples[j] = words
    print("Blind norm generation, counts, examples, CPU s", hits, examples, process_time()-start)
    assert hits == {2: 94, 12: 3}
    for j, words in examples.items():
        n = 1 + (P << j)
        assert fmpz(n).is_prime() and recover(j, words) is not None
        if P < 1 << j:
            assert proth(n)
    # Check a proposed low-to-high digit search exhaustively at four depths.
    for bits in range(1, 5):
        modulus = 1 << bits
        count = sum(f.resultant(fmpz_poly(list(words))) % modulus == 1
                    for words in product(range(modulus), repeat=5))
        assert count == 31 * 16**(bits-1)
        print("Norm one, low bits and surviving vectors", bits, count)


def principal(q, root=None):
    """Test q = x^2 + 127*y^2 by Cornacchia or direct enumeration."""
    if root is not None:
        assert (root * root + P) % q == 0
        a, b = q, min(root, q-root)
        while b*b > q:
            a, b = b, a % b
        square, remainder = divmod(q - b*b, P)
        return remainder == 0 and isqrt(square)**2 == square
    for y in range(1, isqrt(q // P) + 1):
        square = q - P * y*y
        if isqrt(square)**2 == square:
            return True
    return False


def local(q, root=None):
    """Check the polynomial using a Frobenius power in the finite field."""
    assert q > 2 and pow(-P, (q-1)//2, q) == 1
    x = nmod_poly([0, 1], q)
    f = nmod_poly(F, q)
    degree = (x.pow_mod(q, f) - x).gcd(f).degree()
    assert degree == 5 * principal(q, root)
    return degree == 5


def frobenius(n):
    ring = fmpz_mod_poly_ctx(n)
    x = ring.gen()
    return x.pow_mod(n, ring(F)) == x


def proth(n):
    return g.powmod(3, (n-1)//2, n) == n-1


def controls():
    # Test both the original coefficients and nearby quadratic coefficients.
    labels = [s << (j//2) for j in range(8, 36, 2)
              for s in range(1, 96, 2) if s % 3 and P*s*s < 1 << j]
    counts = Counter()
    false_passes = []
    for u in labels:
        n = 1 + P*u*u
        prime = bool(fmpz(n).is_prime())
        assert n % 12 == 5
        assert proth(n) == prime
        factors = [int(q) for q, _ in fmpz(n).factor()]
        outcomes = [local(q, pow(u, -1, q)) for q in factors]
        has_root = all(outcomes)
        joint = has_root and all(q % 8 == 1 for q in factors)
        if joint and not prime:
            false_passes.append((n, sorted(factors)))
        assert not prime or joint
        power = frobenius(n)
        assert not prime or power
        counts['total'] += 1
        counts['prime'] += prime
        counts['quintic'] += has_root
        counts['joint'] += joint
        counts['power'] += power
    print("Small labels and passes", dict(counts))
    assert counts == dict(total=284, prime=40, quintic=51, joint=41, power=40)
    assert false_passes == [(27_998_814_209, [27_697, 1_010_897])]
    # Test the actual progression with a larger separation of operand sizes.
    for lo in (8, 256, 1024):
        tests = [1 + (P << j) for j in range(lo, lo+64, 2)]
        truth = [bool(fmpz(n).is_prime()) for n in tests]
        elapsed = {proth: [], frobenius: []}
        for i in range(3):
            for method in list(elapsed)[::(-1 if i % 2 else 1)]:
                start = process_time()
                hits = [method(n) for n in tests]
                elapsed[method].append((process_time()-start) * 1000)
                assert hits == truth
        print("Band start, primes, median CPU ms", lo, sum(truth),
              {method.__name__: round(median(times), 4) for method, times in elapsed.items()})


def observed():
    # Attribute each removed label to its first trial prime above LIMIT.
    live = matched_screen()
    records = Counter()
    counts = Counter()
    for q in small_primes(1 << 20):
        if q <= LIMIT:
            continue
        count = 0
        for start, step in strikes(q):
            part = live[start::step]
            count += int(part.sum())
            part[:] = False
        if count:
            signature = (local(q), q % 8 == 1)
            records[signature] += 1
            counts[signature] += count
    assert sum(counts.values()) == 336_382 and digest(live) == EXTENDED_DIGEST
    assert counts == {(False, False): 206_589, (False, True): 64_671,
                      (True, False): 50_796, (True, True): 14_326}
    assert live[-1]
    print("Quintic, eighth root, distinct first divisors, removed labels")
    for key in sorted(counts):
        print(*key, records[key], counts[key])
    print("Last exponent, survives through 2^20", H-1, bool(live[-1]))


def relation(j, root, size):
    """Find an example relation from an already supplied root, at reduced scale."""
    n = 1 + (P << j)
    weights = [(pow(root, k, n) << (j*i//size)) % n
               for k in range(5) for i in range(size)]
    assert weights[0] == 1
    basis = fmpz_mat(5*size, 5*size)
    basis[0, 0] = n
    for i, value in enumerate(weights[1:], 1):
        basis[i, 0] = -value
        basis[i, i] = 1
    reduced = basis.lll()
    words = [int(reduced[0, i]) for i in range(5*size)]
    assert sum(w*a for w, a in zip(words, weights)) % n == 0
    return words


def recover(j, words):
    """Recover a root from a relation using two cofactors of a five by five matrix."""
    n = 1 + (P << j)
    size = len(words) // 5
    coeffs = [sum(words[k*size+i] << (j*i//size) for i in range(size)) for k in range(5)]
    f = fmpz_poly(F)
    x = fmpz_poly([0, 1])
    value = fmpz_poly(coeffs)
    rows = []
    for _ in range(5):
        rows.append([value[i] for i in range(5)])
        value = (x*value) % f
    if fmpz_mat(rows).det() % n:
        return None
    # First column of the adjugate for multiplication acting on row vectors.
    first = int(fmpz_mat([row[1:] for row in rows[1:]]).det())
    second = -int(fmpz_mat([row[:1]+row[2:] for row in rows[1:]]).det())
    if gcd(first, n) != 1:
        return None
    root = second * pow(first, -1, n) % n
    assert f(root) % n == 0 and fmpz_poly(coeffs)(root) % n == 0
    return root


def witnesses():
    count = 0
    for j in (54, 72, 114, 180, 214, 504, 558, 964, 1098):
        n = 1 + (P << j)
        assert proth(n)
        start = process_time()
        roots = sorted(int(x) for x, _ in fmpz_mod_poly_ctx(n)(F).roots())
        root_ms = (process_time()-start)*1000
        assert len(roots) == 5
        size = (j+326)//320
        width = 0
        start = process_time()
        for root in roots:
            words = relation(j, root, size)
            width = max(width, max(abs(x).bit_length() for x in words))
            assert recover(j, words) == root
            count += 1
        assert width <= 64
        print("j, terms, largest word bits, roots ms, five round trips ms",
              j, 5*size, width, round(root_ms, 4), round(1000*(process_time()-start), 4))
    assert count == 45
    assert recover(54, [1, 0, 0, 0, 0]) is None
    assert recover(54, [0, 0, 0, 0, 0]) is None


def limits():
    first, last = (FIRST+326)//320, (H-1+326)//320
    assert (first, last) == (1_038_103, 1_457_533)
    assert 5*(4*45+75)*first < 4*(320*first-326)
    assert 5*(4*64+75)*first < 8*(320*first-326)
    print("Number of signed words at target size", 5*first, 5*last)
    # Use the exact conservative integral log bound h, with 127 < 128.
    for degree, norm_bits in ((5, 4), (4, 1), (2, 1)):
        for bits in (32, 64):
            height = degree * (7 + bits) + norm_bits
            supports = 1
            while height * (2*degree)**supports < FIRST:
                supports += 1
            print("Degree, coefficient sum bits, excluded shifts, threshold",
                  degree, bits, supports, height * (2*degree)**(supports-1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--grid", action="store_true", help="audit the latest 336,382 trial witnesses")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 128
    field_check()
    norm_bounds()
    generate()
    controls()
    witnesses()
    limits()
    if args.grid:
        observed()
