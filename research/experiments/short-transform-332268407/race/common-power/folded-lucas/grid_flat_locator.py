"""Three fractional moments for the screened flat grid and a universal size bound."""
from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat

from grid_circle_certified import verify
from grid_reciprocal_flat import (
    COUNT, HEIGHT, LARGE_Y, LOWER, MIN_W, N, ROWS, T, TRIALS, UPPER, campaign,
)
from grid_sphere_sanity import check_differences, width_bounds
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree

PHASE = 1 << 320
RANGE = 1 << 23
WEIGHTS = 1 << 128


def bounds():
    two = arb(2)
    log2 = two.log()
    _, lower_success = campaign()
    assert COUNT < RANGE and T == 5000 and ROWS == 1098
    assert HEIGHT == N+44 and LARGE_Y < 2**28
    assert N-UPPER == MIN_W and MIN_W > HEIGHT//2 + 2000
    assert UPPER+128 < N and HEIGHT < 2**29
    # A short vector gives a polynomial with small coefficients and residual.
    assert 8*22 < 16**2 and 8*4 < 6**2
    assert 6*RANGE < RANGE**2
    assert 16*RANGE**2 == 2**50 and 16*RANGE == 2**27
    triples = (2**51+1)*(2**28+1)*33
    assert triples < 2**86
    assert 3*2**50 < 2**52
    assert 52+128 < MIN_W
    arc = two**52/PHASE
    collision = 2*(4*arc+two**-320)
    per_poly = 1/two**128 + WEIGHTS*collision
    failure = triples*per_poly
    assert per_poly < two**-127 and failure < two**-41
    assert lower_success-failure > arb("0.500034199")
    print("Location loss and fresh success lower", failure, lower_success-failure)

    # Factorial identity for the small powers. Large endpoints have psi(x)<2x.
    ratio_hi = arb("33.57485475")
    ratio_lo = arb("33.56713977")
    assert ratio_hi.log() < 4
    assert 1+arb("0.05")/(100*log2)**2 + 100*log2/two**50 < 2
    tail = arb(4)**128/factorial(128)
    assert ratio_hi*(tail+two**(28*128-4000)) < two**-400
    assert two**(-400)*HEIGHT < 1
    assert HEIGHT*two**(HEIGHT//2-MIN_W) < 1
    assert (1+two**-45)*(1+two**-492)/log2 < 2
    size = arb(T+1)/T
    omitted = (4001 + size.log()/log2 + 3/log2
               + 2*size/log2 + 1 + 2 + 1)
    assert omitted < 4018
    low = (LOWER-arb(T).log()/log2)/ratio_hi-4018
    assert low > 3_294_000
    # Ignore all p up to 2^512 in the complementary lower bound for small powers.
    assert (2*(512*log2+2)+1)/log2+4001+1 < 5040
    # Excess in the large denominator from p<=J and the two small lcms.
    high = (UPPER+size.log()/log2+5040)/ratio_lo+2*size/log2+1+1
    assert high < 3_305_500
    excess = (2*size*two**-128+4*two**(HEIGHT//2-MIN_W))/log2
    assert excess < 3_294_000*two**-147
    print("Universal lower, construction upper bits/M, log excess/M", low, high, excess)

    # A preselected multiplier which is smaller misses too many rows.
    bad = arb("0.0019")
    small = low-bad*HEIGHT/ratio_lo
    assert small > 3_275_000
    spectrum = arb("5.937e-11")
    loss = spectrum*100*ratio_hi*(1+1/bad)
    chance = 9*bad/11
    at_most_one = (1-chance)**ROWS + ROWS*chance*(1-chance)**(ROWS-1)
    duplicate = TRIALS*(TRIALS-1)/two**64
    assert duplicate < two**-32
    limit = at_most_one+loss+duplicate+failure+two**-38
    assert limit < arb("0.492")
    print("Short multiplier limit, sampling losses, success ceiling",
          small, loss, duplicate, limit)
    # Include a prechosen library of rational expressions in the label index.
    threshold = arb(3_275_000*T).log()/log2+MIN_W
    capped = int((threshold-arb(N+101).log()/log2).floor().unique_fmpz())
    assert capped == 221_243_951
    print("Minimum arithmetic depth, one formula or 2^64 choices", capped+1, capped-63)
    # Allow the full list to depend on the selected labels.
    width_bounds()
    check_differences()
    success = two**-100+duplicate+failure
    dense = COUNT*(N-2048-500)-2*HEIGHT
    assert success < arb("1.36e-10") and dense == 1_823_723_873_994_292
    print("Adaptive dense bits needed, success below threshold", dense, success)


def reduce_basis(basis):
    """Verify the first-vector guarantee with exact Gram determinants."""
    result, transform = basis.lll(transform=True, gram="exact")
    assert abs(transform.det()) == 1 and transform*basis == result
    gram = result*result.transpose()
    previous = [1]
    for i in range(1, 5):
        minor = fmpz_mat([[gram[j, k] for k in range(i)] for j in range(i)])
        det = minor.det()
        assert det > 0
        if i >= 2:
            assert 2*det*previous[-2] >= previous[-1]**2
        previous.append(det)
    return [int(result[0, j]) for j in range(4)]


def decode(reads, length):
    """Return the integer roots of the short relation, within the candidate list."""
    if all(min(v, PHASE-v) <= 1 for v in reads):
        return []
    a, b, c = reads
    scale = 1 << (length-1).bit_length()
    basis = fmpz_mat([[1, 0, 0, a], [0, scale, 0, b],
                      [0, 0, scale**2, c], [0, 0, 0, PHASE]])
    relation = reduce_basis(basis)
    if sum(x*x for x in relation) > (16*scale**2)**2:
        return []
    u, v, w, residue = relation
    v //= scale
    w //= scale**2
    assert (u*a + v*b + w*c - residue) % PHASE == 0
    if w:
        disc = v*v-4*u*w
        if disc < 0 or isqrt(disc)**2 != disc:
            return []
        roots = [Fraction(-v+sign*isqrt(disc), 2*w) for sign in (-1, 1)]
    elif v:
        roots = [Fraction(-u, v)]
    else:
        return []
    return sorted({int(x) for x in roots if x.denominator == 1 and 1 <= x <= length})


def lcm_tree(values):
    layer = list(map(fmpz, values))
    if not layer:
        return fmpz(1)
    while len(layer) > 1:
        if len(layer) % 2:
            layer.append(fmpz(1))
        layer = [a.lcm(b) for a, b in zip(layer[::2], layer[1::2])]
    return layer[0]


def universal(q, wheel, width, shift):
    """Build the multiplier from the step and wheel, before drawing rows."""
    level = (width+1)*wheel
    bottom = level >> shift
    top = q*level
    trial = q << shift
    assert isqrt(top) < bottom < q*wheel and trial < q*wheel
    struck = bytearray(level)
    for p in small_primes(trial-1):
        if q % p:
            first = -pow(q, -1, p) % p
            struck[first::p] = bytes([1])*len(range(first, level, p))
    chosen = [1+q*h for h in range(wheel, level)
              if struck[h] and gcd(1+q*h, wheel) == 1]
    base = lcm_tree(range(1, bottom+1))*lcm_tree(range(1, isqrt(top)+1))**2
    return base.lcm(lcm_tree(chosen)), base, len(chosen)


def exact_reads(pairs):
    """Independent exact rational check of the three rounded fractions."""
    sums = [sum(Fraction(v*i**j, n) for i, v, n in pairs) for j in range(3)]
    return [(PHASE*s.numerator//s.denominator) % PHASE for s in sums]


def read(pairs):
    """Use guarded fixed-point truncation before summing at reduced labels."""
    guard = 2 << len(pairs).bit_length()
    sums = [0, 0, 0]
    for i, value, n in pairs:
        for j in range(3):
            sums[j] += (PHASE*guard)*((value*i**j) % n)//n
    return [((s+guard//2)//guard) % PHASE for s in sums]


def simulate():
    """Use 23-bit indices, guaranteed prime-size signal precision and adversarial rounding."""
    rng = Random(2026121823)
    for size in (1, 2):
        for j in range(300):
            positions = sorted(rng.sample(range(1, COUNT+1), size))
            if j == 0:
                positions = [COUNT] if size == 1 else [1, COUNT]
            if j == 1 and size == 2:
                positions = [COUNT-1, COUNT]
            terms = [(i, rng.randrange(PHASE)) for i in positions]
            exact = [sum(v*i**k for i, v in terms) % PHASE for k in range(3)]
            perturbed = [(v+rng.choice((-1, 1))) % PHASE for v in exact]
            assert decode(perturbed, COUNT) == positions
    print("Production-rank synthetic trials", 600)


def check_specialization(q, labels):
    """Check a selection of integer and rational rules modulo whole labels."""
    root = Fraction(-1, q)
    rules = [(lambda h: 1+q*h, lambda h: 1),
             (lambda h: h*h-3*h+11, lambda h: h+2),
             (lambda h: (h+17)**3, lambda h: h*h+7)]
    valid = failed = 0
    for numerator, denominator in rules:
        value = numerator(root)/denominator(root)
        for n in labels:
            h = (n-1)//q
            bottom = denominator(h)
            if gcd(n, bottom) > 1:
                failed += 1
                continue
            direct = numerator(h)*pow(bottom, -1, n) % n
            assert value.numerator*pow(value.denominator, -1, n) % n == direct
            valid += 1
    print("Specialization checks, skipped nonunit divisions", valid, failed)


def controls(factors, wheel, width, shift):
    q = prod(factors)
    top = q*(width+1)*wheel
    assert top < q**3 and all(fmpz(p).is_prime() for p in factors)
    started = process_time()
    multiplier, incomplete, struck = universal(q, wheel, width, shift)
    prep = process_time()-started
    rows = [[1+q*(c+wheel*d) for d in range(1, width+1)]
            for c in range(wheel) if gcd(1+q*c, wheel) == 1]
    labels = [n for row in rows for n in row]
    if shift == 0:
        check_specialization(q, labels)
    started = process_time()
    hits = {n for n in labels if fmpz(n).is_prime()}
    direct = process_time()-started
    started = process_time()
    residues = dict(zip(labels, map(int, remainder_tree(labels, multiplier)), strict=True))
    shared = process_time()-started
    assert {n for n, r in residues.items() if r} == hits
    short = dict(zip(labels, map(int, remainder_tree(labels, incomplete)), strict=True))
    uncovered = {n for n in labels if n not in hits and short[n]}
    minimum = lcm_tree(n for n in labels if n not in hits)
    assert multiplier % minimum == 0
    print("Grid q,W,T,b, labels, struck, primes", q, wheel, width, shift, len(labels),
          struck, len(hits))
    print("Bits actual/minimum, CPU prep/remainders/FLINT", multiplier.bit_length(),
          minimum.bit_length(), prep, shared, direct)
    print("Truncated bits, composites left visible", incomplete.bit_length(), len(uncovered))
    rng = Random(q)
    counts = Counter()
    checks = spoiled = rejected = 0
    timer = process_time()
    for j in range(250):
        first, last = rng.sample(rows, 2)
        if j % 9 == 0:
            last = first
        entries = {n: i for i, n in reversed(list(enumerate(first+last, 1)))}
        selected = sorted(i for n, i in entries.items() if n in hits)
        if len(selected) > 2:
            continue
        counts[len(selected)] += 1
        u = rng.getrandbits(top.bit_length()+50)
        weights = {i: rng.randint(1, WEIGHTS) for i in entries.values()}
        terms = [(i, u*residues[n]*weights[i] % n, n) for n, i in entries.items()]
        phase = read(terms)
        exact = exact_reads(terms)
        assert all((a-b) % PHASE in (0, 1) for a, b in zip(phase, exact))
        found = decode(phase, 2*width)
        assert found == selected, (found, selected, first, last)
        for i in found:
            n = (first+last)[i-1]
            assert any(verify(n, factors, a) for a in range(2, 16))
            checks += 1
        # Use the incomplete multiplier with exactly the same labels and weights.
        if len(uncovered.intersection(entries)) >= 2 and selected:
            contaminated = [(i, u*short[n]*weights[i] % n, n) for n, i in entries.items()]
            output = decode(read(contaminated), 2*width)
            spoiled += 1
            rejected += int(not set(output).intersection(selected))
    print("Trials by prime count, certificates, spoiled and missed, CPU", sorted(counts.items()),
          checks, spoiled, rejected, process_time()-timer)
    assert len(counts) == 3 and spoiled == rejected > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    bounds()
    simulate()
    controls((83, 137), 30030, 3, 0)
    controls((83, 137), 30030, 3, 1)
