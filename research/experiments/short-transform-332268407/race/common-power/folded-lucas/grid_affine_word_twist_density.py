"""Small-prime laws for twisted Gaussian norms, including the four conjugate choices."""
from collections import Counter
from fractions import Fraction
from math import comb, e, exp, expm1, fsum, isqrt, log1p
from time import process_time

from flint import ctx, fmpz

from grid_strip_holdout import small_primes


M = 1 << 21
PAIRS = 1280**2
CUTOFF = 40


def split_losses(r):
    """One label, conjugate pair, adjacent pair, triple, all four."""
    return (r*(2-r), 4*r*(1-r), r*(4-r*(6-3*r)),
            r*(6-r*(13-10*r)), r*(8-24*r*(1-r)))


def inert_losses(r, u):
    return (r*u, 2*r*u, r*u*(2-r), r*u*(3-2*r), 4*r*u*(1-r))


def histogram(probabilities):
    one, opposite, adjacent, three, four = probabilities
    moments = [1, 4*one, 2*opposite+4*adjacent, 4*three, four]
    return [sum((-1)**(j-i)*comb(j, i)*moments[j] for j in range(i, 5))
            for i in range(5)]


def count(q, m):
    """Enumerate Gaussian input residues and their products without choosing i mod q."""
    powers = Counter()
    strikes = double = 0
    for x in range(q):
        for y in range(q):
            a, b = (x << 3) % q, (y << 3) % q
            for _ in range(m.bit_length()-1):
                a, b = (a*a-b*b) % q, 2*a*b % q
            norm = (1-b)**2+a*a
            strikes += int(norm % q == 0)
            double += int(a == 0 and b == 1)
            if (x*x+y*y) % q:
                powers[a, b] += 1
    if q % (4*m) == 1:
        assert strikes == 2*m*q-m*m and double == m*m
        losses = split_losses(Fraction(m, q-1))
    elif q % (2*m) == 2*m-1:
        assert strikes == double == m
        losses = inert_losses(Fraction(m, q+1), Fraction(1, q-1))
    else:
        assert strikes == double == 0
        return 0

    result = Counter()
    for (a, b), left in powers.items():
        for (c, d), right in powers.items():
            survivors = 0
            for sign in (-1, 1):
                real = a*c-sign*b*d
                imag = b*c+sign*a*d
                for other in (-1, 1):
                    survivors += int(((1-other*imag)**2+real*real) % q != 0)
            result[survivors] += left*right
    size = sum(powers.values())**2
    exact = histogram([1-p for p in losses])
    assert all(result[j] == v*size for j, v in enumerate(exact))
    return size


def controls():
    cells = counts = labels = 0
    for q in small_primes(31):
        if q == 2:
            continue
        for d in range(1, 6):
            pairs = count(q, 1 << d)
            labels += pairs
            cells += q*q
            counts += int(pairs > 0)
    print("Residues, active small prime and exponent cases, weighted unit pairs",
          cells, counts, labels)


def progression(step, sign, bits, trial):
    """Sieve q = step*j + sign < 2^bits with j positive, including q itself."""
    length = ((1 << bits)-1-sign)//step+1
    mask = bytearray([1])*length
    mask[0] = 0
    for p in trial:
        if p == 2:
            continue
        pos = -sign*pow(step, -1, p) % p
        if step*pos+sign == p:
            pos += p
        if pos < length:
            mask[pos::p] = bytes(1+(length-pos-1)//p)
    return [step*j+sign for j, keep in enumerate(mask) if keep]


def screen(m, bits, trial):
    split = progression(4*m, 1, bits, trial)
    inert = progression(2*m, -1, bits, trial)
    if bits == CUTOFF:
        for step, sign, primes in ((4*m, 1, split), (2*m, -1, inert)):
            direct = [p for p in range(step+sign, 1 << bits, step) if fmpz(p).is_prime()]
            assert direct == primes
    split_log = [0.0]*5
    inert_log = [0.0]*5
    for p in split:
        for j, loss in enumerate(split_losses(m/(p-1))):
            split_log[j] += log1p(-loss)
    for p in inert:
        for j, loss in enumerate(inert_losses(m/(p+1), 1/(p-1))):
            inert_log[j] += log1p(-loss)
    probabilities = [exp(a+b) for a, b in zip(split_log, inert_log, strict=True)]
    print("m, bits, split and inert primes, inert rejection, retention",
          m, bits, len(split), len(inert), -expm1(inert_log[0]), probabilities[0])
    if bits in (CUTOFF, 42) and m == M:
        double_log = fsum(log1p(-(m/(p-1))**2) for p in split)+inert_log[0]
        print("First primes, modeled nonprimitive labels", split[0], inert[0],
              -4*PAIRS*expm1(double_log))
        print("Subset probabilities", probabilities)
        print("Expected quartets", [PAIRS*r for r in histogram(probabilities)])
        print("Independent quartets", [PAIRS*comb(4, j)*probabilities[0]**j
              *(1-probabilities[0])**(4-j) for j in range(5)])
        if bits == CUTOFF:
            assert round(probabilities[0], 10) == 0.7052929731
    return probabilities[0]


def fixed_norm_bound():
    """Pack the bit budget of t^m−1 into possible split primes in ascending order."""
    step = 4*M
    wheel = [(p, -pow(step, -1, p) % p) for p in small_primes(1 << 18) if p > 2]
    capacity = 160*M
    unit = 1 << 64
    upper = 0
    start = (1 << CUTOFF)//step
    width, chunk = 1 << 22, 1 << 11
    while capacity:
        mask = bytearray([1])*width
        for p, residue in wheel:
            pos = (residue-start) % p
            mask[pos::p] = bytes(1+(width-1-pos)//p)
        for offset in range(0, width, chunk):
            j = start+offset
            cost = (step*j+1).bit_length()-1
            weight = min(mask.count(1, offset, offset+chunk)*cost, capacity)
            denominator = (4*j-2)*cost
            upper += (weight*unit+denominator-1)//denominator
            capacity -= weight
            if capacity == 0:
                break
        start += width

    assert upper == 2644735712620053657
    print("Last wheel block, fixed-point cap, log cap, multiplier",
          j, upper, upper/unit, exp(upper/unit+1e-12))
    first = (1 << CUTOFF)//step
    theta = 4*first-1
    mgf = (e-1)*first/(4*(first-1))
    inert_start = (1 << CUTOFF)//(2*M)
    assert 2/(4*(M-1)*inert_start) < 1e-12
    tail = PAIRS*exp(mgf-theta*(log1p(4e-5)-1e-12))
    assert tail < 0.00197
    print("Model tail across all pairs", tail)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    controls()
    for bits in (32, 36, 38, 40, 42):
        trial = list(small_primes(isqrt(1 << bits)))
        for power in (21, 22):
            screen(1 << power, bits, trial)
    fixed_norm_bound()
    print("CPU seconds", round(process_time()-started, 3))
