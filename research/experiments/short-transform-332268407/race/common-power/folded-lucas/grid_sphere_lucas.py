"""Shared doubling-chain Lucas certificate for the power-of-two sphere family."""
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_translate_family import B, COUNTS, E, J, R, lucas


def candidate(r, b, j):
    """A positive family member, with the required signs at two and three."""
    if b < 1 or r < 2*b+2 or j % 2 == 0:
        raise ValueError("Out of range for the Lucas certificate")
    top = (2 << (2*b))-j*j
    if top <= 0:
        raise ValueError("The modulus must be positive")
    if (1+pow(2, r, 3)*j) % 3 == 0:
        raise ValueError("Expected n congruent to 7 modulo 24")
    return (top << (2*r))-(j << (r+1))-1


def powers(n, r):
    """V_(2^r) and V_(2^(2r-1)) for seed four, keeping just two residues."""
    x = 4
    for _ in range(r):
        x = (x*x-2) % n
    y = x
    for _ in range(r-1):
        y = (y*y-2) % n
    return x, y


def odd_trace(x, k, n):
    """D_k(x) for positive odd k. Each extra binary digit costs two products."""
    assert k > 0 and k % 2
    if k == 1:
        return x
    a, b = x, (x*x-2) % n
    for bit in bin(k)[3:-1]:
        middle = (a*b-x) % n
        if bit == "0":
            a, b = (a*a-2) % n, middle
        else:
            a, b = middle, (b*b-2) % n
    return (a*b-x) % n


def term(x, y, n, b, j):
    top = (2 << (2*b))-j*j
    return (odd_trace(y, top, n)+odd_trace(x, abs(j), n)) % n


def certify(r, b, j):
    n = candidate(r, b, j)
    return term(*powers(n, r), n, b, j) == 0


def prime_product(r, b, labels):
    """Use a single common modulus and one terminal gcd on a small batch."""
    labels = tuple(labels)
    if not labels or len(set(labels)) != len(labels):
        raise ValueError("Expected distinct labels in a nonempty batch")
    modulus = prod(candidate(r, b, j) for j in labels)
    x, y = powers(modulus, r)
    result = 1
    for j in sorted(set(map(abs, labels))):
        result = result*term(x, y, modulus, b, j) % modulus
    return gcd(result, modulus)


def controls():
    cases = primes = batches = shared = repetitions = 0
    for b in range(1, 9):
        bound = isqrt(2 << (2*b))
        for r in (2*b+2, 2*b+3, 2*b+7):
            labels = []
            expected = accumulated = 1
            common = False
            for j in range(-bound, bound+1):
                a = 1+(j << r)
                if not j % 2 or a % 3 == 0:
                    continue
                n = candidate(r, b, j)
                assert n == (1 << (2*r+2*b+1))-a*a
                truth = bool(fmpz(n).is_prime())
                assert n % 24 == 7 and certify(r, b, j) == truth == lucas(n)
                s = a*pow(2, -r-b, n) % n
                assert s*s % n == 2
                assert fmpz(2+s).jacobi(n) == fmpz(2-s).jacobi(n) == 1
                top = (2 << (2*b))-j*j
                h = (top << (r-1))-j
                assert n+1 == h << (r+1) and h % 2
                cases += 1
                if truth:
                    primes += 1
                    expected *= n
                labels.append(j)
                common |= gcd(n, accumulated) > 1
                accumulated *= n
            if b <= 5:
                assert prime_product(r, b, labels) == expected
                shared += common
                repetitions += len(labels)-len(set(map(abs, labels)))
                batches += 1
    print("Candidates, primes, batches, batches sharing divisors, duplicate terms",
          cases, primes, batches, shared, repetitions)


def operation_counts():
    """Evaluate the extreme costs using only the short multipliers."""
    low = (2 << (2*B))-J*J
    assert (R, B, E) == (166_096_393, 27, 332_192_841)
    assert low.bit_length() == 27 and J.bit_length() == 28
    assert J % 12 == 11 and ((1 << 26)+1) % 12 == 5
    costs = []
    for j in (J, -1, (1 << 26)+1):
        length = ((2 << (2*B))-j*j).bit_length()
        old = 3*(R-1)+2*length
        new = 2*R-1+2*(length+abs(j).bit_length()-2)
        costs.append((old, new))
    assert costs == [(498289230, 332192891), (498289286, 332192893),
                     (498289286, 332192945)]
    survivors = sum(entry[0] for entry in COUNTS.values())
    print("Endpoint costs (old, new)", costs)
    print("Trial survivors, all tests product bounds", survivors,
          survivors*min(c[1] for c in costs), survivors*max(c[1] for c in costs))
    print("One dense combined residue, lower and upper bytes",
          survivors*(2*R+26)//8+1, (survivors*E+7)//8)


def benchmark():
    labels = ((1 << 26)-1, 1-(1 << 26), (1 << 26)+5, -(1 << 26)-5)
    for r in (127, 255, 511, 1023):
        timings = {False: [], True: []}
        for run in range(4):
            result = {}
            for fast in (bool(run % 2), not bool(run % 2)):
                start = process_time()
                if fast:
                    result[fast] = [certify(r, B, j) for j in labels]
                else:
                    result[fast] = [lucas(candidate(r, B, j)) for j in labels]
                timings[fast].append(1000*(process_time()-start)/len(labels))
            assert result[False] == result[True]
        old, new = (median(timings[key]) for key in (False, True))
        print("Bits, original and shared ms per label, ratio",
              candidate(r, B, labels[0]).bit_length(), round(old, 4), round(new, 4),
              round(old/new, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    controls()
    operation_counts()
    benchmark()
    print("CPU seconds", round(process_time()-started, 4))
