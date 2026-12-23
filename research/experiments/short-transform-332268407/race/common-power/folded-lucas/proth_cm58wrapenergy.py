"""Mirror the real and 3-adic expansions of an interval autocorrelation."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_cm58wrapmoveperiod import floor_sum
from proth_cm58wrapcollision import FIRST, M


def overlap(n, a):
    """Count 1 <= x <= T whose distance from ax to nZ is at most T."""
    t = n//3
    return floor_sum(t, n, a, a+t)-floor_sum(t, n, a, a-t-1)


def prefix(n, r):
    """Numerator H/3^r on the real side and R modulo 3^(r+1)."""
    real = n//3
    residue = -real
    power = a = 1
    for _ in range(r):
        a = 3*a % n
        value = overlap(n, a)
        power *= 3
        real = 3*real+2*value
        residue -= 2*power*value
    return power, real, residue


def observed_period(n):
    a = 3
    period = 1
    while a != 1 and a != n-1:
        a = 3*a % n
        period += 1
    return period


def reference(n):
    period = observed_period(n)
    power, real, _ = prefix(n, period)
    return Fraction(real-n//3, power-1)


def reconstruct(n):
    """No advance knowledge of the actual period or the prime bit."""
    t = n//3
    cap = 3**((n-1)//2)-1
    r = (n-1)//2
    while t*cap**2 >= 3**(2*r+1):
        r += 1
    power, real, residue = prefix(n, r)
    middle = Fraction(2*(real-power*residue)+t, 6*power**2)
    result = residue + 3*power*middle.limit_denominator(cap)
    assert real <= power*result <= real+t
    return r, result


def grid_counts(n, maximum_extra=12):
    """Numbers of compatible numerators for r = h through h + maximum_extra."""
    h = (n-1)//4
    t = n//3
    den = 3**(2*h)-1
    power, real, residue = prefix(n, h-1)
    a = pow(3, h-1, n)
    for extra in range(maximum_extra+1):
        power *= 3
        a = 3*a % n
        value = overlap(n, a)
        real = 3*real+2*value
        residue -= 2*power*value
        first = (den*(power*residue-real)+6*power**2) % (12*power**2)
        yield (den*t-first)//(12*power**2)+1


def mirror(n, center, radius):
    """Report first failed symmetry or parity check, allowing a surviving result."""
    if overlap(n, center) % 2:
        return 0
    left = right = center
    inverse = pow(3, -1, n)
    for lag in range(1, radius+1):
        left = left*inverse % n
        right = right*3 % n
        if overlap(n, left) != overlap(n, right):
            return lag
    return None


def small():
    digest = sha256()
    grid_digest = sha256()
    cases = primes = recovered = 0
    direct = recovery = lattice = 0.
    exits = Counter()
    window = Counter()
    table = []
    for n in range(17, 20001, 24):
        m = ((n-1) & (1-n)).bit_length()-1
        if (n-1) >> m >= 2**m:
            continue
        prime = bool(fmpz(n).is_prime())
        start = process_time()
        energy = reference(n)
        direct += process_time()-start
        cases += 1
        primes += prime
        num, den = energy.as_integer_ratio()
        assert (den & -den) <= 2**m
        assert ((den & -den) == 2**m) == prime
        digest.update(f"{n} {fmpz(num)} {fmpz(den)}\n".encode("ascii"))
        if n <= 1217:
            start = process_time()
            r, value = reconstruct(n)
            recovery += process_time()-start
            assert value == energy
            recovered += 1
            if n in (17, 41, 161, 353, 929, 1217):
                table.append((n, observed_period(n), r, den.bit_length()))
        start = process_time()
        amounts = list(grid_counts(n))
        grid_digest.update((" ".join(map(str, [n, *amounts]))+"\n").encode("ascii"))
        extra = amounts.index(0) if 0 in amounts else None
        lattice += process_time()-start
        failure = mirror(n, pow(3, (n-1)//4, n), 2)
        window[prime, failure] += 1
        assert not prime or extra is None
        if extra is not None:
            assert failure is not None and failure <= extra
        exits[prime, extra] += 1
        for a in (1, 3, n-1, pow(3, (n-1)//4, n)):
            literal = sum(min(x*a % n, -x*a % n) <= n//3 for x in range(1, n//3+1))
            assert literal == overlap(n, a)
    assert digest.hexdigest() == "5894fe0357263341f5ccb9a07a807fea1763eeab460f8fb611305dcb29bcf0c6"
    assert grid_digest.hexdigest() == "d3403243a36c34ce089f9ae42fbcbb7ca0b8a203b28d638ea6fe1e9e1155aac8"
    print("Cases, prime count, recovered without period", cases, primes, recovered)
    print("n, observed period, reconstruction lags, denominator bits", table)
    print("Reference, reconstruction, grid CPU", direct, recovery, lattice)
    print("Grid exits by offset", exits, flush=True)
    print("Corresponding mirror exits by offset", window)


def compare():
    full = Counter()
    for m in range(3, 21):
        for k in range(1, min(2**m, 8192), 2):
            n = (k << m)+1
            if n % 3 != 2:
                continue
            center = pow(3, (n-1)//4, n)
            failure = mirror(n, center, 4)
            prime = bool(fmpz(n).is_prime())
            assert (center**2 % n == n-1) == prime
            assert not prime or failure is None
            full[prime, failure] += 1
    print("Small first mirror failures", full)
    n = 199_091_027_969
    assert n == 1+(47467 << 22) == 29*6865207861
    center = pow(3, (n-1)//4, n)
    assert mirror(n, center, 5) == 5
    print("Composite passing radius four", n, center, center**2 % n)
    for lag in range(6):
        pair = [overlap(n, pow(3, (n-1)//4+j, n)) for j in (-lag, lag)]
        print("Lag and two counts", lag, *pair)


def benchmark():
    for m, first in ((607, 700109), (659, 64500391)):
        labels = [1+((29*(FIRST+6*i)**2) << m) for i in range(first, first+512)]
        expected = [bool(fmpz(n).is_prime()) for n in labels]
        ordinary, powering, screening = [], [], []
        for _ in range(3):
            start = process_time()
            good = [pow(fmpz(3), (n-1)//2, fmpz(n)) == n-1 for n in labels]
            powered = process_time()
            centers = [int(pow(fmpz(3), (n-1)//4, fmpz(n))) for n in labels]
            grouped = process_time()
            failures = [mirror(n, a, 1) for n, a in zip(labels, centers, strict=True)]
            done = process_time()
            ordinary.append(powered-start)
            powering.append(grouped-powered)
            screening.append(done-grouped)
            assert good == expected
            assert all(fail is None for prime, fail in zip(good, failures, strict=True) if prime)
        print("m, labels, primes, exits", m, len(labels), sum(expected), Counter(failures))
        print("Median ms Proth, center power, three-overlap screen",
              *(round(1000*median(samples), 3) for samples in (ordinary, powering, screening)))


def scale():
    # The smallest raw k already exceeds 2^28.
    assert 29*FIRST**2 > 2**28
    bits = M+26
    assert (29*FIRST**2 << 3)//3 > 13
    print("Every label needs >2^b initial lags before a grid rejection, b =", bits)
    print("Depth from 3 to unwrapped central power, at least", bits+1)


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    small()
    compare()
    benchmark()
    scale()
    print("Total CPU", process_time()-started)

