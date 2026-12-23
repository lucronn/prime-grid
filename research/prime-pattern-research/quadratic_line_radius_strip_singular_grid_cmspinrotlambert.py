"""Reflection on cyclic tuples and finite sections of the resulting series."""

from collections import Counter
from math import comb, exp, isqrt, log, prod

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels
from quadratic_line_radius_strip_singular_grid_cmspinliftgcd import unrestricted
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors


def ordered(n, length):
    if length == 1:
        yield (n,)
        return
    for d in divisors(n):
        for rest in ordered(n//d, length-1):
            yield (d,)+rest


def rotate(values, j):
    return values[j:]+values[:j]


def necklace(values):
    return min(rotate(values, j) for j in range(len(values)))


def direct(n, length):
    return prod(comb(e+length-1, e) for _, e in factors(n))//length % 2


def grouped(n, depth, modulus=4):
    return sum(unrestricted(d, depth) for d in divisors(n) if d % modulus == 1) % 2


def rotations():
    stats = Counter()
    for n in range(7, 513, 8):
        for depth, length in enumerate((2, 4, 8)):
            words = Counter(necklace(values) for values in ordered(n, length))
            assert all(count == length for count in words.values())
            fixed = set()
            for word in words:
                if necklace(word[::-1]) != word:
                    continue
                aligned = [rotate(word, j) for j in range(length)
                           if all(word[(j-k) % length] == word[(j+k) % length]
                                  for k in range(length//2)) and word[j] % 4 == 1]
                assert len(aligned) == 1
                fixed.add(aligned[0])
            if length == 8:
                for h, a, b, c, k, _, _, _ in fixed:
                    assert (h, c, b, a, k, a, b, c) in fixed
                stats["paired"] += sum(word[1] != word[3] for word in fixed)
            assert len(words) % 2 == len(fixed) % 2 == direct(n, length) == grouped(n, depth)
            stats["tuples"] += length*len(words)
            stats["necklaces"] += len(words)
            stats["fixed"] += len(fixed)
    print("Rotations", dict(stats))


def shells():
    for low, high in ((3, 7), (8, 11)):
        stats = Counter()
        for k in range(low, high+1):
            for _, n in raw_labels(2*k+1):
                bits = [grouped(n, depth) for depth in range(3)]
                assert bits == [direct(n, length) for length in (2, 4, 8)]
                stats["labels"] += 1
                if n % 5 in (2, 3):
                    stats["selected"] += 1
                    stats["omit square"] += bits[0] != bits[1]
                    stats["omit fourth"] += bits[1] != bits[2]
        print("Shells", low, high, dict(stats))


def lambert(limit, modulus, residue, depth):
    """Expand the section by its geometric progressions before looking at labels."""
    terms = bytearray(limit+1)
    for d in range(1, modulus*limit+residue+1, 4):
        if unrestricted(d, depth) % 2 == 0:
            continue
        first = residue*pow(d, -1, modulus) % modulus
        offset = (d*first-residue)//modulus
        for j in range(offset, limit+1, d):
            terms[j] ^= 1
    return terms


def section_checks():
    stats = Counter()
    for modulus in (8, 16, 32, 64):
        for residue in range(7, modulus, 8):
            for depth in range(3):
                series = lambert(4096//modulus-1, modulus, residue, depth)
                for j, bit in enumerate(series):
                    assert bit == direct(modulus*j+residue, 2 << depth)
                    stats["terms"] += 1
    for y in range(4, 97, 4):
        for x in range(1, isqrt(2*y*y)+1, 2):
            n = 2*y*y-x*x
            for depth in range(3):
                assert grouped(n, depth) == direct(n, 2 << depth)
                stats["orientation"] += 1
                stats["mod 8 control"] += grouped(n, depth) != grouped(n, depth, 8)
    # A common inert factor allows both endpoints to be 3 or 5 modulo eight.
    for n in range(7, 4096, 8):
        stats["general wrong mod 8"] += grouped(n, 0, 8) != direct(n, 2)
    print("Sections", dict(stats))


def addresses():
    stats = Counter()
    for y in (16, 32, 48, 64):
        radius = isqrt(2*y*y)
        for step in (4, 8, 16, 32):
            q = 2*step
            for x0 in range(-step//2+1, step//2, 4):
                residue = -x0*x0 % q
                target = (2*y*y-x0*x0-residue)//q
                for depth in range(3):
                    f = lambert(target, q, residue, depth)
                    actual = expected = invalid = 0
                    for x in range(-radius+(x0+radius) % step, radius+1, step):
                        i = (x-x0)//step
                        shift = x0*i+step*i*i//2
                        n = 2*y*y-x*x
                        assert 0 <= shift <= target and q*(target-shift)+residue == n
                        if n % 5 not in (2, 3):
                            continue
                        invalid ^= f[target-shift]
                        if n % 7:
                            actual ^= f[target-shift]
                            expected ^= direct(n, 2 << depth)
                    assert actual == expected
                    stats["addressed"] += 1
                    stats["odd"] += actual
                    stats["omit seven"] += actual != invalid
    print("Queries", dict(stats))


def sharing():
    stats = Counter()
    for d in (8, 10):
        q = 1 << d
        for width in (4, 6):
            for b in (-11, -5, 1, 7):
                x = 1+q*b//2
                for u in (0, 1, 2):
                    # Fixed primes five and seven. Only positive centers are used.
                    large = (2 << (width+3))-35*u
                    for shift in (d, d//2):
                        y = large << shift
                        n = 2*y*y-x*x
                        assert n > 0 and n % q == q-1
                        assert (n+1)//q-1 == (2*y*y)//q-1-(b+q*b*b//4)
                        first = 2*((2 << (width+3)) << shift)**2-x*x
                        assert n % 35 == first % 35
                        stats["shared"] += 1
                        if shift == d:
                            address = 1 << (d+4)
                            diff = (n-first)//address
                            assert diff == (1 << (d-3))*((35*u)**2-(35*u << (width+5)))
                        else:
                            stats["lost address"] += (n-first) % (q*16) != 0
    print("Two scalings", dict(stats))


def crt(current, step, residue, modulus):
    return current+step*((residue-current)*pow(step, -1, modulus) % modulus)


def period_witnesses():
    stats = Counter()
    for d in (5, 7, 10):
        q = 1 << d
        root = next(s for s in range(1, q, 2) if (7*s*s+1) % q == 0)
        for period in range(1, 129):
            primes = [p for p in (3, 11, 19, 23, 31, 43) if period % p][:3]
            choices = {1: [], -1: []}
            for p in primes:
                for sign in (1, -1):
                    value = -sign*q*period*pow(7, -1, p) % p
                    z = pow(value, (p+1)//4, p)
                    if z*z % p == value:
                        if (7*z*z+sign*q*period) % (p*p) == 0:
                            z += p
                        choices[sign].append((p, z))
            sign = max(choices, key=lambda e: len(choices[e]))
            assert len(choices[sign]) >= 2
            s = crt(root, q, 1, 7)
            step = 7*q
            for p, z in choices[sign][:2]:
                s = crt(s, step, z, p*p)
                step *= p*p
            for start in (0, q, q*q):
                lower = start+period*(sign < 0)
                base = isqrt((lower+1)*q//7)+1
                chosen = base+(s-base) % step
                n = 7*chosen**2
                j = (n+1)//q-1
                assert j >= lower and n % q == q-1 and chosen % 7
                other = n+sign*q*period
                assert other > 0
                for p, _ in choices[sign][:2]:
                    assert other % p == 0 and (other//p) % p
                stats[sign] += 1
    log_r = 20000*log(2)
    log_b = 40*log(2)
    assert log(log_r/(3*(1+log_b))) > 5
    assert 2.25*(1+log(4)/log_b) < 2.4
    assert 2.25*log_r*exp(-50) < 1e-16
    for g in (166490646-19, 332981295-118490646-2):
        assert 2.25*(g+2)/(1 << 40) < .001
        assert (g+118490646+1)//2+4000010 < g-10000000
    print("One-step witnesses", dict(stats))


def section_rank():
    # Certify the diagonal and vanishing triangle using only local exponents.
    d = 8
    q = 1 << d
    for cut, width in ((3, 4), (4, 8)):
        step = 7
        residue = 1
        witnesses = {}
        for shift in range(1, width+1):
            primes = []
            for p in range(3, 1024, 2):
                if step % p == 0 or shift % p == 0 or factors(p) != [(p, 1)]:
                    continue
                z = next((r for r in range(1, p) if (7*r*r+shift*q) % p == 0), None)
                if z is None:
                    continue
                if (7*z*z+shift*q) % (p*p) == 0:
                    z += p
                residue = crt(residue, step, z, p*p)
                step *= p*p
                primes.append(p)
                if len(primes) == 2:
                    break
            assert len(primes) == 2
            witnesses[shift] = primes
        for a in range(width+1):
            base = q << cut
            root = next(r for r in range(1, base, 2) if (7*r*r+1-(a+1)*q) % base == 0)
            s = crt(residue, step, root, base)
            j = (7*s*s+1)//q-1
            assert j % (1 << cut) == a and s % 7
            for shift in range(1, width-a+1):
                n = 7*s*s+shift*q
                assert all(n % p == 0 and n % (p*p) != 0 for p in witnesses[shift])
        print("Certified triangular order", width+1)
    x = 1 << 32
    b = 1 << 20
    size = 1 << 16
    assert 1+28*size*x*x < 1 << 85
    assert log(b)+log(4)+2+2*size*log(b)/(b-1) < 19.1
    assert 2*19.1+4*size*85*log(2)/x < 39 < 42 < 2*(log(x)-1)
    assert 118490646+2*(17+3+4*85*size)+4 < 166490646-19


if __name__ == "__main__":
    rotations()
    shells()
    section_checks()
    addresses()
    sharing()
    period_witnesses()
    section_rank()
