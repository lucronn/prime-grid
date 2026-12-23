"""Check the shared inert sieve and discriminant-only projection intervals."""

from collections import Counter
from fractions import Fraction as F
from itertools import islice
from math import gcd, isqrt, prod

from gfn_theta_line_circle_auxiliary import compatible_pairs
from gfn_theta_line_circle_unit import successors


def primes_through(limit):
    return [p for p in range(2, limit+1)
            if all(p % d for d in range(2, isqrt(p)+1))]


def character(n):
    return (0, 1, 0, -1, 0, -1, 0, 1)[n % 8]


def harmonic():
    size = 1000
    primes = primes_through(size)
    inert = [False]+[all(n % p or character(p) == -1 for p in primes)
                     for n in range(1, size+1)]
    count = [0]*(size+1)
    for a in range(1, size+1):
        if inert[a]:
            for b in range(1, size//a+1):
                count[a*b] += inert[b]
    missing = 0
    reciprocal = weight = F(0)
    for n in range(1, size+1, 2):
        result = sum(count[d]*character(n//d) for d in range(1, n+1) if n % d == 0)
        expected = sum(inert[r] for r in range(1, isqrt(n)+1) if n % (r*r) == 0)
        assert result == expected
        missing += result != 1
        if inert[n]:
            reciprocal += F(1, n)
            if all(n % (p*p) for p in primes):
                weight += F(1, prod(p-1 for p in primes if n % p == 0))
        assert weight >= reciprocal
    assert missing
    constant = sum(F(1, d*d) for d in range(1, size+1) if inert[d])
    assert constant > F(11974, 10000)
    ell = sum(F(1, (2*j+1)*2**(j+1)) for j in range(20))
    assert ell + F(1, 2**20) < F(624, 1000)
    log_min, log_max = 53400000*F(69314, 100000), 53400000*F(69315, 100000)
    first = (log_min/2)**2/(F(624, 1000)*(log_max+1)+2)
    second = F(11974, 10000)*(log_min-10020)/(2*(F(624, 1000)+F(2, 10000)))
    assert first > 3850**2 and second > 5957**2
    print("Harmonic coefficients, omitted corrections, two certified floors",
          size//2, missing, isqrt(int(first)), isqrt(int(second)))


def progression(d, modulus, maximum, forbidden):
    if any(modulus % p == d % p == 0 for p in forbidden):
        return []
    length = (maximum-d)//modulus+1
    keep = bytearray([1])*length
    for p in forbidden:
        if modulus % p:
            start = -d*pow(modulus, -1, p) % p
            for index in range(start, length, p):
                keep[index] = 0
    result = []
    for j, flag in enumerate(keep):
        delta = d+j*modulus
        if flag and (delta % 8 in (1, 7) or delta % 16 in (2, 14)):
            result.append(delta)
    return result


def candidates(order, modulus, cutoff):
    maximum = 2*order**2
    forbidden = [p for p in primes_through(cutoff) if character(p) == -1]
    rows = {d: progression(d, modulus, maximum, forbidden)
            for d in range(1, min(modulus, maximum)+1)}
    flat = set()
    for delta in range(1, maximum+1):
        odd = delta//gcd(delta, 2)
        if character(odd) == 1 and all(odd % p for p in forbidden):
            flat.add(delta)
    assert sorted(delta for row in rows.values() for delta in row) == sorted(flat)
    small = F(1)
    for d in range(3, cutoff+1, 2):
        if all(d % p for p in primes_through(d) if p not in forbidden):
            small += F(1, d)
    for r, step in ((1, 8), (7, 8), (2, 16), (14, 16)):
        batch = range(r, maximum+1, step)
        if batch:
            assert sum(d in flat for d in batch)*small <= len(batch)-1+cutoff**2
    return rows, flat


def direction_checks():
    passed = dropped = wrong = retained = redundant = 0
    for order, modulus, cutoff in ((3, 5, 3), (7, 21, 5), (15, 35, 13), (34, 77, 31),
                                   (63, 385, 47), (128, 35, 79)):
        _, flat = candidates(order, modulus, cutoff)
        points = Counter(2*a*a-c*c for a in range(1, order+1) for c in range(a+1)
                         if gcd(a, c) == 1)
        assert set(points) <= flat
        passed += sum(points.values())
        dropped += sum(amount for d, amount in points.items() if d % 2 == 0)
        wrong += sum(amount for d, amount in points.items() if d % 7 == 0)
        retained += len(flat)
        redundant += len(flat)-len(points)
    assert dropped and wrong and redundant
    print("Primitive directions, lost even, lost split, retained, unrepresented",
          passed, dropped, wrong, retained, redundant)


def interval(n, delta, order, height):
    low = isqrt((delta*n-1)//2)+1
    numerator = delta**2*n*order**4 + 4*height**2
    numerator += isqrt((4*height*delta*order**2)**2*n)
    return low, isqrt(numerator//(2*delta*order**4))


def direct_clip(n, delta, order, height, u):
    if 2*u*u < delta*n:
        return False
    left = (2*u*u+delta*n)*delta*order**4-4*height**2
    return max(0, left)**2 <= 8*u*u*delta**3*n*order**8


def window_checks():
    cases = returned = signed = repeated = singular = 0
    for order, wheel, cutoff, chunk in ((5, (5, 7), 5, 3), (11, (7, 11), 7, 5),
                                        (17, (5, 7, 11), 13, 21)):
        modulus = prod(wheel)
        squares = {v*v % modulus for v in range(modulus)}
        rows, _ = candidates(order, modulus, cutoff)
        for n in (49, 89, 161, 257, 641, 5041, 32769):
            height = isqrt(n)+1
            singular += gcd(n, modulus) > 1
            for d, row in rows.items():
                if not row:
                    continue
                choices = compatible_pairs(wheel, (), d*n)
                lists = []
                while group := list(islice(choices, chunk)):
                    lists.append(sorted(u for _, u in group))
                for delta in row:
                    low, high = interval(n, delta, order, height)
                    actual = sorted(u for part in lists for u in successors(low, high, modulus, part))
                    expected = []
                    for u in range(low-1, high+2):
                        assert direct_clip(n, delta, order, height, u) == (low <= u <= high)
                        value = 2*u*u-delta*n
                        if low <= u <= high and value % modulus in squares:
                            expected.append(u)
                            if isqrt(value)**2 == value:
                                signed += 1+(value != 0)
                    assert actual == expected
                    cases += 1
                    returned += len(actual)
                    repeated += len(lists)-1
    assert signed and repeated and singular
    print("Clips, projected returns, signed square hits, repeats, nonunit levels",
          cases, returned, signed, repeated, singular)


def physical():
    cap = F(126, 10**6)
    rate = F(14, 100000)
    assert F(3, 4)*(1+F(1, 2**100))/5957 < cap
    assert F(3, 4)*(1+F(1, 2**100))/3850 < F(2, 10000)
    assert 102*F(1, 2**23)+cap+3*F(1, 2**23)+F(1, 2**100) < rate
    for b in range(54580587, 54580612):
        assert 55750669+53400000 < 2*b-10000
        assert 2*b-3-2*53400000 > 100
        assert 2*b+1-55677916 < 53483308
        assert 109146665-55677916-54566300 < -1097501
        assert 109146665+1000 < 2*b
        assert 55750669-53900000 < 166096418-3*b
        assert 166096418-3*b-2354687 <= -30
        assert 55750669//2+2354687 < b-1000
    print("Widths, discriminator rate, whole traversal ceiling", 25, float(cap), float(rate))


if __name__ == "__main__":
    harmonic()
    direction_checks()
    window_checks()
    physical()
