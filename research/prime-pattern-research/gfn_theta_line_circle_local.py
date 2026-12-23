"""Ordinary Gaussian address digits, then a signed projective digit."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import isqrt

from gfn_theta_line_circle_cofactor import EXTRA, LOG_HIGH, LOG_LOW, N, exp_upper, net, up
from gfn_theta_line_circle_project import B, MASS, conditional
from gfn_theta_line_linear import FLOOR, rate
from structure import primes_through


SQUARE = F(".000291")
RISK = 2*EXTRA*N/MASS**2
SCALE = 10**9
SIGNS = ((1, -1, 1, -1), (1, -1, -1, 1), (1, 1, -1, -1))


def rounded_weights():
    values = [conditional(k) for k in range(1, 8)]
    return [0]+[-(-x.numerator*SCALE//x.denominator) for x in values]


def extend(tail, width, r):
    """Ordered pair counts at each effective precision threshold."""
    radix = 1 << r
    size = width*radix
    result = []
    for j, count in enumerate(tail):
        safe = min(radix, 1 << j)
        result.append((radix-safe)*width*(size-1)+safe*count)
    return tuple(result)


def thresholds(bits):
    counts, width = (0,)*7, 1
    for r in reversed(bits):
        counts = extend(counts, width, r)
        width <<= r
    return counts


def risk(weights, counts, width):
    payment = sum(x*(weights[i+1]-weights[i]) for i, x in enumerate(counts))
    return up(RISK*payment/(width*SCALE))


def separate(weights, bits):
    total = 0
    width = 1 << sum(bits)
    for r in bits:
        d = 1 << r
        total += F(width-1, d)*sum((1 << j)*weights[j+1] for j in range(r))
        width //= d
    return up(RISK*total/SCALE)


def score(error, rho=D(".99")):
    mean = N*rate(25, rho)
    return net(rho, SQUARE+error)+(-mean).exp()-(-mean+D(".17")*mean**2).exp()


def grid(weights):
    for lower in (2, 1):
        best = {}
        stack = [((), 0, (0,)*7)]
        tested = 0
        while stack:
            bits, b, counts = stack.pop()
            if bits and b >= 2 and bits[0] >= 2:
                calls = 23-b+len(bits)
                debit = sum(x*(weights[i+1]-weights[i]) for i, x in enumerate(counts))
                scaled = debit << (14-b)
                if calls not in best or (scaled, bits) < best[calls]:
                    best[calls] = scaled, bits
                tested += 1
            for r in range(lower, min(7, 14-b)+1):
                stack.append(((r,)+bits, b+r, extend(counts, 1 << b, r)))
        print("Minimum digit, schedules", lower, tested)
        for calls, (_, bits) in sorted(best.items()):
            debit = risk(weights, thresholds(bits), 1 << sum(bits))
            assert (score(debit) >= FLOOR) == (calls >= 16)
            if 15 <= calls <= 17:
                print("Calls, digits, separate, joint, floors", calls, bits,
                      float(separate(weights, bits)), float(debit),
                      *(round(score(debit, rho), 10) for rho in (D(1), D(".99"))))
        assert best[16][1] == (2, 2, 3, 4)


def signed_product():
    """Fourth power of a bound for the reciprocal product at 1 mod 8."""
    limit = 2**16
    scale = 10**12
    partial = scale//2
    for p in primes_through(limit)[1:]:
        num = (p-1)**4 if p % 8 == 1 else (p*p-1)**2
        partial = -(-partial*num//p**4)
    eta = 1/(2*(B*LOG_LOW)**2)
    ceiling = F("1.782")*B*LOG_HIGH*(1+eta)*F(partial, scale)
    for row in SIGNS:
        s = sum(row[(k//2) % 4]*(scale//k) for k in range(1, 1024, 2))
        err = F(2, 1024)+F(512, scale)
        assert F(s, scale)-err > F(".6")
        ceiling *= F(s, scale)+err
    # The full prime-power tail of each signed log and the base-cutoff error.
    bound = 16/(B*LOG_LOW)+F(4, 2**64)
    ceiling *= exp_upper(3*bound)
    result = isqrt(isqrt(int(ceiling)))+1
    assert (result-1)**4 <= ceiling < result**4 and result <= 50
    return result


def signed_price(weights):
    c = signed_product()
    first = risk(weights, extend((0,)*7, 256, 2), 1024)
    last = up(RISK*255*c)
    direct = up(RISK*511*c)
    print("C, first, last, floors", c, float(first), float(last),
          *(round(score(first+last, rho), 10) for rho in (D(1), D(".99"))))
    print("Direct 512, score", float(direct), round(score(direct), 10))
    assert score(first+last) >= FLOOR > score(direct)


def path(length, bits, index, low):
    """The digit of a rank at each level in the specified traversal."""
    result = []
    for r in bits:
        radix = 1 << r
        length //= radix
        if low:
            index, digit = divmod(index, radix)
        else:
            digit, index = divmod(index, length)
        result.append(digit)
    return result


def direct_thresholds():
    checked = 0
    for bits in ((1, 1, 2), (2, 2), (2, 3), (3, 1, 2), (2, 2, 3)):
        width = 1 << sum(bits)
        for low in (False, True):
            paths = [path(width, bits, i, low) for i in range(width)]
            counts = [0]*7
            for a, b in product(paths, repeat=2):
                if a == b:
                    continue
                k = 0
                for r, x, y in zip(bits, a, b):
                    if y:
                        k = max(k, r+1-(y & -y).bit_length())
                    if x != y:
                        break
                for t in range(k):
                    counts[t] += 1
                checked += 1
            assert tuple(counts) == thresholds(bits)
    print("Ordered paths", checked)


def read(counts, bits, low, signed=None):
    active = list(range(len(counts)))
    for r in bits:
        d = 1 << r
        h = len(active)//d
        labels = [j % d if low else j//h for j in range(len(active))]
        reply = sum(tag*counts[i] for tag, i in zip(labels, active)) % d
        active = [i for tag, i in zip(labels, active) if tag == reply]
    if signed is None:
        assert len(active) == 1
        return active[0]
    modulus = 2*len(active)
    reply = sum(a*signed[i] for a, i in enumerate(active)) % modulus
    address = min(reply, (-reply) % modulus)
    return active[address] if address < len(active) else None


def clear(counts, prime, bits, low):
    active = list(range(len(counts)))
    for r in bits:
        d = 1 << r
        h = len(active)//d
        tags = [j % d if low else j//h for j in range(len(active))]
        if any(tag*counts[i] % d for tag, i in zip(tags, active) if i != prime):
            return False
        wanted = tags[active.index(prime)]
        active = [i for i, tag in zip(active, tags) if tag == wanted]
    return True


def small_checks():
    checked = clean = missed = multi = 0
    for bits, alphabet in (((1, 1), (0, 1, 2, 4)), ((2, 1), (0, 1, 2))):
        for counts in product(alphabet, repeat=1 << sum(bits)):
            if 1 not in counts:
                continue
            for low in (False, True):
                checked += 1
                index = read(counts, bits, low)
                if all(clear(counts, i, bits, low) for i, value in enumerate(counts) if value == 1):
                    assert counts.count(1) == 1 and counts[index] == 1
                    clean += 1
                elif counts[index] != 1:
                    missed += 1
                    multi += counts.count(2) > 1
    print("Boards, clean, misses outside promise, multi", checked, clean, missed, multi)
    assert clean and missed and multi


def circle(n):
    ordinary = signed = 0
    for y in range(4, isqrt(n)+1, 4):
        x = isqrt(n-y*y)
        if x*x+y*y == n:
            ordinary += 1
            signed += (-1)**(y//4)
    return ordinary, signed


def literal():
    tests = negatives = toggles = skipped = 0
    primes = primes_through(1200)
    seen = set()
    for H in (40, 3112):
        for i in range(128):
            n = 1+H*(1+3*i)
            assert n < primes[-1]**2 and n not in seen and n % 24 == 17
            seen.add(n)
            ordinary, signed = circle(n)
            left, factors = n, []
            for p in primes:
                if p*p > left:
                    break
                while left % p == 0:
                    factors.append(p)
                    left //= p
            if left > 1:
                factors.append(left)
            if len(factors) != len(set(factors)):
                skipped += 1
                continue
            assert ordinary == (1 << (len(factors)-1))*all(p % 4 == 1 for p in factors)
            assert abs(signed) == ordinary*all(p % 8 == 1 for p in factors)
            negatives += len(factors) == 1 and signed == -1
            toggles += ordinary > 0 and signed == 0
            tests += 1
    assert negatives and toggles and skipped
    assert circle(65) == (2, 0)
    assert circle(17) == (1, -1) and circle(73) == (1, 1)
    assert circle(17*11**2) == (1, -1)
    assert abs(circle(17*41)[1]) == 2
    print("Literal squarefree, negative primes, cancellations, skipped", tests, negatives, toggles, skipped)


def address_checks():
    checks = 0
    values = [0]*1024
    for i in range(1024):
        values[i] = 1
        for sign in (1, -1):
            signed = values.copy()
            signed[i] = sign
            for low in (True, False):
                assert read(values, (2,), low, signed) == i
                checks += 1
        values[i] = 0
    print("Signed address controls", checks)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        weights = rounded_weights()
        grid(weights)
        signed_price(weights)
    direct_thresholds()
    small_checks()
    literal()
    address_checks()
