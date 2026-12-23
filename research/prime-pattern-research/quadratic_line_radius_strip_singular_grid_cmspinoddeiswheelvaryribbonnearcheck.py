"""Near-square labels, opposite traces, two power sums and the full proof price."""

from collections import Counter
from decimal import Decimal as Dec, getcontext
from itertools import combinations
from math import ceil, comb, factorial, gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeislist import TagField
from quadratic_line_radius_strip_singular_grid_quartet_check import is_prime
from structure import primes_through
from theta_decode import Field, decode, moments


def half(b, n, replay):
    left, right = 2, -7 if replay else 7
    for bit in bin(b)[3:]:
        side = left if bit == "0" else right
        if replay:
            even, odd = 1-2*side*side, (left+right)**2+1
        else:
            even, odd = 2*side*side-1, (left-right)**2+1
        left, right = (even % n, odd % n) if bit == "0" else (odd % n, even % n)
    return -2*left if replay else 2*left


def chain(value, steps, n, replay):
    for _ in range(steps):
        value = (2-value*value if replay else value*value-2) % n
    return value


def checkpoint(b, d, n, replay):
    saved = chain(half(b, n, replay), d-1, n, replay)
    left, right = saved, (saved*saved-2) % n
    for bit in bin(b)[3:]:
        if replay:
            low, high = left*left % n, right*right % n
            twice = (low+high-(left-right)**2) % n
            odd = (twice+(twice & 1)*n)//2-saved
            even = (low if bit == "0" else high)-2
        else:
            odd = left*right-saved
            even = (left if bit == "0" else right)**2-2
        left, right = (even % n, odd % n) if bit == "0" else (odd % n, even % n)
    return chain(left, d-2, n, replay), saved


def direct(index, n):
    # Coefficients of (2+sqrt(3))^index, independently of either trace ladder.
    left, right = 1, 0
    for bit in bin(index)[2:]:
        left, right = (left*left+3*right*right) % n, 2*left*right % n
        if bit == "1":
            left, right = (2*left+3*right) % n, (left+2*right) % n
    return 2*left % n


def proofs(widths):
    stats = Counter()
    small = prod(primes_through(31))
    for width in widths:
        for d in range(2*width+4, 2*width+7):
            for b in range(1, 1 << width, 2):
                length = 1+(b << (d-1))
                if length % 3:
                    continue
                n = length*length-2
                modulus = 1 << d
                c = b*b*(modulus//4)+b
                assert n == modulus*c-1 and n % 24 == 7
                assert (c-1)//(modulus-1) <= 1 << (2*width-2)
                high, low = checkpoint(b, d, n, False)
                replay = checkpoint(b, d, n, True)
                assert replay == (-high % n, -low % n)
                assert high == direct((length-1)**2//2, n)
                assert low == direct(length-1, n)
                prime = is_prime(n)
                assert ((high+low) % n == 0) == prime
                assert (direct((n+1)//4, n) == 0) == prime
                stats["labels"] += 1
                stats["primes"] += prime
                stats["wrong sign"] += (high == low) != prime
                if gcd(n, small) == 1:
                    stats["screened"] += 1
                    stats["screened primes"] += prime
    assert stats["wrong sign"] >= stats["primes"] > 0
    print("Trace", widths, dict(stats))


def roots():
    d = 166094357
    start = 7*(1 << 2045)+3
    stats = Counter()
    for p in primes_through(257)[2:]:
        step = pow(2, d-1, p)
        for u in (0, 1, (1 << 2040)-1):
            b = start+6*u
            expected = {i for i in range(p) if ((1+(b+6*i)*step)**2-2) % p == 0}
            actual = {((v-1)*pow(step, -1, p)-b)*pow(6, -1, p) % p
                      for v in range(p) if (v*v-2) % p == 0}
            assert expected == actual and len(actual) == 2*(p % 8 in (1, 7))
            stats["moduli and starts"] += 1
            stats["roots"] += len(actual)
    print("Sieve", dict(stats))


def tags():
    for field, size in ((TagField(), (1 << 26)-1), (Field(22), 4000000)):
        gen = field.generator()
        chosen = (0, 1, 3, size//3, size//2, size-2, size-1)
        checks = 0
        for count in range(3):
            for support in combinations(chosen, count):
                word = moments(field, gen, support, 2)
                assert decode(field, gen, word) == support
                checks += 1
        triple = chosen[:3]
        word = moments(field, gen, triple, 2)
        answer = decode(field, gen, word)
        assert answer != triple
        print("Tags", field.degree, gen, checks, "triple output", answer)


def prices():
    getcontext().prec = 52
    d, k, width = 166094357, 166096404, 2048
    height = 2*k
    assert d+width-1 == k and height < 3*(d-1)
    start = 7*(1 << 2045)+3
    assert start % 6 == 5 and start+6*((1 << 2040)+(1 << 26)) < 1 << width
    ln2 = Dec(2).ln()
    assert height-1 > 99999999*Dec(10).ln()/ln2
    assert height < 100000000*Dec(10).ln()/ln2
    one = Dec("2.77")**40/factorial(40)+Dec(2)**-159
    two = Dec("5.54")**41/factorial(41)+Dec(2)**-159
    lower, upper = Dec(".0665848"), Dec(".0666197")
    supply = ((1 << 2045)//6)*(lower-one)-sum(1 << (46*j) for j in range(40))
    assert supply > 1 << 2038
    for size in ((1 << 26)-1, 1 << 26):
        mean = (size*(lower-one), size*(upper+one))
        variance = size+size**2*(2*one+two)
        assert mean[0] > 4468400 and mean[1] < 4471000 and variance < 67108866
    risk = Dec(67108866)/468400**2
    assert risk < Dec(".000307")
    low = Dec("2.41197e-7")
    high = Dec("2.41350e-7")
    # Preserve the unrounded short-scan product bound at the lower rate endpoint.
    prefix = Dec(265801708855961769+1978665)/2**61
    a, b = 43*ln2, 45*ln2
    error = 12*Dec("2.072")/(8192*26*ln2)+(1/a-1/b+3/(2*a*a)+1/(2*b*b))/40
    precise_upper = prefix*26/45*error.exp()
    print("Sieve upper, rate floor", precise_upper, Dec("3.6999")/(precise_upper*height*ln2))
    assert low < Dec("3.6999")/(precise_upper*height*ln2)
    assert high > Dec("3.7003")/(lower*(height-1)*ln2)
    center = Dec(".577215664901532860606512090082402431").exp()*45/height
    trials = ceil(-ln2/(1-center).ln())
    assert (1-high)**2 > comb(5000000, 2)*high**2
    minimum = 4000000
    credited = minimum*low*(1-low)**(minimum-1)+comb(minimum, 2)*low**2*(1-low)**(minimum-2)
    print("Odds", float(center), trials, "shortfall", float(risk), "one or two", float(credited),
          "floor", float(credited-Dec(".002309")))
    w = width-1
    squares = 2*d-2+5*w
    terms = (2*d+6*w, 2*d+1+11*w)
    print("Counts", squares, terms, "single", 2*(height-d-1)+d-2)
    for price in (Dec(0), Dec(".001")):
        first, replay = [squares*Dec(".0066899224")+price*t for t in terms]
        days = Dec("9.235")
        years = ((75+days)*86400+trials*first+replay)/(36525*864)
        raw = 290*86400-first-replay-7200
        print("Price", str(price), "primary", float(first/86400),
              "pair", float((first+replay)/86400), "years", float(years),
              "raw", int(raw), "screened", int(raw-days*86400))


if __name__ == "__main__":
    prices()
    proofs(range(2, 5))
    proofs(range(5, 7))
    roots()
    tags()
