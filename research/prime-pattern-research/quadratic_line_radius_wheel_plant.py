"""An isolated exceptional pair for the complete wheel-filtered word."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

import numpy as np
from flint import arb, ctx, fmpz

from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import first_power
from quadratic_line_radius_wheel_support import combine
from quadratic_line_radius_wheel_trace import split_primes
from smooth import row_rank
from structure import primes_through


def bounds():
    a = X_BITS
    needed = 3*8192
    assert (2**29-30)//29 - 2**20 - (a+(a+1)//2)//20 > needed
    assert 2**20+a+(a+1)//2+needed < 2**28
    with ctx.workprec(128):
        log_three = arb(3).log()/arb(2).log()
        for b, r, goal in ((110_731_000, 30_000_000, 62_450_000),
                           (136_000_000, 16_000_000, 34_030_000)):
            z = a-b
            assert 2*z+5 < b and b+3 <= a
            charge = int(((r+1)*log_three).ceil().unique_fmpz())
            j_bits = z-20-3-12_645-needed*29-charge
            tau_bits = (3*z+5+25)//26+356_000
            assert tau_bits+14 < j_bits-30
            count = (z-4-29)+(j_bits-30)-1
            assert count > goal
            print("Precision, depth, trits in bits, j count exponent, tau ceiling, total exponent",
                  b, r, charge, j_bits, tau_bits, count)


def tag_classes():
    decoder = Decoder(8192)
    total = decoder.encode(range(8192))
    groups = (list(range(8192)), list(range(1, 8192, 3)), [i for i in range(8192) if i % 3 != 1])
    for indices in groups:
        tags = [decoder.tags[i] for i in indices]
        for shift in {0, total, decoder.encode(indices)}:
            assert shift not in tags and row_rank(tag ^ shift for tag in tags) == 32
        print("Class, shifted and unshifted ranks", len(tags), 32)


def exceptional_pair(n, b):
    """Solve the signed sum and product equations when the sum is unique."""
    assert n % b == 1
    total = ((n-1)//b+b//2) % b-b//2
    multiple = ((n-1)//b-total)//b
    disc = total*total-4*multiple
    if disc < 0 or isqrt(disc)**2 != disc:
        return None
    left, right = (total-isqrt(disc))//2, (total+isqrt(disc))//2
    d, e = 1+b*left, 1+b*right
    if abs(d) <= 1 or abs(e) <= 1 or d*e != n:
        return None
    return left, right


def literal_pairs(n, b, indices):
    # Test all possible exceptional factors below X, in both signs.
    # Quotient after dividing n-1 by B fits in a signed 64-bit word.
    f = (n-1)//b
    hits = []
    for sign in (-1, 1):
        rows = (f-sign*indices) % (b*indices+sign) == 0
        for i in indices[rows]:
            d = b*int(i)+sign
            if 1 < d <= n//d:
                hits.append(tuple(sorted((sign*int(i), (sign*(n//d)-1)//b))))
    return hits


def central_parity(n, stats):
    split = chosen = 0
    for d in divisors(n):
        if d % 8 in (1, 7):
            split += 1
            chosen += selected(d)
    assert split % 2 == 0 and (chosen ^ (split//2)) & 1
    stats["planted parity changes"] += 1


def small_pairs():
    stats = Counter()
    for a in range(17, 34, 2):
        x, b = 2**a, 2**((2*a+8)//3)
        indices = np.arange(1, x//b+1, dtype=np.int64)
        for i in range(x//(2*b)+1, x//b, 8):
            d = 1+b*i
            if i % 8 != 1:
                continue
            for j in range(1, 2*x//b, 8):
                e = 1+b*j
                if i == j or d*e >= x*x:
                    continue
                assert selected(d) and selected(e)
                assert exceptional_pair(d*e, b) == tuple(sorted((i, j)))
                assert literal_pairs(d*e, b, indices) == [tuple(sorted((i, j)))]
                central_parity(d*e, stats)
                stats["reversed pairs"] += x//2 < e < d
                for u, t, s in product((1, 3), (1, 3), (1, 3, 5, 7)):
                    if s == t:
                        continue
                    shift = x*u*u*(t*t-s*s)
                    n = d*e+shift
                    if not 1 < n < x*x:
                        continue
                    direct = literal_pairs(n, b, indices)
                    pair = exceptional_pair(n, b)
                    assert direct == ([] if pair is None else [pair])
                    stats["inactive labels"] += 1
                    if pair is None:
                        continue
                    left, right = pair
                    c = (shift//b+b//2) % b-b//2
                    k = (shift//b-c)//b
                    assert left+right == i+j+c
                    assert (left-i)*(right-i) == k-i*c != 0
                    stats["inactive exceptions"] += 1
                    stats["negative pairs"] += left < 0
    b, x = 16, 2**13
    indices = np.arange(1, x//b+1, dtype=np.int64)
    for j in range(1, 256, 8):
        n = (1+9*b)*(1+j*b)
        if len(literal_pairs(n, b, indices)) > 1:
            stats["low-precision collisions"] += 1
    print("Exceptional-pair comparison", dict(stats))
    assert stats["reversed pairs"] and stats["low-precision collisions"]


def wheel_for(x, h, limit):
    for p in split_primes(limit):
        if (x-1) % p == 0:
            continue
        if all(not k or fmpz((x-1)**2+8*h*k).jacobi(p) == -1
               for k in range(-(x*x//(8*h)), 2*x*x//(8*h)+1)):
            return p
    return None


def one_crt(a, h, wheel, u, t, r, stats):
    x = 2**a
    b = 2**((2*a+8)//3)
    labels = {s: (x-1)**2-x*(wheel*u*s)**2 for s in (1, 3)}
    chosen = [q for q in primes_through(127) if q > 3 and (x-1)*wheel*u % q][:6]
    residue = 3**r if r else labels[t] % 3
    for offset in range(64):
        i = x//(2*b)+1+8*offset
        d = 1+b*i
        if gcd(d, 3*(x-1)*wheel*u*prod(chosen)) != 1:
            continue
        requests = [(1, 8)]
        for delta, modulus in [(0, wheel), (residue, 3**(r+1))]:
            requests.append(((labels[t]+delta-d)*pow(d*b, -1, modulus) % modulus, modulus))
        for index, q in enumerate(chosen):
            s = 1 if index < 3 else 3
            requests.append(((labels[t]-labels[s]-d)*pow(d*b, -1, q) % q, q))
        base, step = combine(requests)
        low = (labels[t]-x*x//256-d)//(d*b)+1
        first = low+(base-low) % step
        for j in range(first, first+64*step, step):
            e = 1+b*j
            v = d*e-labels[t]
            if v >= 0:
                break
            assert -h < -x*x//256 < v and v % (8*wheel) == 0
            assert v % (3**(r+1)) == residue
            if gcd(e, 3*(x-1)*wheel*u) != 1:
                continue
            products = {s: n+v for s, n in labels.items()}
            if any(products[1 if k < 3 else 3] % (q*q) == 0 for k, q in enumerate(chosen)):
                stats["second powers"] += 1
                continue
            assert all(products[1 if k < 3 else 3] % q == 0 for k, q in enumerate(chosen))
            if exceptional_pair(products[4-t], b) is not None:
                stats["other exceptions"] += 1
                continue
            assert exceptional_pair(products[t], b) == tuple(sorted((i, j)))
            assert i != j and selected(d) and selected(e)
            for s, value in products.items():
                active = value % 3 != 0
                assert active == (r > 0 or labels[s] % 3 == labels[t] % 3)
                if not active:
                    stats["inactive at three"] += 1
                    continue
                for k in range(-((value-1)//(8*h)), (2*x*x-1-value)//(8*h)+1):
                    symbol = fmpz(value+8*h*k).jacobi(wheel)
                    assert symbol == (1 if k == 0 else -1)
                    stats["product offsets"] += 1
                    stats["unmasked errors"] += k != 0
            stats["CRT tests"] += 1
            return
    raise AssertionError((a, wheel, u, t, r))


def lifted_pairs(drop):
    stats = Counter()
    for a in range(153, 166, 2):
        x = 2**a
        h = first_power(x*x)//3**(drop+1)
        wheel = wheel_for(x, h, 127 if drop == 1 else 4096)
        if wheel is None or 8*h > 2*x*x:
            continue
        stats["heights"] += 1
        for u, t, r in product((1, 3), (1, 3), range(3)):
            one_crt(a, h, wheel, u, t, r, stats)
    print("CRT and offset comparisons", drop, dict(stats))
    assert stats["heights"] and stats["inactive at three"]
    if drop == 2:
        assert stats["unmasked errors"]


if __name__ == "__main__":
    ctx.threads = 1
    bounds()
    tag_classes()
    small_pairs()
    lifted_pairs(1)
    lifted_pairs(2)
