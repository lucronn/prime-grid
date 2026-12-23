"""A strict orientation for the complete tagged radius expression."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz

from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import first_power
from quadratic_line_radius_wheel_plant import tag_classes
from quadratic_line_radius_wheel_support import combine, local_root
from smooth import row_rank
from structure import primes_through


def budgets():
    lower, upper = 3*2**30, 2**32-65
    terms = (upper-lower)//2
    assert lower**2-2**39 > 2**63 and (upper-1)**2+2**39 < 2**64
    assert 2*16383**2*649 < 2**39
    assert 2**20 + X_BITS//40 + 3*8191 < 2**23
    assert 11*19 % 7 == 6 and 11*59 % 7 == 5
    with ctx.workprec(160):
        mass = 30+arb(2**23)*(arb(90)/2**30+arb(30)/(2**30-1))-1
        forbidden = 2*mass+arb(2*64*2**23)/terms
        assert mass < 30 and forbidden < 63
        trit = arb(3).log()/arb(2).log()
        period = 209_590_335*trit
        assert 13+period < 2*X_BITS+arb("1.4375").log()/arb(2).log()
        assert 14+period > 2*X_BITS+1
        print("Forbidden log sum, average, log2(h/X²)", mass.str(12),
              forbidden.str(12), (period-2*X_BITS).str(12))
        loss = 1/arb(7)+1/arb(11)+1/arb(19)+arb(2*8191)/2**20
        assert loss+arb(3+2*8191)/2**20 < arb(".32")
        for depth in (0, 30_000_000, 102_000_000, 104_000_000, 104_125_000):
            ternary = int(((depth+1)*trit).ceil().unique_fmpz())
            room = X_BITS-26-2*8191*64-ternary
            assert room-14 >= 20
            print("Depth, trit cost, lift bits before c, exponent at c=14, max c",
                  depth, ternary, room, room-15, room-20)


def square_at_seven(n):
    return n % 7 in (1, 2, 4)


def strict_bit(value):
    return sum(d % 8 in (1, 7) and d*d < value for d in divisors(value)) % 2


def exhaustive():
    stats = Counter()
    for m in range(9, 65536, 8):
        if not m % 7:
            continue
        stats["products"] += 1
        powers = fmpz(m).factor()
        exact = [int(p) for p, exponent in powers if exponent == 1]
        if len(exact) < 2:
            continue
        bit = strict_bit(m)
        for q, w in combinations(exact, 2):
            matched = square_at_seven(q) == square_at_seven(w)
            if matched and not square_at_seven(m):
                assert sum(int(e) % 2 for _, e in powers) >= 3 and not bit
                stats["sufficient pairs"] += 1
                stats["higher odd powers"] += any(int(e) >= 3 and e % 2 for _, e in powers)
            elif bit:
                if matched:
                    stats["square residue errors"] += 1
                elif not square_at_seven(m):
                    stats["mismatched errors"] += 1
    assert stats["sufficient pairs"] and stats["square residue errors"] and stats["mismatched errors"]
    for m in (2465, 11*19, 11*59):
        literal = sum(selected(d) for d in divisors(m) if d % 8 in (1, 7)) % 2
        assert strict_bit(m) == (m != 2465)
        if m == 2465:
            assert literal == 1
    print("Strict parity checks", dict(stats))


def auxiliary(p, u, t, s):
    delta = 2*(s*s-t*t)
    seen = {}
    for q in primes_through(127):
        if q <= 7 or p*u % q == 0 or fmpz(p*delta).jacobi(q) != 1:
            continue
        sign = square_at_seven(q)
        if sign in seen:
            return seen[sign], q
        seen[sign] = q
    raise AssertionError((p, u, t))


def check_class(a, u, t, r, stats):
    x = 2**a
    h = first_power(x*x//8)
    assert 16*h > 2*x*x
    labels = {s: (x-1)**2-x*(u*s)**2 for s in (1, 3)}
    other = 4-t
    target = labels[t]
    residue = 3**r if r else target % 3
    p = 11*59 if (target+residue) % 3 == 1 else 11*19
    primes = auxiliary(p, u, t, other)
    conditions = [(local_root(p, 1, 16), 16), (local_root(p, target+residue, 3**(r+1)), 3**(r+1))]
    for q in primes:
        conditions.append((local_root(p, target-labels[other], q), q))
    base, step = combine(conditions)
    low = isqrt((target-x*x//256)//p)+1
    first = low+(base-low) % step
    successes = 0
    for f in range(first, first+128*step, step):
        v = p*f*f-target
        if v >= 0:
            break
        if gcd(f, 7*p) != 1:
            stats["gcd rejections"] += 1
            continue
        assert -h < -x*x//256 < v and not v % 16
        assert v % 3**(r+1) == residue and residue % 3**(r+1) != 0
        products = {s: n+v for s, n in labels.items()}
        m = products[other]
        assert m % prod(primes) == 0
        if any(m % (q*q) == 0 for q in primes):
            stats["extra powers"] += 1
            continue
        assert not square_at_seven(m//prod(primes)) and m % 7
        active = {s for s, n in labels.items() if r or n % 3 == target % 3}
        assert active == {s for s, value in products.items() if value % 3}
        for s, value in products.items():
            assert 1 < value < x*x and value % 16 == 1
            assert isqrt(value)**2 != value and not square_at_seven(value)
            pairs = [d for d in divisors(value) if d*d < value and d % 8 in (1, 7)]
            assert pairs[0] == 1 and len(pairs) % 2 == (s == t)
            bit = len(pairs[1:]) % 2 if s in active else 0
            assert bit == ((s == t) ^ (s in active))
            stats["split pairs"] += len(pairs)
        stats["inactive at three"] += len(active) == 1
        stats["negative offsets"] += 1
        stats["centers mod 3 = 2"] += p % 3 == 2
        successes += 1
        if successes == 3:
            break
    stats["classes with witnesses" if successes else "empty classes"] += 1


def miniatures():
    stats = Counter()
    for a, u, t, r in product(range(29, 36, 2), (7, 21), (1, 3), range(3)):
        check_class(a, u, t, r, stats)
    assert stats["inactive at three"] and stats["centers mod 3 = 2"]
    print("CRT classes", dict(stats))


def all_even(a, u, r, residue, stats):
    x = 2**a
    labels = [(x-1)**2-x*(u*s)**2 for s in (1, 3, 5, 7)]
    primes = [q for q in primes_through(127) if q > 7][:3*len(labels)]
    requests = [(0, 16), (residue, 3**(r+1))]
    requests.extend((-labels[i//3] % q, q) for i, q in enumerate(primes))
    start, step = combine(requests)
    h = first_power(x*x//8)
    for index in range(1, 129):
        v = start-index*step
        assert -h < -x*x//256 < v < 0 and 16*h > 2*x*x
        if any((labels[i//3]+v) % (q*q) == 0 for i, q in enumerate(primes)):
            stats["extra powers"] += 1
            continue
        column = 0
        for i, n in enumerate(labels):
            value = n+v
            assert all(value % q == 0 for q in primes[3*i:3*i+3])
            pairs = [d for d in divisors(value) if d*d < value and d % 8 in (1, 7)]
            assert pairs[0] == 1 and not len(pairs) % 2
            if value % 3:
                column |= (len(pairs[1:]) % 2) << i
            stats["split pairs"] += len(pairs)
        expected = sum(1 << i for i, n in enumerate(labels) if r or n % 3 == residue)
        assert column == expected
        stats["verified columns"] += 1
        return column
    raise AssertionError((a, u, r, residue))


def subset_checks():
    stats = Counter()
    for a, u, r in product((41, 43, 45), (7, 21), range(3)):
        classes = (3**r,) if r else ((1,) if u % 3 == 0 else (1, 2))
        extra = [all_even(a, u, r, value, stats) for value in classes]
        original = [mask ^ (1 << i) for mask in extra for i in range(4) if mask >> i & 1]
        assert row_rank(original) == (2 if len(classes) == 2 else 4)
        assert row_rank(original+extra) == 4
        for subset in range(1, 16):
            seen = any((subset & column).bit_count() % 2 for column in original)
            assert seen or any((subset & column).bit_count() % 2 for column in extra)
            stats["masks"] += 1
            stats["missed by original"] += not seen
    assert stats["missed by original"]
    print("Untwisted descent", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    budgets()
    tag_classes()
    exhaustive()
    miniatures()
    subset_checks()
