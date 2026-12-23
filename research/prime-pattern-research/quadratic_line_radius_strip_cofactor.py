"""An in-band square correction and two complete, reduced projection checks."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_anchored import square, symbol
from quadratic_line_radius_strip_crossing_lift import lift
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_third import clear_gap, difference_replay, sum_trace
from structure import primes_through


def combine(a, m, b, n):
    return a + m * ((b-a) * pow(m, -1, n) % n)


def screen_root(p):
    start = next(r for r in range(43) if (p+3*r*r) % 43 == 0)
    root = lift(start, 43, 9, lambda r: p+3*r*r, lambda r: 6*r)
    if (p+3*root*root) % 43**10 == 0:
        root += 43**9
    assert (p+3*root*root) % 43**9 == 0 and (p+3*root*root) % 43**10
    return root


def production():
    step = 4*81*5*49*43
    for h in range(1, 2**32//step+1, 2):
        p = 1+h*step
        if p > 2**24 and all(p % t for t in range(3, isqrt(p)+1, 2)):
            break
    else:
        raise ValueError("no auxiliary prime")
    assert p % 24 == 13 and p % 16 == 5 and fmpz(p).is_prime()
    primes = primes_through(4096)[2:]
    zeros = [q for q in primes if q != 43 and symbol(3*p, q) == -1]
    J = prod(zeros)
    assert J.bit_length() > 1200 and 7 in zeros and 43 not in zeros
    checked = 0
    for q in primes:
        if q == 43:
            r = screen_root(p)
            assert r % q == 10
        elif q in zeros:
            r = 0
        else:
            r = next(x for x in range(1, q) if symbol(3*p+9*x*x, q) == -1)
        for u in range(q):
            assert ((p+3*r*r-3*u*u) % q == 0) == (q == 43 and u == 0)
            checked += 1
    l2, u2 = log_bounds(F(2))
    l3, u3 = log_bounds(F(3))
    b = p.bit_length()-1
    lower, upper = log_bounds(F(p, 2**b))
    lo, hi = b+lower/u2, b+upper/l2
    a = 69_863_443
    k = (a-1)//2
    e = int((k*l3/u2-1100)/hi)
    low = k*l3/u2-e*hi
    high = k*u3/l2-e*lo
    assert 1100 < low < high < 1100+lo
    last = int((J.bit_length()-1-high)/hi)
    assert (last*hi+high) < J.bit_length()-1
    # A coarse upper bound, using the tighter product estimate for the wheel.
    projection = a*u3/l2 + 2*24_286_631
    supply = (3*a-1)*l3/(2*u2) - projection - hi - 6
    assert supply > 6_000_000
    print("p, h, nonsquare primes, J bits, local residues", p, h, len(zeros),
          J.bit_length(), checked)
    print("e, log2(T/D) bounds in millionths", e, int(low*10**6), int(high*10**6)+1)
    print("Last singleton index from bottom, lower supply bits", last, int(supply))


def progression(start, stop, residue, period):
    return range(start+(residue-start) % period, stop, period)


def toy_data():
    primes = primes_through(600)
    p = next(q for q in primes if q > 250 and q % 24 == 13
             and symbol(3*q, 7) == symbol(3*q, 43) == -1)
    e = 2
    a = 51
    D = 3**a
    radius = 3**((3*a-1)//2)
    scale = p**e
    J = 1
    for q in primes:
        if q >= 5 and q != 43 and symbol(3*p, q) == -1:
            J *= q
            if J*D*scale > 4*radius:
                break
    assert J % 7 == 0 and gcd(J, 3*p*43) == 1
    power = p*scale**2
    root = lift(1, 3, a+1, lambda t: power*t*t-1, lambda t: 2*power*t)
    seven = next(t for t in range(49) if power*t*t % 49 == 2)
    residue = combine(root, 3*D, seven, 49)
    residue = combine(residue, 147*D, 1, 2)
    low = isqrt((77*radius)**2//(10000*power))+1
    high = isqrt((80*radius)**2//(10000*power))+1
    y = next(t for t in progression(low, high, residue, 294*D)
             if gcd(t, J*p*43) == 1)
    n0 = power*y*y
    assert n0 % (3*D) == 1 and n0 % 49 == 2 and n0 % 8 == 5
    assert 5929*radius**2 < 10000*n0 < 6400*radius**2
    print("Toy p, e, a, J, y", p, e, a, J, y)
    return p, e, D, radius, J, y, n0


def offsets(p, e, radius, J, y):
    r = next(t for t in (1, 3) if (p*y*y+3*t*t) % 16 == 8)
    r = combine(r, 8, 1, 3)
    r = combine(r, 24, 0, J)
    r = combine(r, 24*J, y*screen_root(p), 43**10)
    low = 22*radius//(100*p**e)+1
    high = 26*radius//(100*p**e)+1
    for v in progression(low, high, r, 24*J*43**10):
        if v % p:
            yield v


def projected(total, k, J, D):
    # Positive odd u=Jt. The two sign choices at each simple modulus
    # are independent. Check by testing the 43-condition directly as well.
    top = isqrt((total-1)//3)//J
    t0 = k//J
    by_sign = []
    by_scan = []
    for sign in (1, -1):
        for t in progression(1, top+1, sign*t0, 2*D):
            if (t*t-t0*t0) % 43**2 == 0:
                by_scan.append(J*t)
        for other in (1, -1):
            r = combine(sign*t0, 2*D, other*t0, 43**2)
            by_sign.extend(J*t for t in progression(1, top+1, r, 2*D*43**2))
    assert sorted(by_sign) == sorted(by_scan)
    assert len(set(by_sign)) == len(by_sign)
    return sorted(by_sign)


def classify(n, small, stats):
    # A factor occurring once gives tau(n)/2 odd exactly for square complement.
    for q in small:
        if n % q == 0 and n % (q*q):
            stats["divisor witnesses"] += 1
            return int(square(n//q)), q
    if fmpz(n).is_prime():
        stats["proved primes"] += 1
        return 1, n
    stats["unresolved"] += 1
    return None, None


def compare(data, v, small, stats):
    p, e, D, radius, J, y, n0 = data
    X = radius**2
    k = p**e*v
    A = n0+3*k*k
    assert 7381*X < 10000*A < 8428*X
    assert A % 16 == 8 and A % 43**9 == 0 and A % 43**10
    modulus = 24*D*(43*J)**2
    rows = projected(A, k, J, D)
    assert [u for u in rows if u % p**e == 0] == [k]
    assert all((A-3*u*u-n0) % modulus == 0 for u in rows)
    raw = [[0]*(e+1) for _ in range(2)]
    primitive = [[0]*e for _ in range(2)]
    evidence = []
    for u in rows:
        n = A-3*u*u
        if u == k:
            assert n == n0 and 2*n > X
            for j in range(e+1):
                for group in raw:
                    group[j] ^= (e-j+1) % 2
            continue
        depth = int(u % p == 0)
        bit, witness = classify(n//p**(2*depth), small, stats)
        if bit is None:
            return None
        assert n % p**(2*depth+1)
        if depth == 0 and 2*n > X:
            evidence.append((u, witness if witness != n else "prime"))
        for cut in range(2):
            if cut and 2*n <= X:
                continue
            primitive[cut][depth] ^= bit
            for j in range(depth+1):
                raw[cut][j] ^= bit
    for cut in range(2):
        assert raw[cut][e] == 1
        for j in range(e):
            assert primitive[cut][j] == raw[cut][j] ^ raw[cut][j+1] ^ 1
            stats["comparisons"] += 1
    if not evidence:
        stats["empty after cut"] += 1
        return None
    return primitive[1][0], (v, raw, primitive, evidence)


def toys():
    data = toy_data()
    p, e, D, radius, J, y, n0 = data
    stats = Counter()
    examples = {}
    small = primes_through(4096)
    for v in offsets(p, e, radius, J, y):
        stats["attempts"] += 1
        result = compare(data, v, small, stats)
        if result:
            bit, evidence = result
            examples.setdefault(bit, evidence)
        if len(examples) == 2 or stats["attempts"] == 128:
            break
    print("Toy controls", dict(stats))
    for bit, evidence in sorted(examples.items()):
        print("Bit, offset, raw, primitive, retained witnesses", bit, *evidence)
    assert len(examples) == 2
    for v, _, _, evidence in examples.values():
        for u, proof in evidence:
            n = n0+3*((p**e*v)**2-u*u)
            if proof != "prime":
                assert n % proof == 0 and n % proof**2 and not square(n//proof)
                continue
            a = 51
            K = (n-1)//(4*D)
            assert 3**a == D and 1+4*D*K == n and n < D**3
            assert n % 7 == 2 and n % 8 == 5
            c, t = divmod(K+D//2, D)
            t -= D//2
            assert clear_gap(t, c)
            assert sum_trace(a, K, n) == difference_replay(n) == n-1
            print("In-band prime, c, t", n, c, t)


if __name__ == "__main__":
    production()
    toys()
