"""Restore every position of the pure quadratic row by small cubic witnesses."""

from collections import Counter
from fractions import Fraction
from math import isqrt

from quadratic_line_radius_strip_third import clear_gap


WIDTH = 2**18
EXPONENT = 209_590_315


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def cover():
    remaining = range(1, 2*WIDTH, 2)
    chosen = []
    for b in range(3, isqrt((8*WIDTH-1)//3)+1, 2):
        q = (1+3*b*b)//4
        if not prime(q):
            continue
        B = pow(3, EXPONENT, q)
        cubes = {s for s in range(1, q) if pow(s, (q-1)//3, q) == 1}
        eligible = [a for a in range(1, q) if pow(3*a, (q-1)//2, q) == q-1]
        hist = Counter(B*t*t % q for t in remaining)
        if q == 7:
            eligible = [1]

        def score(a):
            return sum(count for r, count in hist.items() if (a-r) % q in cubes)

        residue = min(eligible, key=score)
        old = len(remaining)
        remaining = [t for t in remaining if (residue-B*t*t) % q in cubes]
        assert len(remaining) == score(residue)
        if q == 7:
            assert remaining == list(range(7, 2*WIDTH, 14))
        chosen.append((b, q, residue, old-len(remaining)))
        print("b, q, residue, covered, remaining", *chosen[-1], len(remaining))
        if not remaining:
            break
    assert not remaining
    return chosen


def check_cover(chosen):
    pending = range(1, 2*WIDTH, 2)
    for b, q, a, count in chosen:
        H = pow(3, (EXPONENT-1)//2, q)
        cubes = {i**3 % q for i in range(q)}
        labels = [(a-3*(H*i)**2) % q for i in range(q)]
        assert 0 not in labels
        failed = [t for t in pending if labels[t % q] in cubes]
        assert len(pending)-len(failed) == count
        pending = failed
    assert not pending


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def jacobi(b, q):
    root = next(r for r in range(2, q) if (r*r+r+1) % q == 0)
    phases = {1: 0, root: 1, root*root % q: 2}
    chi = [0]+[phases[pow(i, (q-1)//3, q)] for i in range(1, q)]
    values = ((1, 0), (0, 1), (-1, -1))
    J = (0, 0)
    for i in range(2, q):
        c, d = values[(chi[i]+chi[1-i]) % 3]
        J = J[0]+c, J[1]+d
    assert J[0]**2-J[0]*J[1]+J[1]**2 == q
    h = (b+1)//2
    associates = set()
    for unit in values:
        for pi in ((h, b), (h-b, -b)):
            u, v = multiply(unit, pi)
            associates.update(((u, v), (-u, -v)))
    assert J in associates
    # Group the finite character products by exponent of the q-th root.
    for exponent in range(q):
        gh = [0, 0, 0]
        gg = [0, 0, 0]
        for i in range(1, q):
            j = (exponent-i) % q
            if j:
                gh[(chi[i]-chi[j]) % 3] += 1
                gg[(chi[i]+chi[j]) % 3] += 1
        assert (gh[0]-gh[2], gh[1]-gh[2]) == (q-1 if exponent == 0 else -1, 0)
        expected = (0, 0) if exponent == 0 else multiply(J, values[-chi[exponent]])
        assert (gg[0]-gg[2], gg[1]-gg[2]) == expected
    return J


def forward(a, K, n, q):
    scale = -pow(n, -1, q) % q
    left = (scale*n+1)//q-2
    if K > 1:
        right = (left*left-2) % n
        for bit in bin(K)[3:-1]:
            middle = (q*(left+right)**2-2) % n
            if bit == "0":
                left, right = (left*left-2) % n, middle
            else:
                left, right = middle, (right*right-2) % n
        left = (q*(left+right)**2-2) % n
    for _ in range(2):
        left = (left*left-2) % n
    for _ in range(a-1):
        left = left*((left*left-3) % n) % n
    return left


def difference(n, q):
    index = (n-1)//12
    scale = pow(n, -1, q)
    value = (scale*n-1)//q+2
    if index > 1:
        pair = [value, (value*value-2) % n]
        for i in reversed(range(1, index.bit_length()-1)):
            side = (index >> i) & 1
            middle = (2-q*(pair[1]-pair[0])**2) % n
            pair[side] = (pair[side]**2-2) % n
            pair[1-side] = middle
        value = (2-q*(pair[1]-pair[0])**2) % n
    return (((value*value-2) % n)**2-2) % n


def reverse(a, K, n, q):
    value = (2-pow(q, -1, n)) % n
    for _ in range(a-1):
        value = value*(value*value-3) % n
    left, right = value, (value*value-2) % n
    for bit in bin(K)[3:]:
        middle = (left*right-value) % n
        if bit == "0":
            left, right = (left*left-2) % n, middle
        else:
            left, right = middle, (right*right-2) % n
    return (((left*left-2) % n)**2-2) % n


def ring_trace(n, b, q):
    pi = ((b+1)//2, b)
    alpha = tuple(x*pow(q, -1, n) % n for x in multiply(pi, pi))
    value = (1, 0)
    for bit in bin((n-1)//3)[2:]:
        value = tuple(x % n for x in multiply(value, value))
        if bit == "1":
            value = tuple(x % n for x in multiply(value, alpha))
    return (2*value[0]-value[1]) % n


def check_label(n, a, b, q, is_prime, stats):
    D = 3**a
    K = (n-1)//(4*D)
    assert 1 < n < D**3 and n == 1+4*D*K and K % 2 and n % q
    value = forward(a, K, n, q)
    assert value == difference(n, q) == reverse(a, K, n, q) == ring_trace(n, b, q)
    c = (K+D//2)//D
    t = K-c*D
    passed = value == n-1
    cube = pow(n, (q-1)//3, q) == 1
    if is_prime:
        assert value == (2 if cube else n-1)
    assert (passed and clear_gap(t, c)) == (is_prime and not cube)
    stats["checks"] += 1
    stats["primes"] += is_prime
    stats["cube primes"] += is_prime and cube
    stats["extra three"] += is_prime and not cube and K % 3 == 0
    stats["first q above seven"] += q > 7 and n % 7 == 1 and is_prime and not cube
    if passed and not is_prime:
        stats["trace-only composite"] += 1
        stats["negative remainder"] += t < 0
        stats.setdefault("example", (a, n, q))


def controls(chosen):
    print("Jacobi sums", [(q, jacobi(b, q)) for b, q, _, _ in chosen])
    for heights in ((2, 3, 4), (5,)):
        stats = Counter()
        for a in heights:
            D = 3**a
            for n in range(1+4*D, D**3, 8*D):
                is_prime = prime(n)
                stats["labels"] += 1
                for b, q, _, _ in chosen:
                    if not n % q:
                        continue
                    if a == 5 and pow(n, (q-1)//3, q) == 1:
                        continue
                    check_label(n, a, b, q, is_prime, stats)
                    if a == 5:
                        break
                else:
                    if a == 5:
                        stats["uncovered"] += 1
        print("Heights", heights, dict(stats))
    stats = Counter()
    for a in range(2, 12):
        D = 3**a
        for u in range(1, isqrt(D//12)+2, 2):
            for sign in (-1, 1):
                n = (2*D*u+sign)*(6*D*u+sign)
                if n >= D**3:
                    continue
                stats["labels"] += 1
                for b, q, _, _ in chosen:
                    if n % q and pow(n, (q-1)//3, q) != 1:
                        check_label(n, a, b, q, False, stats)
    assert 0 < stats["negative remainder"] < stats["trace-only composite"]
    print("Planted", dict(stats))
    assert pow(13, 42, 127) == 107 and forward(1, 1, 13, 127) == 2


def prices():
    a, k, f = 69_863_447, 221_461_886, 332_192_828
    paths = {"forward": (2*k+a-1, a-1, 4*k+a-3),
             "reverse": (k+a+1, k+a-2, 2*k+a),
             "difference": (2*f, 0, 4*f-2)}
    print("Squares, products, linear operations", paths)
    for ratio in (1, Fraction(3, 2), 2):
        costs = {key: (s+ratio*m)*Fraction("0.0066899224") for key, (s, m, _) in paths.items()}
        proof = costs["forward"]+min(costs["difference"], costs["reverse"])
        free = 290*86400-proof
        balanced = (free-Fraction(15_466_496, 1000))//68
        unweighted = (free-Fraction(82_575_074, 1000))//1058
        print("Ratio, days, balanced and unweighted seconds", ratio, float(proof/86400),
              balanced, unweighted)


if __name__ == "__main__":
    witnesses = cover()
    check_cover(witnesses)
    controls(witnesses)
    prices()
