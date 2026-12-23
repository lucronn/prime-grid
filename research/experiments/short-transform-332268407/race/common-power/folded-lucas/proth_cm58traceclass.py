"""An elementary sign trace on ordinary real classes of discriminant 232n."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz


I = (1, 0, 0, 1)
J = (0, -1, 1, 0)
T = (1, 1, 0, 1)
Y = (1, -1, 1, 1)


def mul(A, B):
    a, b, c, d = A
    r, s, t, u = B
    return a*r+b*t, a*s+b*u, c*r+d*t, c*s+d*u


def adj(A):
    a, b, c, d = A
    return d, -b, -c, a


def conjugate(A, B):
    a, b, c, d = A
    det = a*d-b*c
    entries = mul(mul(A, B), adj(A))
    assert all(v % det == 0 for v in entries)
    return tuple(v//det for v in entries)


def phi(A):
    """Rademacher function, using the exact Dedekind reciprocity recurrence."""
    a, b, c, d = A
    assert a*d-b*c == 1
    if c == 0:
        return a*b
    if c < 0:
        return phi(tuple(-v for v in A))
    value = Fraction(a+d, c)
    d %= c
    sign = 1
    while d:
        value -= sign*Fraction(d*d+c*c+1-3*c*d, c*d)
        c, d = d, c % d
        sign = -sign
    assert value.denominator == 1
    return int(value)


def F(A):
    a, b, c, d = A
    assert c % 3 == 0
    diff = phi((a, 3*b, c//3, d))-phi(A)
    assert diff % 2 == 0
    return diff//2


def abelianization():
    """Verify the exponent character mod 4 using all right generator edges."""
    table = {I: 0}
    queue = [I]
    for A in queue:
        for B in (J, T):
            key = tuple(x % 4 for x in mul(A, B))
            value = (table[A]+1) % 4
            if key not in table:
                queue.append(key)
                table[key] = value
            assert table[key] == value
    U = (1, 0, 3, 1)
    neg = (-1, 0, 0, -1)
    assert len(table) == 48
    for A in (T, U, neg):
        e = table[tuple(x % 4 for x in A)]
        assert F(A) % 4 == (e+2*(A[0] % 3 == 2)) % 4


def projective(A):
    return min(tuple(v % 3 for v in A), tuple(-v % 3 for v in A))


def theta_kernel():
    generators = [J, mul(T, T)]
    lifts = {projective(I): I}
    queue = [I]
    edges = []
    for A in queue:
        for B in generators:
            C = mul(A, B)
            key = projective(C)
            if key not in lifts:
                queue.append(C)
                lifts[key] = C
            edges.append(mul(C, adj(lifts[key])))
    assert len(queue) == 12 and len(edges) == 24
    return queue, edges


def H(X, sign):
    return F(X)+sign*F(conjugate(Y, X))


def twist(A):
    return mul(conjugate(A, J), adj(J))


def finite_trace():
    abelianization()
    lifts, edges = theta_kernel()
    checks = 0
    for A in lifts:
        R = conjugate(A, J)
        M = twist(A)
        if projective(M) == projective(I):
            continue
        assert (M[0]*M[1]) % 3
        sign = 1 if (M[0]*M[1]) % 3 == 1 else -1
        assert (H(mul(M, M), sign)-2*M[1]) % 8 == 0
        for Z in edges:
            delta = H(Z, sign)-H(conjugate(R, Z), sign)
            delta += H(conjugate(M, Z), sign)-H(conjugate(mul(M, R), Z), sign)
            assert (delta-2*twist(Z)[1]) % 8 == 0
            checks += 1
    assert checks == 192
    print("Mod-4 edges, theta representatives and kernel checks", 96, 8, checks)


def score(S, a, b):
    """Use the oriented basis (b+sqrt(D),a) and its second vector mod 3."""
    n = 1+58*S*S
    D = 58*n
    c, rem = divmod(D-b*b, a)
    assert rem == 0 and a % 3
    m = next(abs(v) for v in (a, -c, a+2*b-c) if gcd(v, 58) == 1)
    color = int(fmpz(232).jacobi(m))*int(fmpz(a).jacobi(3))
    r, t = 2*n-1, 2*S
    M = (r+b*t, c*t, a*t, r-b*t)
    X = mul(M, M)
    value = F(X)
    assert value % 4 == 2
    return color*(value//2)


def cycles(D):
    root = isqrt(D)
    seen = set()
    for P in range(1, root+1):
        rem = D-P*P
        for Q in range(root-P+1, root+P+1):
            if rem % Q or gcd(2*P, Q, rem//Q) > 1 or (P, Q) in seen:
                continue
            b, a = P, Q
            cycle = []
            while (b, a) not in seen:
                seen.add((b, a))
                cycle.append((a, b))
                b = (root+b)//a*a-b
                a = (D-b*b)//a
            assert (b, a) == (P, Q)
            yield cycle


def imaginary_classes(delta):
    count = 0
    for b in range(1, isqrt(delta//3)+1, 2):
        for a in range(b, isqrt((delta+b*b)//4)+1):
            c, rem = divmod(delta+b*b, 4*a)
            if rem == 0 and gcd(a, b, c) == 1:
                count += 1+(b < a < c)
    return count


def controls():
    counts = Counter()
    for S in (2, 4, 8, 10, 14, 16, 28, 356):
        n = 1+58*S*S
        D = 58*n
        factors = fmpz(n).factor()
        divisors = [1]
        for p, e in factors:
            divisors += [d*int(p)**e for d in divisors]
        for d in divisors:
            predicted = int(fmpz(S).jacobi(3))*int(fmpz(-1).jacobi(d))
            for m in (1, 2):
                assert (score(S, m*d, 0)-predicted) % 4 == 0
                counts["strong signs"] += 1
        if S == 356:
            assert n == 31**2*7649
            continue
        values = []
        for cycle in cycles(D):
            scores = {score(S, a, b) for a, b in cycle}
            assert len(scores) == 1
            values.append(scores.pop())
            counts["states"] += len(cycle)
        assert len(values) % 4 == 0
        distinct = len(factors)
        assert (prod(values) % 4 == 3) == (distinct == 1)
        assert (sum(values) % 4 == 2) == (distinct == 1)
        h = imaginary_classes(3*n)
        if all(e == 1 for p, e in factors):
            assert sum(values) == 9*h
        weak = 0
        for a in range(1, isqrt(D)+1, 2):
            b = isqrt(D-a*a)
            if b*b+a*a != D or gcd(a, b) != 1:
                continue
            weak += 1
            assert (score(S, a, b)+score(S, b, a)) % 4 == 0
        counts["weak ordered representations"] += weak
        counts["real classes"] += len(values)
        print(S, n, len(values), weak, sum(values), h, prod(values) % 4)
    print("Real controls", dict(counts))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    finite_trace()
    split = process_time()
    controls()
    end = process_time()
    print("CPU finite proof, controls and total", split-start, end-split, end-start)
