"""Independent seed, signed trace, prime-grid and size checks for the quartet."""

from math import gcd, isqrt


L = 332_192_807
GAP = 2**27
R = 2**28
D = 8*R
BASES = (61, 67)
CLASSES = tuple(w for w in range(1, 18) if gcd(w, 6) == 1)


def primes(limit):
    # Store only odd candidates, with index n//2 for each odd n.
    flags = bytearray([1])*((limit+1)//2)
    for p in range(3, isqrt(limit)+1, 2):
        if flags[p//2]:
            first = p*p//2
            flags[first::p] = bytes(1+(len(flags)-first-1)//p)
    yield 2
    for i in range(1, len(flags)):
        if flags[i]:
            yield 2*i+1


def is_prime(n):
    # Sorenson and Webster, Strong pseudoprimes to twelve prime bases.
    assert n < 318_665_857_834_031_151_167_461
    if n < 2:
        return False
    d = n-1
    while not d % 2:
        d //= 2
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % a == 0:
            return n == a
        x = pow(a, d, n)
        i = d
        if x == 1:
            continue
        while x != n-1:
            i *= 2
            if i >= n-1:
                return False
            x = x*x % n
    return True


def certify(n, primes_small):
    assert n % 24 == 7 and n < 2**69
    if is_prime(n):
        # Independent cubic-size Lucas certificate in Z_N[sqrt(3)].
        a, b = 1, 0
        for bit in bin((n+1)//2)[2:]:
            a, b = (a*a+3*b*b) % n, (2*a*b) % n
            if bit == "1":
                a, b = (2*a+3*b) % n, (a+2*b) % n
        assert (a, b) == (n-1, 0)
        assert (n+1) % D == 0 and n < D**3//4
        quotient, remainder = divmod((n+1)//D+D//2, D)
        delta = (remainder-D//2)**2+4*quotient
        assert not quotient or isqrt(delta)**2 != delta
        return 1, "Lucas"
    # Strip prime powers until the remaining integer has at most two
    # prime factors with multiplicity. The cube root of 2^69 is 2^23.
    left, tau = n, 1
    for p in primes_small:
        if p**3 > left:
            break
        if left % p:
            continue
        exponent = 0
        while left % p == 0:
            exponent += 1
            left //= p
        tau *= exponent+1
        if tau % 4 == 0 or (exponent % 2 and isqrt(left)**2 != left):
            return 0, "valuation"
    if left > 1:
        if is_prime(left):
            tau *= 2
        elif isqrt(left)**2 == left:
            tau *= 3
        else:
            tau *= 4
    return tau//2 % 2, "cube bound"


def seeds():
    small = list(primes(2**23))
    found, total, methods = {61: [], 67: []}, 0, {}
    for d in BASES:
        limit = isqrt(2**(d+2)-1)
        for w0 in (1, 2**30-1):
            for w in range(w0, limit+1, 2**30):
                if w % 3 == 0:
                    continue
                assert w*w % D == 1
                n = 2**(d+2)-w*w
                mark, how = certify(n, small)
                methods[how] = methods.get(how, 0)+1
                total += 1
                if mark:
                    found[d].append(w)
                    print("Marked seed d, w, N, certificate", d, w, n, how)
    assert total == 33 and not found[61] and sorted(found[67]) == [8*2**30-1, 22*2**30+1]
    assert methods["Lucas"] == 2
    print("Seed count and methods", total, methods)
    return found[67]


def grid(start, count):
    flags = bytearray([1])*count
    for p in primes(isqrt(67*(start+len(flags))+GAP)):
        for d, shift in ((1, 0), (61, GAP), (67, GAP)):
            if d % p:
                i = (-shift*pow(d, -1, p)-start) % p
                flags[i::p] = bytes(1+(len(flags)-1-i)//p)
    for i, flag in enumerate(flags):
        q = start+i
        if not flag or q % 24 == 7:
            continue
        assert all(is_prime(v) for v in (q, 61*q+GAP, 67*q+GAP))
        yield q


def search():
    start = (2*L+4096)//61+1
    qs = []
    for q in grid(start, 100_000):
        qs.append(q)
        if len(qs) >= 5 and 61*(2*qs[-5]-q)+2 > 2*L:
            print("Passing scan index, successes, rejected windows", q+1-start, len(qs), len(qs)-5)
            return qs[-5:]
    raise AssertionError("No five-row window")


def trace(w, d, r, mod):
    # Double a pair of adjacent power sums of norm 2^d.
    norm = pow(2, d, mod)
    a, b, u = 2, w, 1
    for bit in bin(r)[2:]:
        middle = (a*b-w*u) % mod
        if bit == "0":
            a, b, u = (a*a-2*u) % mod, middle, u*u % mod
        else:
            a, b, u = middle, (b*b-2*norm*u) % mod, u*u*norm % mod
    return a


def canonical(w):
    return min(w % 36, -w % 36)


def signed(w):
    return (1 if w % 12 in (1, 11) else -1, w*w % 9)


def target(qs, marked):
    assert GAP//4 == R//8 and 8*(GAP//4) == R
    assert (min(qs)*61-1)//2 > R+2*31+6
    assert len({d*q+h for d in BASES for h in (0, GAP) for q in qs}) == 20
    print("Class order for each quartet: 61q, 61q+gap, 67q, 67q+gap")
    for q in qs:
        lifts = {d: {w: canonical(trace(w, q, d, 36)) for w in CLASSES} for d in BASES}
        assert all(set(row.values()) == set(CLASSES) for row in lifts.values())
        for d in BASES:
            assert d % 24 != 7 and q % 24 != 7
            for h in (0, GAP):
                n = d*q+h
                assert trace(1, 1, n, 16)**2 % 16 == 9
        active = set()
        for w in marked:
            image = trace(w, 67, q, 9*D)
            assert image*image % D == 1
            source, = [r for r in CLASSES if lifts[67][r] == canonical(image)]
            active ^= {source}
        assert len(active) == 2
        print("q, heights", q, [d*q+h for d in BASES for h in (0, GAP)])
        for source in sorted(active):
            cells = []
            for d in BASES:
                base = lifts[d][source]
                physical, square = signed(base)
                k = (d*q-1)//2
                normalized = square*pow(4, 1-k, 9) % 9
                for delta in (0, GAP//2):
                    target9 = normalized*pow(4, k+delta-1, 9) % 9
                    residue, = [r for r in CLASSES if signed(r) == (physical, target9)]
                    assert target9 == (square*(4 if delta else 1)) % 9
                    # Exhibit a CRT representative of the positive parameter.
                    sign = 1 if residue % 4 == 1 else -1
                    u = (residue-sign)*pow(2**30, -1, 9) % 9
                    root = (sign+2**30*u) % (9*2**30)
                    assert root % 36 == residue and root*root % D == 1
                    cells.append(residue)
            print("Common q-source, cells mod 36 up to sign", source, cells)
    for d in BASES:
        for h in (0, GAP):
            low, high = d*qs[0]+h, d*qs[-1]+h
            a = (high+8)//3
            slack = 2*low-high+2-2*L
            assert slack > 0 and high+2 < 3*a-3
            coarse, proof = ((low+2)//2-s-4 for s in (31, a))
            assert proof > qs[-1]//2+10
            p, z = high+1-a, a-2
            days = [((4*p+2*z)*.0066899224+(8*p+3*z)*cost)/86400 for cost in (0, .001)]
            print("d, h, slack, proof bits, supply floors, proof days",
                  d, h, slack, a, coarse, proof, days)


def deep(marked):
    qs = list(grid(10_940_000, 40_001))
    assert len(qs) == 18 and len({q*d+h for q in qs for d in BASES for h in (0, GAP)}) == 72
    slack = [2*qs[0]*d-qs[-1]*e+h+2-2*L
             for d, e, h in ((61, 61, 0), (67, 67, 0), (61, 67, GAP))]
    assert min(slack) > 0
    print("Fresh q limits, merged size margins", qs[0], qs[-1], slack)
    trial = [p for p in primes(2**16) if p % 8 in (1, 7)]
    squares = {p: {j*j % p for j in range(p)} for p in primes(257) if p > 2}

    def witness(k, i):
        # Use the signed w=1+i*2^(k-1). Verify N/p by reducing N modulo p*l.
        def residue(m):
            return (pow(2, 2*k+3, m)-(1+i*pow(2, k-1, m))**2) % m

        for p in trial:
            t = pow(2, k-1, p)
            if ((32-i*i)*t*t-2*i*t-1) % p or residue(p*p) == 0:
                continue
            for l, allowed in squares.items():
                if l != p and residue(p*l)//p not in allowed:
                    return p, l

    total = unresolved = 0
    empty = []
    for q in qs:
        images = {signed(trace(w, 67, q, 36)) for w in marked}
        sources = [y for y in range(1, 36, 4) if y % 3 and signed(trace(y, q, 67, 36)) in images]
        assert len(sources) == 2
        for y in sources:
            certificates = []
            for d in BASES:
                sign, square = signed(trace(y, q, d, 36))
                for h in (0, GAP):
                    n = d*q+h
                    k = (n-1)//2
                    desired = sign, square*pow(4, h//2, 9) % 9
                    addresses = [(i, 1+i*pow(2, k-1, 36)) for i in range(-5, 6)]
                    assert sum(w % 3 != 0 for _, w in addresses) == 7
                    for i, w in addresses:
                        if w % 3 and signed(w) == desired:
                            certificates.append((n, i, witness(k, i)))
            assert certificates
            total += len(certificates)
            missing = sum(check is None for _, _, check in certificates)
            unresolved += missing
            if not missing:
                empty.append((q, y))
                if len(empty) <= 4:
                    print("Zero q, y, signed addresses with (divisor, nonsquare modulus)",
                          q, y, certificates)
    print("Addresses, open, empty, guaranteed intact", total, unresolved, len(empty), len(empty)-3)
    assert (total, unresolved, len(empty)) == (162, 33, 11)


if __name__ == "__main__":
    seed_marks = seeds()
    target(search(), seed_marks)
    deep(seed_marks)
