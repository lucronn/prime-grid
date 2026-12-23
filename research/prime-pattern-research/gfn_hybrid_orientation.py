"""Check odd-group inverse scaling against exact negacyclic integer squares."""

from random import Random


R = 1 << 32
HALF = R >> 1
FIELDS = (998244353, 1004535809, 1224736769)


def center(x, q):
    return (x + q//2) % q - q//2


def signed(x):
    return (x + HALF) % R - HALF


def reduce_once(x, q):
    return x + q if x < 0 else x - q


def finish(product, q):
    correction = signed(product*(2-q))
    return (product >> 32) - ((correction*q) >> 32)


def levels(n, q):
    """Natural order roots. The mirror supplies the negative inverse."""
    assert (q-1) % n == 0 and (q-1)**2 % R == 0 and 7*q < 2*R
    for base in range(2, q):
        root = pow(base, (q-1)//n, q)
        if pow(root, n//2, q) == q-1:
            break
    else:
        raise ArithmeticError("missing primitive root")
    rows = []
    for depth in range(n.bit_length()-2):
        count = 1 << depth
        roots = []
        for group in range(count):
            reverse = int(f"{group:0{depth}b}"[::-1], 2)
            exponent = (2*reverse+1)*(n//(4*count))
            roots.append(pow(root, exponent, q))
        assert all(a*b % q == q-1 for a,b in zip(roots, reversed(roots)))
        if rows:
            for group, w in enumerate(roots):
                sign = -1 if group & 1 else 1
                assert (w*w - sign*rows[-1][group//2]) % q == 0
        rows.append(roots)
    return [[center(w*R, q) for w in row] for row in rows]


def transform(digits, q, rows, cut, fault=None):
    """Run the column stages first, then each middle row and its inverse."""
    n = len(digits)
    scale = pow(R, -2, q)
    x = [d*scale % q for d in digits]

    def stage(depth, groups, inverse):
        w = rows[depth]
        half = n//(2*len(w))
        for g in groups:
            swap = bool(g & 1)
            parent = bool(g & 2)
            if fault == "forward" or (fault == "row reset" and depth == cut):
                parent = False
            for i in range(2*g*half, (2*g+1)*half):
                a, b = x[i], x[i+half]
                if inverse:
                    if fault is None:
                        assert 4*(abs(a)+abs(b)) <= 7*q
                        assert -HALF <= a+b < HALF and -HALF <= a-b < HALF
                    total = reduce_once(a+b, q)
                    if swap and fault != "inverse":
                        diff = finish((a-b)*w[g], q)
                        left, right = diff, total
                    else:
                        diff = finish((b-a)*w[~g], q)
                        left, right = total, diff
                    if fault is None:
                        assert abs(total) <= q and 4*abs(diff) < 3*q
                else:
                    if parent:
                        u = finish((-a if fault != "mirror" else a)*w[~g], q)
                        v = reduce_once(b, q)
                    else:
                        u, v = reduce_once(a, q), finish(b*w[g], q)
                    left, right = u+v, u-v
                    assert 4*max(abs(left), abs(right)) < 7*q
                x[i], x[i+half] = left, right

    for depth in range(cut):
        stage(depth, range(1 << depth), False)
    width = n >> cut
    for row in range(1 << cut):
        def groups(depth):
            count = 1 << (depth-cut)
            return range(row*count, (row+1)*count)

        for depth in range(cut, len(rows)):
            stage(depth, groups(depth), False)
        w = rows[-1]
        for i in range(row*width, (row+1)*width, 2):
            a, b = reduce_once(x[i], q), reduce_once(x[i+1], q)
            g = i//4
            sign = -1 if i & 2 and fault != "pair sign" else 1
            if g & 1 and fault != "fold":
                u = finish(-sign*a*w[~g], q)
                even, odd = b*b+a*u, 2*b*u
            else:
                u = finish(sign*b*w[g], q)
                even, odd = a*a+b*u, 2*a*b
            for j, product in enumerate((even, odd)):
                value = finish(product, q)
                assert 25*abs(value) < 27*q
                x[i+j] = value if i & 2 else center(value, q)
        for depth in reversed(range(cut, len(rows))):
            stage(depth, groups(depth), True)
    for depth in reversed(range(cut)):
        stage(depth, range(1 << depth), True)
    return [z % q for z in x]


def direct(digits, q):
    n = len(digits)
    scale = (n//2)*pow(R, -5, q) % q
    terms = [(i, a) for i, a in enumerate(digits) if a]
    c = [0]*n
    for i, a in terms:
        for j, b in terms:
            c[(i+j) % n] += a*b if i+j < n else -a*b
    return [v*scale % q for v in c]


def check_fold_limit():
    # On eight zeros the first group at both forward levels is ordinary.
    # Its four terminal values are all zero. The signed reduction maps
    # each to -q, so without centering one sibling the odd sum overflows.
    q = FIELDS[-1]
    value = 0
    for w in levels(8, q):
        assert finish(value*w[0], q) == 0
        value = reduce_once(value, q)
    assert value == 0
    a = reduce_once(value, q)
    odd = finish(2*a*a, q)
    assert odd == q and 2*odd >= HALF and center(odd,q)+odd < HALF


def run():
    check_fold_limit()
    rng = Random(20261221189)
    cases = words = 0
    for q in FIELDS:
        for bits in range(2, 9):
            n = 1 << bits
            rows = levels(n, q)
            for digits in ([0]*n, [q-1]*n, [1]+[0]*(n-2)+[1],
                           [0, 1, q//2, q-1]*(n//4),
                           [rng.randrange(-q, q) for _ in range(n)]):
                expected = direct(digits, q)
                for cut in range(len(rows)):
                    assert transform(digits, q, rows, cut) == expected
                    cases += 1
                    words += n
        # Retain the physical nine-level column split with 512 independent rows.
        n = 1 << 13
        digits = [0]*n
        for i in (0, 1, 15, 16, 17, 4095, 4096, 4097, n-2, n-1):
            digits[i] = rng.randrange(1, q)
        assert transform(digits, q, levels(n,q), 9) == direct(digits, q)
        cases += 1
        words += n

    q = FIELDS[-1]
    digits = [rng.randrange(q) for _ in range(128)]
    rows = levels(len(digits), q)
    expected = direct(digits, q)
    for fault in ("forward", "row reset", "inverse", "mirror", "fold", "pair sign"):
        assert transform(digits, q, rows, 3, fault) != expected
    print("Matched squares, canonical words, rejected orientation faults, overflow controls",
          cases, words, 6, 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for orientation checks")
    run()
