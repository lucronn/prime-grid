"""High-digit elimination and exact neighboring coefficient controls."""

from collections import Counter
from fractions import Fraction
from functools import cache

from quadratic_line_radius_strip_singular_section import normalized_phi, unit_power


SLOPE = 1_584_962_501
DEN = 1_000_000_000
GUARD = 12
HEIGHT = 209_590_315


def cut(i, w):
    return w + 4 + SLOPE*i//DEN


def offsets(b0, height, w):
    """Generate rounded quotients minus one modulo 16 using nested bit windows."""
    @cache
    def power(n):
        return 3**n

    def visit(left, right, word):
        if left == right:
            rounded = (word + (1 << (GUARD-1))) >> GUARD
            yield (rounded-1) % 16
            return
        mid = (left+right)//2
        width = GUARD + 4 + cut(mid, w) - cut(left, w)
        yield from visit(left, mid, word % (1 << width))
        width = GUARD + 4 + cut(right, w) - cut(mid+1, w)
        shift = cut(mid+1, w) - cut(left, w)
        moved = word*power(mid+1-left) >> shift
        yield from visit(mid+1, right, moved % (1 << width))

    width = GUARD + 4 + cut(height, w) - cut(1, w)
    root = ((b0 << GUARD) >> cut(1, w)) % (1 << width)
    yield from visit(1, height, root)


def setup(A, height, w):
    B = 3**height
    G, rem = divmod(A-B-5, 8)
    assert not rem and 0 <= G < B << w and A % 3 == 1
    P = 1 << (cut(height, w)+3)
    assert P > A
    M = (-A*pow(B, -1, P)) % P
    b0 = M+1
    L = M*B + A
    c, rem = divmod(L, P)
    assert not rem and 0 < c < B and c % 3
    return B, G, P, b0, L-5, c


def bridge(A, height, w, common=None):
    B, G, _, b0, top, c = setup(A, height, w)
    if common is None:
        digits = list(offsets(b0, height, w))
    else:
        suffix, reference = common
        digits = list(offsets(b0, height-len(suffix), w)) + suffix
        # Only the final offset need be corrected modulo 16 for the direct check.
        digits[-1] = (digits[-1] + 8*(c-reference)) % 16
    powers = [1 << cut(i, w) for i in range(1, height+1)]
    bottom = (b0-digits[0]*powers[0]) % (16*powers[0])
    peak = (-5-3*digits[-1]*powers[-1]) % (8*powers[-1])
    links = []
    v = b0
    previous = None
    largest_error = 0
    for i, (digit, Q) in enumerate(zip(digits, powers)):
        # Independent reconstruction for the control only.
        exact = (v//Q//16)*16 + digit
        if exact*Q > v:
            exact -= 16
        error = abs(v-(exact+1)*Q)
        assert 100*error <= 52*Q
        largest_error = max(largest_error, (1_000_000*error)//Q)
        if previous is not None:
            ratio = Q//powers[i-1]
            link = (ratio*digit-3*digits[i-1]+8) % 16 - 8
            assert -4 <= link <= 3 and link == ratio*exact-3*previous
            links.append(link)
        else:
            assert bottom == b0 - exact*Q
        previous = exact
        v *= 3
    assert peak == top - 3*previous*powers[-1]
    assert 0 < bottom and bottom+8*(G//B) < 2*powers[0]
    assert 0 < peak < 6*powers[-1]
    return G, powers, links, bottom, peak, largest_error


def shortened(A, height, w):
    G, powers, links, bottom, peak, _ = bridge(A, height, w)
    counts = {(peak, G): 1}
    for i in reversed(range(height)):
        after = Counter()
        for (upper, remaining), copies in counts.items():
            for u in range(remaining % 3, remaining+1, 3):
                small, rem = divmod(upper+u, 3)
                assert not rem and 0 <= u < powers[i] and 0 <= small < 2*powers[i]
                if u & small:
                    continue
                lower = small-3*u
                if i:
                    lower += links[i-1]*powers[i-1]
                after[lower, (remaining-u)//3] += copies
        counts = after
    assert all(order == bottom + 8*j for order, j in counts)
    return Counter({j: value for (_, j), value in counts.items()})


def ordinary(A, height, w):
    B, G, P, b0, top, c = setup(A, height, w)
    answers = Counter()
    for j in range(G//B + 1):
        counts = {b0+8*j: 1}
        for i in range(1, height+1):
            limit = top//(3**(height-i))
            high = c//(3**(height-i+1))
            after = Counter()
            for lower, copies in counts.items():
                largest = (limit-3*lower)//8
                first = largest if i == height else 0
                for u in range(first, largest+1):
                    v = lower+3*u
                    assert u < P//8 and v//P == high
                    if not u & v:
                        after[3*lower+8*u] += copies
            counts = after
        answers[j] = counts[top]
    return answers


def tiny(heights):
    stats = Counter()
    for h in heights:
        B = 3**h
        starts = (0, 3, 6, 9) if h == 1 else (0, 1, 2, 3)
        for j0 in starts:
            start = B*(8*j0+1)+5
            A = start + (64-start) % 72
            G = (A-B-5)//8
            w = max(1, (G//B).bit_length())
            direct = ordinary(A, h, w)
            result = shortened(A, h, w)
            assert direct == result
            stats["centers"] += 1
            stats["queries"] += len(direct)
            stats["paths"] += sum(direct.values())
            stats["odd"] += sum(n % 2 for n in direct.values())
            if G <= 1024:
                Y = normalized_phi(h, G)
                b0 = setup(A, h, w)[3]
                for j, value in direct.items():
                    degree = G-B*j
                    expansion = unit_power(Y, b0+8*j, degree)
                    assert (expansion >> degree) & 1 == value % 2
                    stats["series"] += 1
    print("small", heights, dict(stats))


def floor_sum(n, m, a, b):
    """Sum floor((a*i+b)/m), 0 <= i < n, by Euclidean reciprocity."""
    result = 0
    while n:
        result += n*(n-1)//2*(a//m) + n*(b//m)
        a, b = a % m, b % m
        if not a:
            break
        n, b = divmod(a*n+b, m)
        a, m = m, a
    return result


def costs():
    def log_bounds(n):
        x = Fraction(n-1, n+1)
        lo = 2*sum(x**k/k for k in range(1, 65, 2))
        return lo, lo + 2*x**65/(65*(1-x*x))

    assert log_bounds(3)[1]*DEN < log_bounds(2)[0]*SLOPE
    for h in (1, 3, 5, 7, 4095):
        assert floor_sum(h, DEN, SLOPE, SLOPE) == sum(i*SLOPE//DEN for i in range(1, h+1))
    H = HEIGHT
    bits = floor_sum(H, DEN, SLOPE, SLOPE) + 41*H
    total = (H-1)*(GUARD+4) + (H-1).bit_length()*(cut(H, 36)-cut(1, 36))
    assert cut(H, 36) % 2 == 1
    assert Fraction(H*SLOPE, DEN) < cut(H, 36)-39-Fraction(3, 20)
    assert Fraction(2**38 + 3**13, 2**39)**20 < 8*Fraction(451, 1000)**20
    common = 69_863_447 - 1 + 4
    unique = H-1-common
    print("common, unique, 50-row bytes", common, unique, (3*(common+50*unique)+7)//8)
    print("edge cut range", cut(1, 36), cut(H, 36), "low bit sites", bits,
          "link bytes", (3*(H-1)+7)//8, "window bits <=", total)


def shared():
    height = 4093
    depth = 1365
    B = 3**height
    X = B*3**13
    progression = 3**depth << 48
    residue = pow(1 << 48, -1, 3**depth) << 48
    common = None
    for i in range(4):
        start = B*(2**19-1)**2 + X*(4+i)//8 + 1
        center = start + (residue-start) % progression
        _, _, _, b0, _, c = setup(center, height, 36)
        _, powers, links, bottom, peak, error = bridge(center, height, 36, common)
        if common is None:
            common = list(offsets(b0, height, 36))[-depth:], c
            tail = links[-(depth-1):]
        assert links[-(depth-1):] == tail
        assert links[:4] == [3-powers[j+1]//powers[j] for j in range(4)]
        assert bottom == powers[0]+1 and peak == 2*powers[-1]-5
        print("shared model", i, "links", len(tail), "max error in millionths", error)


if __name__ == "__main__":
    tiny((1, 3))
    tiny((5, 7))
    height = 4095
    start = (3**height)*(2**19-1)**2 + (3**(height+13)+1)//2
    modulus = 9 << 48
    center = start + ((1 << 48)-start) % modulus
    result = bridge(center, height, 36)
    print("surrogate", height, "link counts", dict(Counter(result[2])),
          "max error in millionths", result[-1])
    shared()
    costs()
