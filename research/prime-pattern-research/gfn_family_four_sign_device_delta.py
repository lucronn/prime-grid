"""Check a one-word correction for a pair of preweighted degree-eight terminals."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from random import Random

from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_rotated_carry import K, LIMIT, ORDER, R, VARIABLE, fold, mont, root, times
from gfn_discovery_rotated_joint_bounds import bounds, scan
from gfn_family_four_sign_host import LABELS, grid
from gfn_family_packet_stream import DIGESTS, SOURCE
from gfn_half_fold_check import encode


def archive():
    name = "gfn_reuse_transform.cuh"
    source = (SOURCE/name).read_bytes()
    assert sha256(source).hexdigest() == DIGESTS[name]
    text = source.decode()
    start = text.index("PAIR_INLINE void terminal(")
    terminal = text[start:text.index("PAIR_INLINE int column_lane", start)]
    assert terminal.count("dot8<") == 2 and terminal.count("load<deep") == 2
    assert "floor_times(parity_oriented::finish(difference,q),inverse,q)" in terminal
    assert "correction" not in terminal
    assert "const int start = row*256+lane;" in text[text.index("void __launch_bounds__(256,3) both"):]
    print("Archived ordinary B terminal", DIGESTS[name])


def all_fields():
    """Bound the NEON signed interval on the wider scalar bank by exact rounding bins."""
    assert len(PRIMES) == 64 and (min(PRIMES), max(PRIMES)) == (810_024_961, 1_103_626_241)
    peaks = []
    for q in PRIMES:
        radius = 3*q//2
        assert radius < LIMIT and 8*q*q < 1 << 64
        maximum = covered = 0
        for j in range(-2, 3):
            lo = max(-radius, j*K-K//2)
            hi = min(radius, j*K+K//2-1)
            if lo > hi:
                continue
            covered += hi-lo+1
            for x in (lo, hi):
                assert (x+K//2)//K == j
                maximum = max(maximum, abs(x-j*q))
        assert covered == 2*radius+1
        rotation = Fraction(q, 2)+Fraction(radius*q, R)
        assert maximum+rotation < Fraction(3*q, 2) and 2*maximum <= radius
        peaks.append((Fraction(maximum, q), (maximum+rotation)/q, Fraction(2*maximum, q)))
    print("All 64 fields, center, forward and inverse sum ratios",
          *(float(x) for x in map(max, zip(*peaks, strict=True))))


def limits(q):
    raw, radius, *_ = bounds(q)

    def absolute(x):
        assert x < LIMIT
        return (LIMIT*q+x*(q//2))//R

    rotated = absolute(radius)
    low = absolute(rotated+radius)
    high = absolute(low+radius)
    anchored = max(low, high)+radius
    assert max(anchored, 3*radius) < LIMIT
    assert 2*(3*radius)*(q//2) < 1 << 63
    assert (3*radius*(q//2)+R-1)//R <= (q+3)//4
    return raw, rotated, low, high, anchored, 3*radius


def single(x, y, w, code, q):
    """Expand the one saved quotient and consume the already expanded wrap twice."""
    ratio = (code*q+LIMIT)//R
    assert encode(ratio, q)[1] == code
    rotated = times(x, w, q, True)
    low = times(rotated+y, ratio, q, True)
    high = times(low-x, w, q, True)
    return low, high


def pair(left, right, t, delta, unit, q):
    """Inputs are unreduced dot outputs in the two preweighted children."""
    x, ax, px = scan([mont(a+b, q) for a, b in zip(left, right, strict=True)], q)
    y, ay, py = scan([mont(a-b, q) for a, b in zip(left, right, strict=True)], q)
    w = t*pow(delta, -8, q) % q
    ratio = w*pow(w*w-1, -1, q) % q
    low, high = single(x, y, w, encode(ratio, q)[1], q)
    plus = times(x+y, w*pow(2*(w-1), -1, q) % q, q, True)
    minus = times(x-y, w*pow(2*(w+1), -1, q) % q, q, True)
    assert (low-plus-minus) % q == 0 and (high-plus+minus) % q == 0

    # Inject the anchored correction. The join uses 1/t, not 1/w.
    low, high = fold(low-ax, q), fold(high-ay, q)
    a = [low-v for v in px]
    b = [high-v for v in py]
    assert max(map(abs, a+b)) < LIMIT
    a = [v-q*(v//K) for v in a]
    b = [times(v, pow(t, -1, q), q, False) for v in b]
    assert min(a+b) >= -((q+3)//4) and max(a+b) <= q+(q+3)//4

    # Recover both original children over the unweighted radix J.
    for signed_t, raw in ((t, left), (-t, right)):
        factors = [unit*pow(delta, -i, q) % q for i in range(8)]
        k = [(a[i]+signed_t*b[i])*R*factors[i] for i in range(8)]
        c = [2*raw[i]*factors[i] for i in range(8)]
        for i in range(8):
            incoming = (k[i-1]-c[i-1])*(signed_t if i == 0 else 1)
            assert (incoming-delta*k[i]) % q == 0

    # On X=1, Y=0 the wrong ratio must change the first coordinate.
    damaged = single(1, 0, w, encode((ratio+1) % q, q)[1], q)
    assert (damaged[0]-w*ratio) % q != 0


def dots(data, w, q):
    """Dense signed child square with one rounded wrap on each wrapped product."""
    wrapped = [times(x, w, q, True) for x in data]
    return [sum(x*(data[k-i] if i <= k else wrapped[k-i]) for i, x in enumerate(data))
            for k in range(8)]


def replay():
    rng = Random(20261223163)
    tests = 0
    peaks = []
    for q in VARIABLE:
        peaks.append(limits(q))
        h = q//2
        z = (LIMIT*q+h*h)//R
        caps = [(i+1)*h*h+(7-i)*h*z for i in range(8)]
        omega = root(q, ORDER)
        for quarter in range(4):
            for offset in (0, 1, 2, 3, 19363, 32767):
                position = quarter*32768+offset
                t = pow(omega, 1+2*int(f"{position:017b}"[::-1], 2), q)
                r = (pow(t, ORDER//8, q)-pow(t, 3*ORDER//8, q)) % q
                assert r*r % q == 2
                for x, y, k, _ in LABELS:
                    a, b = grid.eighth(x, y)
                    for sign in (-1, 1):
                        delta = (a+sign*b*r) % q
                        unit = pow(sign*r-1, k, q)
                        w = t*pow(delta, -8, q) % q
                        assert w*w % q != 1
                        for u, v in product((-1, 1), repeat=2):
                            pair([u*d for d in caps], [v*d for d in caps], t, delta, unit, q)
                            tests += 1
                        left, right = [[rng.randint(-h, h) for _ in range(8)] for _ in range(2)]
                        pair(dots(left, w, q), dots(right, -w, q), t, delta, unit, q)
                        tests += 1
    print("Maximum raw, first rotation, low, high, anchor input, last subtraction",
          *map(max, zip(*peaks, strict=True)))
    print("Child pairs, coefficient equations, damaged ratios", tests, 16*tests, tests)


def counts():
    # Each consecutive 32-lane warp sees consecutive root records.
    nodes = len(VARIABLE)*(1 << 17)
    warps = nodes//32
    assert nodes == 655_360
    sectors = []
    for stride in (8, 4):
        touches = {(stride*lane+offset)//32 for lane in range(32) for offset in range(stride)}
        sectors.append(warps*len(touches))
    saved = sectors[0]-sectors[1]
    assert saved*32 == nodes*4
    print("Paired and single correction sectors, saved input bytes", *sectors, saved*32)
    print("Added low products and extra dependent product levels", 2*nodes, 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    archive()
    all_fields()
    counts()
    replay()
