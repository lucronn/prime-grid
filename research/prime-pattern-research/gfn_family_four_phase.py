"""Check floor-high quotients on the nine skipped forward levels of the rotated square.

All bounds apply to the signed input boxes. A failing box test need not correspond
to a reachable transform state. Costs count logical operations and table words.
"""

from collections import Counter
from math import gcd

import numpy as np

from gfn_aligned_supply import N
from gfn_discovery_direct_short import nonsquare
from gfn_discovery_rotated_wings import FIXED, VARIABLE, K, LIMIT, R, bounds


def first_shift(t, modulus, low, high):
    """Find the least d >= 0 with low <= d*t mod modulus <= high."""
    d = (low+t-1)//t
    if d*t <= high:
        return d
    # Find the first translate [low+j*modulus, high+j*modulus] hitting tZ.
    # Failure at j=0 means the interval of residues below does not wrap.
    # The modulus strictly decreases. Our initial interval contains R/2,
    # a multiple of gcd(t,R), so some translate must succeed.
    left, right = (-high) % t, (-low) % t
    assert 0 < left <= right < t and modulus % t
    j = first_shift(modulus % t, t, left, right)
    return (j*modulus+low+t-1)//t


def plain_obstruction(q, w, t, radius, depth):
    """Return a lower bound on excess over INT_MAX for every unshifted root."""
    if depth == 0:
        # The first root is a square root of -1. Test actual signed words.
        root, quotient = int(w[0]), int(t[0])
        assert root*root % q == q-1 and radius == q
        for i in range(1, 4097):
            for y in (i, -i, q-i, i-q):
                value = y*root-q*(y*quotient//R)
                if q-1+value > LIMIT:
                    # V(-y)=q-V(y). At y any nonnegative multiple of q
                    # still fails. At -y any negative multiple still fails.
                    assert -y*root-q*((-y*quotient)//R) == q-value
                    return q-1+value-(LIMIT-1)
        raise AssertionError("no initial floor counterexample")

    # 0,t,...,4t are distinct mod R. Otherwise q divides j*w for 1<=j<=4
    # since |j*(Rw-qt)| <= 2q < R. A circular gap <= R/5 gives a signed
    # y with |y|<=4 and {yt/R} >= 4/5. Negating w just negates this y.
    # Also, any fixed nonzero multiple of q added to V fails at y=0.
    assert 2*q < R and radius+q > LIMIT
    lower = 4*q//5-1
    assert radius+lower > LIMIT
    largest = np.zeros_like(w)
    for i in range(1, 5):
        product = i*t
        assert np.all(product % R)
        pos = i*w-q*(product//R)
        neg = -i*w-q*((-product)//R)
        largest = np.maximum(largest, np.maximum(pos, neg))
    assert np.all(largest >= lower)
    return radius+int(largest.min())-(LIMIT-1)


def offsets(q, w, t, radius, cap):
    """Fit the original rounded product cap with a shifted floor product.

    For |y|<=radius, choose d>0, k=floor(d*t/R), and phase=d*t mod R.
    Then h=high(y+d,t)-k=floor((y*t+phase)/R). The numerator of
    y*w-q*h is y*(Rw-qt)+q*((y*t+phase) mod R - phase), divided by R.
    For a negative root use -t and -d, with the same phase and k.
    """
    error = np.abs(w*R-q*t)
    assert np.all(error <= q//2) and np.all((0 < t) & (t < LIMIT))
    allowance = (cap+1)*R-1-radius*error
    low = R-allowance//q
    assert np.all((0 < low) & (low <= LIMIT))

    # Vectorize the zero-translate case, then use Euclidean descent.
    d = (low+t-1)//t
    later = d*t > R-low
    d[later] = [first_shift(a, R, b, R-b)
                for a, b in zip(t[later].tolist(), low[later].tolist(), strict=True)]
    assert 0 < d.min() <= d.max() < 1 << 25 and radius+(1 << 25) < LIMIT
    k, phase = np.divmod(d*t, R)
    assert 0 <= k.min() <= k.max() < 1 << 24
    assert np.all((low <= phase) & (phase <= R-low))
    peak = (radius*error+q*np.maximum(phase, R-phase))//R
    assert np.all(peak <= cap) and cap+radius < LIMIT
    return d, k, low, peak


def check_words(q, w, t, radius, cap, d, k):
    """Compare both root signs against field multiplication at the endpoints and zero."""
    changes = 0
    for sign in (-1, 1):
        for y in (-radius, 0, radius):
            high = ((y+sign*d)*(sign*t) >> 32)-k
            assert np.all((-LIMIT <= high) & (high < LIMIT))
            product = sign*y*w-q*high
            rounded = sign*y*w-q*((sign*y*t+LIMIT)//R)
            assert np.all(np.abs(product) <= cap)
            assert np.all((product-sign*y*w) % q == 0)
            assert np.all((product == rounded) | (np.abs(product-rounded) == q))
            changes += int(np.count_nonzero(product != rounded))
    return changes


def check_worst(record):
    """Independently minimize the shift by inverting each attainable phase."""
    d, q, depth, index, w, t, k, low = record
    divisor = gcd(t, R)
    inverse = pow(t//divisor, -1, R//divisor)
    assert 0 <= R-2*low < 1000 and index & 2 == 0
    candidates = [(a//divisor)*inverse % (R//divisor)
                  for a in range(low, R-low+1) if a % divisor == 0]
    assert min(candidates) == d and d*t//R == k
    print("Largest d, q, depth, index, |w|, |t|, k, low", *record)
    print("Phase width, attainable phases, selected phase", R-2*low, len(candidates), d*t % R)


def check():
    assert N == 1 << 21 and R == 1 << 32 and len(FIXED+VARIABLE) == 11
    stats = Counter()
    shifts, excess, peaks = [], [], []
    for q in FIXED+VARIABLE:
        # Check both endpoints in each of the four plain shift bins.
        pad = max(q-K, 2*(K-q))
        for j in range(-2, 2):
            for x in (j*K, (j+1)*K-1):
                assert -pad <= x-q*(x >> 30) <= q+pad
        levels = [q]+bounds(q)
        assert len(levels) == 18 and max(levels) < LIMIT
        # The rotated wing rounds both arms. Its first weight has a
        # quarter-width bound on S and residual R-4q on the fixed T arm.
        error = q//4 if q in VARIABLE else abs(R-4*q)
        assert error <= q//4
        assert levels[2] == ((LIMIT*q+levels[1]*error)//R
                             +(LIMIT*q+levels[1]*(q//2))//R)
        generator = nonsquare(q)
        powers = np.ones(1 << 17, dtype=np.int64)
        for depth in range(17):
            n = 1 << depth
            step = pow(generator, (q-1)//(4*n), q)
            assert pow(step, 2*n, q) == q-1
            powers[n:2*n] = powers[:n]*step % q
            radius = levels[depth]
            if depth % 2:
                if depth > 1:
                    assert levels[depth+1] == q+pad+(radius*(q//2)+R-1)//R
                continue
            cap = (LIMIT*q+radius*(q//2))//R
            assert levels[depth+1] == radius+cap
            w = np.minimum(powers[n:2*n], q-powers[n:2*n])
            t = (R*w+q//2)//q
            excess.append(plain_obstruction(q, w, t, radius, depth))
            d, k, low, peak = offsets(q, w, t, radius, cap)
            stats["different words"] += check_words(q, w, t, radius, cap, d, k)
            i = int(d.argmax())
            shifts.append((int(d[i]), q, depth, i, int(w[i]), int(t[i]), int(k[i]), int(low[i])))
            peaks.append((radius+int(peak.max()), radius+cap, radius+int(d.max())))
            stats["root classes"] += n
            stats["unit shift"] += int(np.count_nonzero(d == 1))
            stats["zero correction"] += int(np.count_nonzero(k == 0))
            stats["shift exceeds int16"] += int(np.count_nonzero(d >= 1 << 15))
            # Twinned forward roots reflect index j when bit 1 is set.
            # At local depth 1 the reciprocal adds a sign, irrelevant to k.
            j = np.arange(n)
            indices = np.where(j & 2, n-1-j, j)
            stats["input adds"] += N//2
            stats["nonzero high offsets"] += (N//(2*n))*int(np.count_nonzero(k[indices]))
            # The depth-3 twin loads reuse mirrored rows. Count stored
            # metadata for the current layout, with two new int32 words.
            stats["offset bytes"] += 8*(n//2 if depth and depth % 4 == 0 else n)

    assert min(excess) > 0 and stats["root classes"] == 961_191
    print("Plain overflow witnesses, smallest excess", stats["root classes"], min(excess))
    print("Peak certified output, reference bound, shifted input", *map(max, zip(*peaks, strict=True)))
    print("Signed endpoint and zero comparisons", 6*stats["root classes"])
    print(dict(stats))
    check_worst(max(shifts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic assertions")
    check()
