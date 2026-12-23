"""Mixed-radix wrap estimates and algebraic CPU controls for M337223773.

The folded checksum and sparse Fourier patch are proposals. The controls
exercise their arithmetic and do not benchmark a production GPU kernel.
"""
from collections import defaultdict
import json
from math import erfc, factorial, isqrt, sqrt
from pathlib import Path
from random import Random


RACE = Path(__file__).resolve().parents[2]
N = 1 << 23
P = 337223773
M31 = (1 << 31) - 1
M61 = (1 << 61) - 1
CRT = M31 * M61
B = 1 << 16
Q = (1 << 22) - 17
T = 2268582
U = pow(T, B, Q)
INV_PHASE = pow(-P, -1, N)


def estimate(p, square, bins=4096):
    # e_i = ceil(ip/N), d_i = e_i - ip/N. A product term has weight
    # 2^(d_i+d_j-d_k). Its variance for independent uniform centered
    # digits is 2^(4p/N+2d_{i+1}+2d_{j+1}-2d_k)/144.
    # t=d_{k+2}. d_{i+1}+d_{j+1} is t or t+1. The two multiplicities
    # are Nt+1 and N-Nt-1. Ignore O(1/N) diagonal effects and use 2x
    # the variance for squares because off-diagonal pairs coincide.
    bits, part = divmod(2*p, N)
    cut = 1-part/N
    thresholds = (0.5, 15/16, 1, 17/16, 1.5, 2, 3)
    tails = {s: 0.0 for s in thresholds}
    for start, end, width in [(0, cut, bits), (cut, 1, bits+1)]:
        # Separate the two intervals where floor(2p/N+t) is constant.
        step = (end-start)/bins
        for i in range(bins):
            t = start+(i+0.5)*step
            sigma = 2**width*sqrt((4-3*t)*N*(2 if square else 1))/12
            z = CRT/(sqrt(2)*sigma)
            for s in thresholds:
                tails[s] += N*step*erfc(s*z)
    return dict(above_half=tails[0.5], above_modulus=tails[1],
                above_two=tails[2], above_three=tails[3],
                above_guard=tails[15/16] if square else None,
                beyond_first_guard_band=tails[17/16] if square else None,
                parity_corrections=tails[0.5]-tails[1.5] if square else None)


def run_estimates():
    ref = json.loads((RACE / "parity/check_math.json").read_text())
    results = {}
    for p in (332268407, 335064503, P):
        squaring = estimate(p, True)
        product = estimate(p, False)
        if p == 332268407:
            for label, item in (("squares", squaring), ("products", product)):
                assert abs(item["above_half"]/ref[label]["raw_per_operation"]-1) < 1e-5
        rate = squaring["above_modulus"]
        # Independent locations are a further heuristic. The actual
        # centered-digit variances vary with phase across every bucket.
        counts = {n: rate**n/(factorial(n)*B**(n-1)) for n in (2, 3, 4)}
        results[p] = dict(bits_per_word=p/N, square=squaring, product=product,
                          expected_same_bucket_groups_per_square=counts)
    return results


def signatures():
    assert all(Q%d for d in range(2, isqrt(Q)+1))
    assert pow(T, N, Q) == 2 and U == 4124363
    assert B*(Q-1)**2 < 2**60 < M61 and CRT % Q
    # After parity, true minus reconstructed is an integer multiple of 2 CRT.
    # For bucket b = i mod B write r_i = (-p i mod N) = r_b mod B + m B.
    # Divide the residual by 2 CRT T^(r_b mod B). The remainder is a
    # signed sum of U^m, for m from 0 through 127.
    result = {0: ()}
    for m in range(N//B):
        for sign in (-1, 1):
            term = sign*pow(U, m, Q)
            result[term % Q] = ((m, sign),)
            result[2*term % Q] = ((m, 2*sign),)
            for n in range(m):
                for other in (-1, 1):
                    code = (term + other*pow(U, n, Q)) % Q
                    result[code] = ((m, sign), (n, other))
    # Equality of the count to the number of patterns proves injectivity.
    length = N//B
    assert len(result) == 1+4*length+2*length*(length-1) == 33025
    return result


def start(i):
    return (i*P+N-1)//N


def fold(values):
    result = defaultdict(int)
    for i, x in values.items():
        phase = (-P*i) % N
        result[i%B] += x*pow(U, phase//B, Q)
    return {b: x*pow(T, (-P*b) % B, Q) % Q for b, x in result.items()}


def test_folded(decoder, rng):
    # Sparse input at the real N. Brute force the full weighted integer
    # square from digit bit offsets, and the folded cyclic square mod Q.
    positions = [0, 1, N-2, N-1, B, N-B, *rng.sample(range(N), 80)]
    x = {}
    for i in positions:
        half = 1 << (start(i+1)-start(i)-1)
        x[i] = rng.randrange(-half, half)
    actual = defaultdict(int)
    for i, a in x.items():
        for j, b in x.items():
            k = (i+j) % N
            shift = start(i)+start(j)-start(i+j)
            assert shift in (0, 1)
            actual[k] += (a*b) << shift
    reference = defaultdict(int)
    folded = fold(x)
    for i, a in folded.items():
        for j, b in folded.items():
            reference[(i+j)%B] += a*b
    assert fold(actual) == {b: y%Q for b, y in reference.items()}
    # Simulate two signed aliases within one bucket, a singleton,
    # a repeated position, and both ends of the cyclic buffer.
    changes = {0: 1, N-B: -1, 1: -1, N-1: 2, N-2: 1}
    damaged = actual.copy()
    for i, n in changes.items():
        damaged[i] -= 2*CRT*n
    recovered = {}
    observed = fold(damaged)
    for b in set(reference) | set(observed):
        residual = (reference[b]-observed.get(b, 0)) % Q
        if residual:
            low = (-P*b) % B
            code = residual*pow(2*CRT*pow(T, low, Q), -1, Q) % Q
            for m, sign in decoder[code]:
                k = INV_PHASE*(low+B*m) % N
                assert k % B == b
                recovered[k] = sign
    assert recovered == changes
    return dict(positions=len(x), integer_coefficients=len(actual),
                folded_coefficients=len(reference), recovered=recovered)


def corrections(k):
    # The correction is 2 CRT = 2^93 - 2^62 - 2^32 + 2. These three
    # signed even digits preserve the parity map for the next square.
    h = start(k+1)-start(k)
    pair = start(k+2)-start(k)
    parts = (2-2**32, -2**(62-h), 2**(93-pair))
    assert all(d % 2 == 0 for d in parts)
    assert sum(d << (start(k+j)-start(k)) for j, d in enumerate(parts)) == 2*CRT
    return parts


def mul(a, b, q):
    return ((a[0]*b[0]-a[1]*b[1]) % q, (a[0]*b[1]+a[1]*b[0]) % q)


def power(a, n, q):
    out = (1, 0)
    while n:
        if n & 1:
            out = mul(out, a, q)
        a = mul(a, a, q)
        n //= 2
    return out


def test_patch(rng):
    # Verify the linearity patch at selected frequencies of a 512-point
    # row in F_(M31^2) and F_(M61^2). This is a mathematical layout,
    # independent of PRPLL's physical order, row phases and twiddle tables.
    count = 0
    for q in (M31, M61):
        w = pow(2, pow(N, -1, q.bit_length()), q)
        assert pow(w, N, q) == 2
        root = power((1, 2 if q == M31 else 4), (q*q-1)//512, q)
        assert power(root, 256, q) == (q-1, 0)
        for k in (0, 1, N-1, N-2, *rng.sample(range(N), 4)):
            for j, delta in enumerate(corrections(k)):
                i = (k+j) % N
                col, row = divmod(i//2, 8192)
                base = [rng.randrange(-2**39, 2**39) for _ in range(1024)]
                changed = base.copy()
                changed[2*col+i%2] += delta
                def weighted(lane, value):
                    idx = 2*(8192*(lane//2)+row) + (lane&1)
                    return value*pow(w, (-P*idx)%N, q) % q
                def frequency(values, f):
                    point = power(root, f, q)
                    acc = (0, 0)
                    for a in range(1022, -1, -2):
                        re, im = mul(acc, point, q)
                        acc = ((re+weighted(a, values[a])) % q,
                               (im+weighted(a+1, values[a+1])) % q)
                    return acc
                shift = weighted(2*col+i%2, delta)
                impulse = (0, shift) if i%2 else (shift, 0)
                for f in (0, 1, 319, 511):
                    old = frequency(base, f)
                    patch = mul(impulse, power(root, f*col, q), q)
                    assert tuple((a+b)%q for a, b in zip(old, patch)) == frequency(changed, f)
                    count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    rng = Random(P)
    decoder = signatures()
    data = dict(estimates=run_estimates(), buckets=B, modulus=Q, root=T, short_root=U,
                distinct_signatures=len(decoder), max_folded_convolution=B*(Q-1)**2,
                control=test_folded(decoder, rng), patched_frequency_checks=test_patch(rng))
    print(json.dumps(data, indent=2))
