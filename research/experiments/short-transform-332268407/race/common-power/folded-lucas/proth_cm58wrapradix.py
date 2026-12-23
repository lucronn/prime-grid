"""Pooled Proth by balanced polynomial Montgomery reduction at inverse multipliers."""

from hashlib import sha256
from math import prod
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_poly
import numpy as np

from proth_cm58wraptorus import FIRST, M, N as OLD_N, mask as prior_mask

N = OLD_N-2
MASK_HASH = "9ea743b5f8fe82b0dc12be9dea4f289962f293fdef8dc1f65e45db2e5b3ae9ac"
WITNESSES = ((46_982_847, 950_771_851), (50_631_519, 947_989_561))


def parameters(m, indices):
    assert m >= 3 and m % 2 == 1 and indices
    c = 29 << m
    factors = [FIRST+6*i for i in indices]
    assert all(29*s*s < 1 << m for s in factors)
    # ||F||_1 equals the sum of the positive coefficients after replacing X by -X.
    poly = [1]
    for s in factors:
        poly.append(0)
        for j in range(len(poly)-1, 0, -1):
            poly[j] -= s*poly[j-1]
    height = sum(map(abs, poly))
    t, capacity = 1, c
    while height > capacity:
        t += 1
        capacity *= c
    length = len(indices)+2*t+8
    length += length % 2
    assert length <= c
    return c, length, poly


def centered(value, c):
    return (value+c//2) % c-c//2


def column_product(left, right, j):
    first = max(0, j+1-len(right))
    stop = min(len(left), j+1)
    return sum(left[k]*right[j-k] for k in range(first, stop))


def streaming_step(state, c, length, poly, *, inverse_only=False):
    """Compute low cancellation digits and high output without a wide product."""
    cancel = []
    result = []
    carries = [0, 0]
    for j in range(length if inverse_only else 2*length):
        v = column_product(state, state, j)-carries[j % 2]
        v += column_product(poly, cancel, j)
        if j < length:
            digit = centered(-v, c)
            cancel.append(digit)
            carries[j % 2] = (v+digit)//c
        else:
            digit = centered(v, c)
            result.append(digit)
            carries[j % 2] = (v-digit)//c
    if inverse_only:
        return cancel
    assert not any(carries) and not any(result[-4:])
    return result[:-4]


def normalize(poly, c, limit):
    """Canonical low digits modulo X^limit under the relation X² = -c."""
    carries = [0, 0]
    digits = []
    for j in range(limit):
        v = int(poly[j])-carries[j % 2]
        digit = centered(v, c)
        carries[j % 2] = (v-digit)//c
        digits.append(digit)
    return fmpz_poly(digits)


def convolution_step(state, c, length, poly, inverse):
    square = state*state
    low = normalize(square, c, length)
    cancel = normalize(low.mul_low(inverse, length), c, length)
    total = normalize(square+poly*cancel, c, 2*length)
    assert not total.truncate(length) and total.degree() < 2*length-4
    return total.right_shift(length)


def evaluate(state, s, c, length):
    """Return s^length A(1/s) modulo the label using Horner's rule."""
    n = 1+c*s*s
    acc = 0
    for digit in state:
        acc = (s*acc+int(digit)) % n
    return acc*pow(s, length-len(state)+1, n) % n


def readout(state, indices, c, length):
    found = []
    for i in indices:
        s = FIRST+6*i
        n = 1+c*s*s
        b = evaluate(state, s, c, length)
        if pow(b, 29*s*s, n) == n-1:
            found.append(i)
    return found


def check_steps(m, indices):
    c, length, poly = parameters(m, indices)
    inverse = fmpz_poly(streaming_step([1], c, length, poly, inverse_only=True))
    f = fmpz_poly(poly)
    assert not normalize(f*inverse+1, c, length)
    state = [3]
    multipliers = [FIRST+6*i for i in indices]
    labels = [1+c*s*s for s in multipliers]
    residues = [3*pow(s, length, n) % n for s, n in zip(multipliers, labels, strict=True)]
    bits = []
    for _ in range(m-1):
        fast = convolution_step(fmpz_poly(state), c, length, f, inverse)
        state = streaming_step(state, c, length, poly)
        assert fmpz_poly(state) == fast
        residues = [b*b % n for b, n in zip(residues, labels, strict=True)]
        for s, expected in zip(multipliers, residues, strict=True):
            assert evaluate(state, s, c, length) == expected
        bits.append(sum(abs(x).bit_length() for x in state))
    answer = readout(state, indices, c, length)
    assert answer == [i for i, n in zip(indices, labels, strict=True) if fmpz(n).is_prime()]
    print("Checked M, r, L, primes", m, len(indices), length, answer)
    print("States, average magnitude bits, dense product bits",
          len(bits), round(sum(bits)/len(bits), 1), prod(labels).bit_length())


def run_chain(m, indices):
    c, length, poly = parameters(m, indices)
    inverse = fmpz_poly(streaming_step([1], c, length, poly, inverse_only=True))
    f = fmpz_poly(poly)
    state = fmpz_poly([3])
    for _ in range(m-1):
        state = convolution_step(state, c, length, f, inverse)
    return readout(state.coeffs(), indices, c, length)


def benchmark(m, indices):
    shared, direct = [], []
    for _ in range(3):
        start = process_time()
        answer = run_chain(m, indices)
        middle = process_time()
        labels = [1+(fmpz(29*(FIRST+6*i)**2) << m) for i in indices]
        ordinary = [i for i, n in zip(indices, labels, strict=True)
                    if pow(fmpz(3), (n-1)//2, n) == n-1]
        end = process_time()
        assert answer == ordinary
        shared.append(middle-start)
        direct.append(end-middle)
    assert answer == [i for i, n in zip(indices, labels, strict=True) if n.is_prime()]
    print("M, r, primes, median ms pooled and direct", m, len(indices), answer,
          round(1000*median(shared), 4), round(1000*median(direct), 4))


def digit_factor(counts, power, p):
    """One base-p digit of the product of (1-aX)^counts[a]."""
    poly = [1]
    for a in range(1, p):
        for _ in range(counts[a]//power % p):
            poly.append(0)
            for j in range(len(poly)-1, 0, -1):
                poly[j] = (poly[j]-a*poly[j-1]) % p
    return [(j, x) for j, x in enumerate(poly) if x]


def projected(counts, length, step, positions):
    """Uncarried coefficient queries. The field has odd prime order greater than 3."""
    p = len(counts)
    assert step >= 1 and p > 3 and fmpz(p).is_prime()
    period = p-1
    while period//(p-1) < max(counts[1:]):
        period *= p
    d = (length*(pow(2, step, period)-1)-1) % period+1
    scale = pow(3, pow(2, step, p-1), p)
    limit = 1
    while limit <= max(d+max(positions), max(counts[1:])):
        limit *= p
    inverse = [limit-n if n else 0 for n in counts]
    factors = []
    power = 1
    while power < limit:
        factors.append((digit_factor(counts, power, p), digit_factor(inverse, power, p)))
        power *= p
    output = []
    for z in positions:
        # Sum F_a h_b at a+b=d+z and a<=z. The second carry tracks z-a.
        total, bound = d+z, z
        states = {(0, 0): 1}
        for left, right in factors:
            nxt = {}
            for (carry, borrow), value in states.items():
                for a, fa in left:
                    diff = (bound % p-a+borrow)//p
                    for b, hb in right:
                        excess = a+b+carry-total % p
                        if excess % p == 0:
                            key = excess//p, diff
                            nxt[key] = (nxt.get(key, 0)+value*fa*hb) % p
            states = {key: v for key, v in nxt.items() if v}
            total //= p
            bound //= p
        output.append(scale*states.get((0, 0), 0) % p)
    return d, output


def projection_checks():
    trials = 0
    for r in (1, 4, 11, 19):
        c, length, poly = parameters(127, list(range(r)))
        inverse = [1]
        for step in (1, 2, 3, 5):
            d = length*((1 << step)-1)
            while len(inverse) < d:
                j = len(inverse)
                inverse.append(-column_product(poly, inverse, j))
            raw = (1-fmpz_poly(poly)*fmpz_poly(inverse)).right_shift(d)
            raw *= 3**(1 << step)
            for p in (5, 7, 11):
                counts = [0]*p
                for i in range(r):
                    counts[(FIRST+6*i) % p] += 1
                _, values = projected(counts, length, step, range(r))
                assert values == [int(raw[j]) % p for j in range(r)]
                trials += r
            if step == 1 and max(abs(int(raw[j])) for j in range(r)) < c//2:
                assert raw == fmpz_poly(streaming_step([3], c, length, poly))
    print("Literal uncarried coefficient checks", trials)


def collision():
    """Same exponent, lengths, sieve and all uncarried projections, different decisions."""
    m = 67
    indices = (50_000_760, 54_850_605)
    s, t = [FIRST+6*i for i in indices]
    n, other = [1+(29*x*x << m) for x in (s, t)]
    factors = (146830489892078467, 3156929730588544394027)
    assert prod(factors) == other and min(factors) > 947_918_838
    assert n.bit_length() == other.bit_length() == 129
    assert all(fmpz(a).is_prime() for a in (n, *factors))
    assert run_chain(m, [indices[0]]) == [indices[0]]
    assert run_chain(m, [indices[1]]) == []
    for p in (5, 7, 11, 13, 17, 19):
        assert s % p == t % p != 0 and (s*s-t*t) % (p-1) == 0
        for step in range(1, m):
            d = 12*((1 << step)-1)
            assert pow(s, d, p) == pow(t, d, p)
    print("Projection collision at the same 129-bit size", indices, factors)


def at_scale(live):
    r, p = 5_169_700, 7
    length = r+10
    assert 60*length+6 < M and 24*(3*length-1) > M+5
    counts = np.zeros(p, dtype=np.int64)
    flags = np.frombuffer(live, dtype=np.uint8)
    remaining = r
    for start in range(0, len(flags), 1 << 18):
        ids = start+np.flatnonzero(flags[start:start+(1 << 18)])[:remaining]
        counts += np.bincount((FIRST+6*ids) % p, minlength=p)
        remaining -= len(ids)
        if remaining == 0:
            break
    assert counts.sum() == r and FIRST+6*int(ids[-1]) > 2**24
    exponents = 7**7-counts[1:]
    assert np.all(exponents//7**5 == 5) and sum(exponents % 7**5) == 5104
    assert 2*6*7**5+5104 < length % (6*7**7) == 3*6*7**5-74074
    places = (0, 1, 2, 12345, r//2, r-1)
    print("First r, last index, classes", r, ids[-1], counts.tolist())
    for step, first, value in ((1, 74074, 1), (2, 4255902, 4), (M-1, 1505070, 4)):
        start = process_time()
        d, values = projected(counts.tolist(), length, step, places+(first-1, first))
        assert values == [0]*7+[value]
        if step > 1:
            assert first == 6*7**7-d < r-counts[0]
        print("Step, reduced D, residues, CPU", step, d, values, process_time()-start)


def exclude(live, report=False):
    for i, p in WITNESSES:
        s = FIRST+6*i
        assert live[i] and fmpz(p).is_prime()
        assert (1+29*s*s*pow(2, M, p)) % p == 0
        assert p % 5 == 1 and pow(3, (p-1)//5, p) != 1
        assert pow(2, (p-1)//5, p) == pow(29, (p-1)//5, p) == 1
        if report:
            seed = 3*pow(s, OLD_N+10, p) % p
            projected_state = pow(seed, pow(2, M-1, p-1), p)
            result = pow(projected_state, 29*s*s, p)
            assert result != p-1
            print("Index, divisor, final state and readout mod divisor", i, p,
                  projected_state, result)
        live[i] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def mask():
    return exclude(prior_mask())


def target():
    live = prior_mask()
    assert len(live) == 1 << 26 and live.count(1) == OLD_N
    assert (FIRST+6*((1 << 26)-1)+1).bit_length() == 29
    assert 29*OLD_N < M
    length = OLD_N+10
    assert length % 2 == 0 and length < 1 << 24
    print("Live and hash before witnesses", OLD_N, sha256(live).hexdigest())
    print("Length, assumed dense bytes, coefficient bound bits", length,
          (length-4)*(M+5)//8, 2*(M+5)+26)
    bound = OLD_N*(M+28)
    d = OLD_N//3-2
    height_twice = (d+2)*(M+5)
    assert 3*height_twice+2 < bound and height_twice < 2**51
    print("Degree cutoff, blocks, minimum single-write years",
          d, M//52, (d+2)*(M+4)*(M//52)/8/320e9/31536000)
    at_scale(live)
    exclude(live, report=True)
    print("After witnesses, survivors and hash", N, MASK_HASH)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_steps(67, [0, 1, 3, 7])
    check_steps(127, list(range(12)))
    check_steps(395, [9, 46, 83, 34345, 54, 69])
    gate = [54, 69, 353, 483, 770, 851, 910, 1120, 1164, 1253, 1844, 1971,
            41165473, 10036025, 35589779, 61720044, 29319318, 25196236, 64135965, 62672692]
    benchmark(395, gate)
    benchmark(511, list(range(64)))
    projection_checks()
    collision()
    target()
    print("CPU", process_time()-start)
