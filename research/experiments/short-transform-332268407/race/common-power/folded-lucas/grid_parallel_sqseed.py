"""Reduced and symbolic checks for producing a short ternary Lucas witness."""
from collections import Counter
from math import gcd, isqrt, lcm
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_sqchain import EDGE, EXPONENT, TOTAL, seed, trace


SMOOTH = lcm(*range(1, 65))


def threshold(a, f):
    """Minimize s under the two sufficient base-three exponent bounds."""
    width = f + 3
    if a < 2*width + 1:
        raise ValueError("Insufficient exponent for the short-order bound")
    best = (a + 1, 0)
    for k in range(1, a//width + 1):
        first = (a + 2 + width*(k + 1))//2
        if first > best[0]:
            break
        second = ((k + 2)*a + (k + 1)*width)//(2*k + 3) + 1
        best = min(best, (max(first, second), k))
    s, k = best
    assert s <= a and k > 0
    assert 2*s - a >= 1 + (k + 1)*width
    assert (2*s - a - width)*(k + 1) > a - s
    return s, k


def log2(x):
    return arb(x).log()/arb(2).log()


def bounds():
    a = EXPONENT
    s, k = threshold(a, 25)
    assert (s, k) == (54_545_497, 1_395)
    minimum = TOTAL - EDGE**2 - 1
    assert minimum == 3_328_321
    assert (TOTAL*pow(3, 2*a, 5) - 1) % 5 == 0
    first = 2*s - a - 1 - 28*(k + 1)
    second = (2*s - a - 28)*(k + 1) - (a - s)
    print("s, k, triplings and margins", s, k, s - 1, first, second)
    lower = 2*a*log2(3) + log2(minimum)
    x_cost = (a - 1)*log2(3)
    h_cost = (2*a - 1)*log2(3)
    generate = lower - s*log2(3) - 1
    check = 2*(s - 1)
    assert 172_843_176 < x_cost < 172_843_177
    assert 345_686_355 < h_cost < 345_686_356
    assert 259_233_810 < generate < 259_233_811
    print("Degree lower bounds, X, H, generic seed and verification",
          x_cost, h_cost, generate, check)
    height = (lower - log2(25))/6
    width = (height - 64)/log2(EDGE + 3**12*arb(6).sqrt())
    assert 57_614_395 < height < 57_614_396
    assert 2_703_371 < width < 2_703_372
    print("Terminal log2 height and Laurent width lower bounds", height, width)
    return k


def tripling(t, n):
    return t*(t*t - 3) % n


def verify(t, n, s):
    for _ in range(s - 1):
        t = tripling(t, n)
    return t == n - 1


def proper_divisors(n):
    values = [1]
    for p, e in fmpz(n).factor():
        values += [d*int(p)**i for d in values for i in range(1, e + 1)]
    assert values[-1] == n
    return values[1:-1]


def strip_recurrence(k):
    """Check the small residue in the proof through the target lift count."""
    factor = 4*(isqrt(TOTAL) + 1)
    for j in (-EDGE, -2*3**12, 0, 2, 54, EDGE):
        top = TOTAL - j*j
        for sign in (-1, 1):
            # Compute P_i at the small argument d = -2 sign j.
            d = -2*sign*j
            previous, current = 0, 1
            bound = 1
            for i in range(1, k + 1):
                previous, current = current, d*current + top*previous
                bound *= factor
                if j or i % 2 == 0:
                    assert 0 < abs(current) <= bound
                else:
                    assert current == 0
    # The coefficient of d in P_i(d,T) for j = 0.
    before, value = 0, 1
    before_derivative, derivative = 0, 0
    for i in range(1, k + 1):
        before_derivative, derivative = derivative, value + TOTAL*before_derivative
        before, value = value, TOTAL*before
        if i % 2:
            assert derivative == ((i + 1)//2)*TOTAL**((i - 1)//2)


def trial_seeds(n, j, y, f, assigned):
    inverse = pow(y, -1, n)
    b = (f - 1)//2
    root = (j + inverse)*pow(3, -b, n) % n
    assert root*root % n == 6
    z = (1 + j*y)**2
    return {
        "assigned": assigned,
        "special": -2*pow(3, -1, n) % n,
        "root": root,
        "offset": (2 + inverse) % n,
        "torus1": 2*(1 - 3*y*y)*pow(1 + 3*y*y, -1, n) % n,
        "torus2": 2*(z - 2)*pow(z + 2, -1, n) % n,
    }


def prime_checks(n, s, formulas, depths):
    h = n + 1
    e = 0
    while h % 3 == 0:
        e += 1
        h //= 3
    assert e >= s
    d = gcd(h, SMOOTH)
    accepted = []
    for name, t in formulas.items():
        assert not verify(t, n, s)
        u = trace(t, d, n)
        for step in range(1, e + 1):
            if step >= s and u == n - 1:
                accepted.append(name)
                break
            u = tripling(u, n)
    # The fixed torus element must be a cube. Count how many indices
    # (n+1)/3^r yield trace 2, stopping at the entire 3-part if necessary.
    index = (n + 1)//3
    depth = 0
    while depth < e and trace(formulas["special"], index, n) == 2:
        depth += 1
        index //= 3
    assert depth >= 1
    depths[depth] += 1
    return accepted, h


def reduced():
    cases = primes = factored = proper = nonzero = 0
    depths, extended = Counter(), Counter()
    successes = []
    for f in range(1, 14, 2):
        total = 2*3**f
        edge = isqrt(total)//2*2
        w = f + 3
        exponents = list(range(2*w + 1, 2*w + 9))
        if f <= 11:
            exponents.append(4*w + 3)
        if f <= 7:
            exponents.append(10*w + 3)
        for a in exponents:
            y = 3**a
            s, k = threshold(a, f)
            brute = min((t, i) for t in range(a//2 + 1, a + 1)
                        for i in range(1, a//w + 1)
                        if 2*t - a >= 1 + w*(i + 1)
                        and (2*t - a - w)*(i + 1) > a - t)
            assert (s, k) == brute
            for j in range(-edge, edge + 1, 2):
                n = total*y*y - (1 + y*j)**2
                prime = bool(fmpz(n).is_prime())
                cases += 1
                primes += prime
                num, den = seed(n)
                assigned = int(num)*pow(int(den), -1, n) % n
                generated = trace(assigned, (n + 1)//3**s, n)
                assert verify(generated, n, s) == prime
                if n.bit_length() <= 76:
                    divisors = proper_divisors(n)
                    assert all(d % 3**s not in (1, 3**s - 1) for d in divisors)
                    factored += 1
                    proper += len(divisors)
                if not prime:
                    continue
                nonzero += j != 0
                formulas = trial_seeds(n, j, y, f, assigned)
                accepted, h = prime_checks(n, s, formulas, depths)
                if accepted:
                    assert j == 0 and h == 2
                    extended.update(accepted)
                    successes.append(n)
    assert (cases, primes, nonzero, factored, proper) == (22_426, 799, 796, 210, 2_354)
    assert len(successes) == 3 and sum(extended.values()) == 16
    print("Labels, primes, primes off center, complete factorizations, proper divisors",
          cases, primes, nonzero, factored, proper)
    print("Depths of the fixed torus seed", sorted(depths.items()))
    print("Extended hits and prime labels", extended, successes)


def small_groups():
    """Enumerate every trace, including the split torus and its endpoints."""
    for n in (269, 4_373, 27_917):
        assert fmpz(n).is_prime()
        qualifying = [t for t in range(n) if trace(t, (n + 1)//3, n) == n - 1]
        accepting = {t for t in range(n) if verify(t, n, 2)}
        assert len(qualifying) == (n + 1)//3 and len(accepting) == 3
        counts = Counter(trace(t, (n + 1)//9, n) for t in qualifying)
        assert set(counts) == accepting and set(counts.values()) == {(n + 1)//9}
        print("Prime, input count, outputs, fiber size",
              n, len(qualifying), len(accepting), (n + 1)//9)


def boundary():
    n = 2*3**35 - (1 - 90*3**12)**2
    assert n == 1_164_941*83_931_642_073
    t = 5_087_595_929_464_526
    assert verify(t, n, 6)
    assert not verify(t, n, 12)
    print("Composite passing at a/2 outside the bound", n, t)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    steps = bounds()
    strip_recurrence(steps)
    small_groups()
    boundary()
    reduced()
    print("CPU seconds", round(process_time() - start, 3))
