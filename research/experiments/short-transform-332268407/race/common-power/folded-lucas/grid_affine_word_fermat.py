"""Screen and check a two-channel negacyclic square for generalized Fermat labels."""
from math import ceil, exp, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_word_search import FIELD, SCREEN, T, base_parts
from grid_strip_holdout import small_primes


MINIMUM = 833_544_816_389
AUXILIARY = 2_013_265_921
LIMIT = 196
CAPS = (10, 27)  # Tenths of the main modulus.


def squarefree(k):
    return all(k % (p*p) for p in range(2, isqrt(k)+1))


def interval(u, v, cap):
    """Integer b bounds for B=uv b^2 with B even. The last bound can be empty."""
    k = u*v
    first = isqrt((MINIMUM-1)//k)+1
    first += k*first % 2
    last = isqrt(4*((cap*FIELD-1)//(10*T))//(k*(u+v)))
    while last >= first:
        low, high = (u*last+1)//2+3, (v*last+1)//2+3
        if 10*T*(v*low**2+u*high**2) < cap*FIELD:
            break
        last -= 1
    return first, last-k*last % 2, 1 if k % 2 == 0 else 2


def powers(k, last):
    """For odd prime d, k b^2 = (k j^2)^d iff b = k^((d-1)/2) j^d."""
    for d in small_primes(44):
        if d == 2:
            continue
        scale = k**((d-1)//2)
        j = 1
        while scale*j**d <= last:
            yield scale*j**d
            j += 1


def prime_list(bits):
    return np.fromiter((p for p in range(2*T+1, 1 << bits, 2*T) if fmpz(p).is_prime()),
                       dtype=np.int64)


def eligible(primes, k):
    """The b equation has roots iff (k/p) = (-1)^((p-1)/(2t))."""
    mask = (primes-1) % (4*T) == 0
    for q in base_parts(k):
        if q == 2:
            continue
        negative = np.array([pow(a, (q-1)//2, q) == q-1 for a in range(q)])
        mask ^= negative[primes % q]
    return primes[mask]


def sieve(bases, k, primes):
    keep = np.ones(len(bases), dtype=bool)
    for p in primes.tolist():
        assert p < SCREEN and pow(k, (p-1)//2, p) == pow(-1, (p-1)//(2*T), p)
        target = p-pow(k, -T, p)
        value = bases.astype(np.uint64)
        for _ in range(24):
            value *= value
            value %= p
        hit = value == target
        if hit.any():
            b = int(bases[hit.argmax()])
            assert pow(k*b*b, T, p) == p-1
        keep &= ~hit
    return keep


def witnesses(k, bases, t):
    """Find a quadratic nonresidue candidate using only the small base residues."""
    output = np.zeros(len(bases), dtype=np.int64)
    for a in small_primes(251):
        if a == 2 or k % a == 0:
            continue
        pending = np.flatnonzero(output == 0)
        if not len(pending):
            break
        valid = np.array([pow(1+pow(k*i*i, t, a), (a-1)//2, a) == a-1
                          for i in range(a)])
        output[pending[valid[bases[pending] % a]]] = a
    assert np.all(output)
    return output


def blocks(primes, balanced, cap):
    """One streamed block per squarefree k. No expanded candidate is needed."""
    for k in range(1, LIMIT+1):
        if not squarefree(k):
            continue
        v = max(i for i in range(1, isqrt(k)+1) if k % i == 0) if balanced else 1
        u = k//v
        first, last, step = interval(u, v, cap)
        if last < first:
            continue
        bases = np.arange(first, last+1, step, dtype=np.int64)
        algebraic = np.zeros(len(bases), dtype=bool)
        for b in powers(k, last):
            if b >= first and (b-first) % step == 0:
                algebraic[(b-first)//step] = True
        split = eligible(primes, k)
        keep = sieve(bases, k, split[split < SCREEN])
        yield u, v, bases, algebraic, keep, split


def screened_blocks(balanced=False, adaptive=False):
    """Yield u,v, an array of b, and the aligned Euler witnesses a."""
    for u, v, bases, excluded, keep, _ in blocks(prime_list(32), balanced, 27 if adaptive else 10):
        survivors = bases[keep & ~excluded]
        yield u, v, survivors, witnesses(u*v, survivors, T)


def dimensions():
    log_target = 100_000_000*arb(10).log()
    threshold = (log_target/T).exp()
    assert MINIMUM-1 < threshold < MINIMUM
    assert (T-1)*arb(MINIMUM-1).log()+arb(MINIMUM).log() < log_target
    assert 27*4*FIELD < 10*T*MINIMUM*29 and LIMIT == 28**2//4
    assert 27*4*FIELD < 10*T*2*(1 << 44)
    assert MINIMUM > 27*175_700**2 and 175_700**5 > 2**87
    assert 27*4*FIELD < 10*T*(1 << 46)
    assert fmpz(FIELD).is_prime() and fmpz(AUXILIARY).is_prime()
    for p, generator in ((FIELD, 7), (AUXILIARY, 31)):
        assert (p-1) % (2*T) == 0 and pow(generator, (p-1)//2, p) == p-1
    assert 2*T/27**2 > 33_000*log(2)
    print("Minimum B threshold, squarefree kernel limit", threshold.str(22), LIMIT)


def census():
    primes = prime_list(44)
    assert len(primes) == 71_571
    modes = {(balanced, cap): np.zeros(7) for balanced in (False, True) for cap in CAPS}
    upper = 0.
    largest_witness = 0
    for u, v, bases, excluded, keep, split in blocks(primes, True, 27):
        k = u*v
        usable = keep & ~excluded
        survivors = bases[usable]
        largest_witness = max(largest_witness, int(witnesses(k, survivors, T).max()))
        for b in survivors[::8192].tolist():
            assert all(pow(k*b*b, T, p) != p-1 for p in primes[primes < SCREEN].tolist())
        tail = split[split > SCREEN]
        correction = float(np.prod(1-2*T/tail))
        constant = exp(0.5772156649015329)*44*log(2)*correction
        upper = max(upper, constant/(100_000_000*log(10)))
        rates = constant/(T*(log(k)+2*np.log(survivors.astype(float))))
        no_hit = np.log1p(-rates)
        for (balanced, cap), stats in modes.items():
            a, c = (u, v) if balanced else (k, 1)
            first, last, step = interval(a, c, cap)
            if first > last:
                continue
            size = (last-first)//step+1
            assert bases[0] == first and bases[size-1] == last
            count = int(survivors.searchsorted(last, side="right"))
            stats += (1, size, excluded[:size].sum(), keep[:size].sum(), count,
                      rates[:count].sum(), no_hit[:count].sum())
            if not balanced and cap == 10:
                print("Direct k, range, step, raw, survivors", k, first, last, step, size, count)
    assert largest_witness == 79
    print("Largest initial witness", largest_witness)
    print("Balanced, cap, kernels, raw, powers, pass sieve, final, expected, independent chance")
    for mode, stats in modes.items():
        print(*mode, *map(int, stats[:5]), round(stats[5], 9), round(1-exp(stats[6]), 9))
    assert int(modes[False, 10][4]) == 1_212_286 and int(modes[True, 27][4]) == 4_600_717
    # The exponent B^(t-1) needs at least this many binary squares.
    squares = 332_192_763
    assert 100_000_000*arb(10).log()/arb(2).log()-44 > squares+1
    butterflies = 4*(T//2)*23
    budget = 320*10**9*365*86_400
    write_time = squares*(2*T)*4/budget
    tests = ceil(log(0.5)/log1p(-upper))
    print("Model rate upper, necessary trials, state-write device-years, trials per device-year",
          upper, tests, round(tests*write_time, 2), int(1/write_time))
    print("Butterflies per square, butterflies per second for one year",
          butterflies, tests*squares*butterflies/(365*86_400))


def field_square(low, high, u, v, p, generator):
    """Direct evaluation and interpolation at all roots on reduced grids."""
    t = len(low)
    w = pow(generator, (p-1)//(2*t), p)
    assert pow(w, t, p) == p-1
    roots = [pow(w, 2*i+1, p) for i in range(t)]

    def evaluate(poly, x):
        return sum(a*pow(x, i, p) for i, a in enumerate(poly)) % p

    def interpolate(values):
        return [sum(a*pow(x, -i, p) for x, a in zip(roots, values))*pow(t, -1, p) % p
                for i in range(t)]

    even, odd = [], []
    for x in roots:
        a, c = evaluate(low, x), evaluate(high, x)
        even.append((v*a*a+u*x*c*c) % p)
        odd.append(2*a*c % p)
    return interpolate(even), interpolate(odd)


def reduced_square(u, v, b, low, high, multiplier):
    """Use parity or a second modulus, remove v and perform five carry passes."""
    t = len(low)
    a, c = u*b, v*b
    n = (a*c)**t+1

    def value(even, odd):
        return sum((x+a*y)*(a*c)**i for i, (x, y) in enumerate(zip(even, odd))) % n

    energy = v*sum(x*x for x in low)+u*sum(x*x for x in high)
    assert 10*energy < 27*FIELD
    even, odd = field_square(low, high, u, v, FIELD, 7)
    if energy < FIELD:
        for i in range(t):
            digits, weight = (low, v) if i % 2 == 0 else (high, u)
            parity = weight*(digits[i//2]+digits[(i+t)//2]) % 2
            even[i] -= FIELD*((even[i]-parity) % 2)
            odd[i] -= FIELD*(odd[i] % 2)
    else:
        second = field_square(low, high, u, v, AUXILIARY, 31)
        inverse = pow(FIELD, -1, AUXILIARY)
        for first, other in zip((even, odd), second):
            for i in range(t):
                offset = (other[i]-first[i])*inverse % AUXILIARY
                if offset > AUXILIARY//2:
                    offset -= AUXILIARY
                first[i] += FIELD*offset
    assert max(map(abs, even+odd)) <= energy
    # Independent signed convolution before any carry or denominator removal.
    reference_even, reference_odd = [0]*t, [0]*t
    for i in range(t):
        for j in range(t):
            index = i+j
            sign = 1 if index < t else -1
            reference_even[index % t] += sign*v*low[i]*low[j]
            reference_odd[index % t] += sign*2*low[i]*high[j]
            shifted = index+1
            reference_even[shifted % t] += (1 if shifted < t else -1)*u*high[i]*high[j]
    assert even == reference_even and odd == reference_odd
    for i in range(t):
        even[i], remainder = divmod(even[i], v)
        odd[i-1] += (b if i else -b)*remainder
    target = value(low, high)**2*multiplier % n
    assert multiplier*value(even, odd) % n == target
    even = [multiplier*x for x in even]
    odd = [multiplier*x for x in odd]
    for _ in range(5):
        new_even, new_odd = [0]*t, [0]*t
        for i in range(t):
            q, r = divmod(even[i]+a//2, a)
            new_even[i] += r-a//2
            new_odd[i] += q
            q, r = divmod(odd[i]+c//2, c)
            new_odd[i] += r-c//2
            new_even[(i+1) % t] += q if i+1 < t else -q
        even, odd = new_even, new_odd
    assert max(map(abs, even)) <= (a+1)//2+3
    assert max(map(abs, odd)) <= (c+1)//2+3
    assert value(even, odd) == target
    return energy >= FIELD


def controls():
    t = 8
    checks = fallback = 0
    for u, v in ((1, 1), (2, 1), (3, 2), (5, 3), (7, 3), (13, 11)):
        for level in (9, 26):
            b = isqrt(4*level*FIELD//(10*t*u*v*(u+v)))-10
            for seed in range(4):
                low = [(-1)**(i*seed)*((u*b)//2-i*seed) for i in range(t)]
                high = [(-1)**(i+seed)*((v*b)//2-i) for i in range(t)]
                fallback += reduced_square(u, v, b, low, high, (1 << 21)-1)
                checks += 1
    assert 2*fallback == checks
    print("Two-channel squares, auxiliary path", checks, fallback)

    t = 4
    tests = primes = singles = 0
    for k in (1, 2, 3, 5, 6, 7, 10, 15, 21):
        bases = np.array([b for b in range(2, 21) if k*b % 2 == 0])
        for b, a in zip(bases.tolist(), witnesses(k, bases, t).tolist(), strict=True):
            base = k*b*b
            n = base**t+1
            z = pow(a, base**(t-1), n)
            prime = bool(fmpz(n).is_prime())
            tests += 1
            if pow(z, base//2, n) != n-1:
                assert not prime
                continue
            parts = base_parts(base)
            assert prod(parts.values()) == base
            missing = [p for p in parts if gcd(pow(z, base//p, n)-1, n) != 1]
            singles += not missing
            complete = all(any(pow(w, n-1, n) == 1 and gcd(pow(w, (n-1)//p, n)-1, n) == 1
                               for w in range(2, 128)) for p in missing)
            assert complete == prime
            primes += prime
    assert (tests, primes, singles) == (117, 28, 20)
    print("Reduced labels, primes, first witness sufficient", tests, primes, singles)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    dimensions()
    controls()
    census()
    print("CPU seconds", round(process_time()-start, 3))
