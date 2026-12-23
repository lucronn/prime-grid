"""A Fourier bound on joint predictions of the two-round grid reply."""
from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, lcm, log

import numpy as np
from flint import arb, ctx, fmpz

from grid_order_new_theta36_axisrounds import K_BITS, P, Q, SIZE, TWO, Z, decode, pack
from grid_order_new_theta36_screenyield import prove
from grid_strip_holdout import small_primes


LEVEL = 61_000_000
LENGTH = K_BITS-96_805_547-1
EXACT = "0.5331743"
ROUNDING = 201


def controls(t, budget):
    """Uniform dyadic sum bound including the off-frequency geometric tails."""
    assert 512 < t < LEVEL and LENGTH == 124_438_372
    assert 2*LEVEL < 2**27 and 1+2*LEVEL*TWO.log() < TWO**27
    assert 2*LEVEL+1+4*arb(LEVEL)/t-LENGTH+27 < -t
    assert budget+112-t <= -90
    ln_cut = t*TWO.log()
    main = arb.const_euler().exp()*t*(1+arb("0.2")/ln_cut**2)/LEVEL
    return main, TWO**(budget+112-t)


def bounds():
    assert 2*SIZE < 2**23
    assert 2+332_192_837*TWO.log() < TWO**28
    for t, budget in ((513, 23+256), (1728, 46+23*64),
                      (7680, 23+29*256), (21504, 23+29*731)):
        main, error = controls(t, budget)
        one = main+error
        many = 731*main+error
        conditional = sum(comb(23, k) for k in range(4))*main+error
        conditional /= arb(EXACT)
        assert many < arb("0.459")
        print("Sieve cutoff bits, log2 norm cap, one, 731, conditional radius three",
              t, budget, one.str(13), many.str(13), conditional.min(arb(1)).str(13))
        if t == 1728:
            assert conditional < arb("0.19381") and one < arb("0.00005046")
    main, error = controls(302_080, 46+23*65*ROUNDING)
    coupling = 23*(-arb(ROUNDING)/8).exp()
    assert main+error+coupling < arb("0.008821")
    print("Hard rounding, coupling charge and one-guess upper",
          coupling.str(12), (main+error+coupling).str(13))


def small_sieve():
    """Exact Selberg identity and a direct check at all frequencies of a small interval."""
    z, cutoff, size = 64, 4, 8192
    primes = [p for p in small_primes(z) if p > cutoff]
    support = {1: (1, 1)}
    for p in primes:
        for d, (mu, phi) in list(support.items()):
            if p*d <= z:
                support[p*d] = -mu, phi*(p-1)
    def total(d):
        return sum(Fraction(1, phi) for k, (_, phi) in support.items()
                   if k*d <= z and gcd(d, k) == 1)
    denominator = total(1)
    weights = {d: Fraction(mu*d, phi)*total(d)/denominator for d, (mu, phi) in support.items()}
    assert weights[1] == 1 and all(abs(w) <= 1 for w in weights.values())
    # Group the square by its lcm, then by the exact denominator of each character.
    grouped = Counter()
    for d, a in weights.items():
        for e, b in weights.items():
            modulus = lcm(d, e)
            grouped[modulus] += a*b/modulus
    spectrum = Counter()
    for modulus, weight in grouped.items():
        for divisor in range(1, isqrt(modulus)+1):
            if modulus % divisor == 0:
                spectrum[divisor] += weight
                if divisor*divisor != modulus:
                    spectrum[modulus//divisor] += weight
    assert spectrum.pop(1) == 1/denominator
    for v, coeff in spectrum.items():
        factors = sum(v % p == 0 for p in primes)
        assert v > cutoff and abs(coeff) <= 3**factors*(1+2*log(z))**3/v

    q = 257
    n0, step = 1+12*q+24*q*size, 24*q
    labels = n0+step*np.arange(size, dtype=np.int64)
    prime = np.array([int(fmpz(int(n)).is_prime()) for n in labels])
    square = sum(float(w)*(labels % d == 0) for d, w in weights.items())**2
    assert np.all(square >= prime)
    # Rebuild from the reduced characters using the squarefree Ramanujan sum.
    restored = np.full(size, float(1/denominator))
    for v, coeff in spectrum.items():
        row = np.ones(size, dtype=np.int64)
        for p in primes:
            if v % p == 0:
                row *= np.where(labels % p == 0, p-1, -1)
        restored += float(coeff)*row
    difference = np.max(np.abs(restored-square))
    assert difference < 1e-11
    g = np.fft.fft(square-float(1/denominator))/size
    target = float(1/denominator)
    for modulus in (5, 13, 79, 521):
        flags = (labels % modulus < modulus//2).astype(float)
        mass = np.abs(np.fft.fft(flags)/size).sum()
        assert (prime*flags).mean() <= target*flags.mean()+np.abs(g).max()*mass+1e-14
    print("Selberg support, nonzero-denominator groups, labels, primes, max reconstruction error",
          len(weights), len(spectrum), size, int(prime.sum()), difference)


def modular(starts, indices, certified):
    """Feed two adaptive joint modular comparisons to an optimal one-slot decoder."""
    a, b, c, d = starts[np.arange(4)[:, None], indices]
    first = (a*b+c*d) % 79 < 17
    second = (a+b*c+d) % np.where(first, 83, 89) < 30
    replies = 2*first+second
    for modulus, length in ((79, 17), (83, 30), (89, 30)):
        closed = np.arange(modulus) < length
        for flags in (closed, ~closed):
            norm = np.abs(np.fft.fft(flags)/modulus).sum()
            assert norm <= 2+log(modulus)
    counts = []
    for reply in range(4):
        selected = replies == reply
        counts.append(max(int(certified[row, indices[row, selected]].sum(axis=0).max())
                          for row in range(4)))
    print("Best certificates per joint modular reply, total", counts, sum(counts))


def reduced():
    """All four-row draws at fixed legal residues. Fit directly on the full population."""
    q, k, wheel, stride, width = 32_749, 80, 5, 180, 12
    assert fmpz(q).is_prime()
    starts = np.array([[a for a in range(k, 2*k) if a % wheel == residue]
                       for residue in range(wheel) if (1+12*q+24*q*residue) % wheel])
    assert starts.shape == (4, 16) and 2*k <= stride < 3*k and stride % wheel == 0
    marks = np.zeros((4, 16, width), dtype=np.uint32)
    certified = np.zeros_like(marks, dtype=bool)
    for i, x, j in np.ndindex(marks.shape):
        n = 1+12*q+24*q*(int(starts[i, x])+j*stride)
        assert n < q**3 and n % wheel
        prime = bool(fmpz(n).is_prime())
        certified[i, x, j] = prove(n, [q], 0, 2)
        assert certified[i, x, j] == (prime and pow(2, (n-1)//q, n) != 1)
        for y in range(1, isqrt(n//12)+1, 2):
            r = n-12*y*y
            if isqrt(r)**2 == r:
                marks[i, x, j] ^= 1
        assert not prime or marks[i, x, j]
    tags = np.array([pack(Z.pow_mod(i, P*Q)) for i in range(2*width)],
                    dtype=np.uint32).reshape(2, width)
    inverse = {int(tag): slot for slot, tag in enumerate(tags.flat)}
    assert all(decode(tag, 2*width) == slot for slot, tag in enumerate(map(int, tags.flat)))
    row_words = np.bitwise_xor.reduce(marks*np.tile(tags, (2, 1))[:, None, :], axis=2)
    row_parities = np.bitwise_xor.reduce(marks, axis=2)
    indices = np.indices((16,)*4).reshape(4, -1)
    first = row_parities[0, indices[0]] ^ row_parities[1, indices[1]]
    chosen = 2*(1-first)
    a = row_words[chosen, indices[chosen, np.arange(first.size)]]
    b = row_words[chosen+1, indices[chosen+1, np.arange(first.size)]]
    answer = (first << 22) | (a ^ b)

    def wins(proposed):
        result = np.zeros(first.size, dtype=bool)
        for trial, response in enumerate(proposed):
            slot = inverse.get(int(response) % (1 << 22))
            if slot is None:
                continue
            row, col = divmod(slot, width)
            row += 2*(1-(int(response) >> 22))
            result[trial] = certified[row, indices[row, trial], col]
        return result

    exact = wins(answer)
    print("Four-row draws and exact certificates", first.size, int(exact.sum()))
    modular(starts, indices, certified)
    distances = np.abs(np.fft.fftfreq(16)*16)
    for radius in (1, 3, 6, 12, 64):
        # Fejer smoothing per row. Compute each bit in turn to limit live memory.
        factors = np.maximum(0, 1-distances/radius)
        kernel = np.fft.ifft(factors).real
        assert kernel.min() >= -1e-14 and abs(kernel.sum()-1) < 1e-14
        window = np.prod(factors[indices], axis=0).reshape((16,)*4)
        predicted = np.zeros_like(first)
        randomized = np.ones(first.size)
        errors = np.zeros(first.size, dtype=np.int32)
        for bit in range(23):
            truth = (answer >> bit) & 1
            score = np.fft.ifftn(np.fft.fftn(truth.reshape((16,)*4))*window).real.ravel()
            assert score.min() > -1e-12 and score.max() < 1+1e-12
            rounded = (score > 0.5+1e-12).astype(np.uint32)
            predicted |= rounded << bit
            errors += rounded != truth
            randomized *= np.where(truth, score, 1-score)
        assert np.array_equal(errors == 0, predicted == answer)
        print("Radius, modes per row, exact agreements, rounded certificates, radius-three on wins,"
              " expected randomized agreements", radius, int((factors > 0).sum()),
              int((errors == 0).sum()), int(wins(predicted).sum()), int(((errors <= 3) & exact).sum()),
              round(float(randomized.sum()), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    bounds()
    small_sieve()
    reduced()
