"""Prime-selection bounds for split row starts, with an exhaustive small predictor."""
from collections import defaultdict
from fractions import Fraction
from math import factorial, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_order_new_theta36_axisjump import N, RAW_BITS, W, Y
from grid_order_new_theta36_screenyield import linked
from grid_select_fourier import reduced_grid
from grid_strip_holdout import small_primes

TWO = arb(2)
HALF = 110_621_800
SLOTS = 65_536*(64+40)
MASK_ORDER = 64
MASK_BITS = 28*MASK_ORDER


def sieve_level(t):
    s = (HALF-2*MASK_BITS-t-8)*t//(2*t+4)
    assert 64 <= t < s and (2*s+2*MASK_BITS+t+8)*t+4*s <= HALF*t
    a = TWO**(arb(2)/t)
    # Constants of the two geometric series after extracting 2^(-t).
    first = 16*arb.pi()*a/(1-a/2)
    second = arb(1)/(64*(2*a-1))
    assert first+second < 128
    main = arb.const_euler().exp()*t*(1+arb("0.2")/(t*TWO.log())**2)
    return s, main*(1+TWO**-492)/s


def bounds():
    wheel = arb(W)/prod(p-1 for p in small_primes(19))
    ratio = arb("33.53087395218")/wheel
    assert ratio.log() < arb("1.747")
    assert Y < 2**28 and 1/ratio-TWO**-1000 > arb("0.174")
    assert RAW_BITS >= 2*HALF+1 and SLOTS < 2**23
    partial = TWO**(17+HALF-RAW_BITS)/arb("0.174")
    assert partial < TWO**-110_622_076
    remainder = ratio.log()**MASK_ORDER/factorial(MASK_ORDER)
    remainder += TWO**(MASK_BITS-RAW_BITS+1)
    assert SLOTS*remainder/arb("0.174") < TWO**-210
    assert 216_697*2/(TWO**511-1) < TWO**-492
    print("Screen mean excess per raw row below", remainder.str(10))
    for exchanged in (0, 128, 256, 4096, 32768, 42_000, 2_190_000, 27_000_000):
        t = 64+exchanged//2
        s, main = sieve_level(t)
        assert 128*SLOTS/arb("0.174") < TWO**33
        assert TWO**(33+exchanged//2-t)+TWO**-210 < TWO**-30
        upper = [(g+TWO**-30)*main+partial for g in (1, 14, 731)]
        if exchanged <= 42_000:
            assert upper[2] < arb("0.5")
        if exchanged <= 2_190_000:
            assert upper[1] < arb("0.5")
        assert upper[0] < arb("0.5")
        print("Bits, t, s, success upper (1, 14, 731)", exchanged, t, s,
              *(x.min(arb(1)).str(12) for x in upper))


def generator_bounds():
    assert 2*HALF < 221_243_944
    assert N-216_697*511+1 < 2**28
    assert 2*(1-TWO**-48)/((N+1)*TWO.log()) > TWO**-27
    for bits in (128, 4096, 32_768, 27_000_000, 47_700_000):
        t = bits//2+80
        s, rate = sieve_level(t)
        assert s < 93_159_591 and 7-t+(65+28+bits)/2 < -26
        distance = 1-TWO**-37-(1+TWO**-26)*rate
        assert distance > arb("0.02")
        print("Generator state bits, t, s, TV lower", bits, t, s, distance.str(13))


def generate():
    """Compress an exact survivor table to a mixture indexed by one residue."""
    labels, _, primes = reduced_grid()
    keep = np.ones(len(labels), dtype=bool)
    for p in small_primes(128):
        keep &= labels % p != 0
    assert np.all(keep | ~primes) and int(keep.sum()) == 3986
    x = np.arange(128)
    target = keep.reshape(128, 128)/keep.sum()
    prime = primes.reshape(target.shape)
    for modulus in (1, 3, 15, 32, 64, 105, 128):
        groups = x % modulus
        joint = np.zeros_like(target)
        for group in range(modulus):
            columns = groups == group
            partial = target[:, columns]
            if partial.sum():
                joint[:, columns] = np.outer(partial.sum(axis=1), partial.sum(axis=0))/partial.sum()
        assert np.allclose(joint.sum(axis=1), target.sum(axis=1))
        assert np.allclose(joint.sum(axis=0), target.sum(axis=0))
        tv = abs(joint-target).sum()/2
        mass = joint[prime].sum()
        if modulus == 128:
            assert tv < 1e-12 and abs(mass-primes.sum()/keep.sum()) < 1e-12
        print("Survivors, residue modulus, TV, prime probability", keep.sum(), modulus, tv, mass)


def spectral_check(labels):
    """Expand the square into exact rational Ramanujan coefficients."""
    threshold, level = 7, 200
    support = {1: ()}
    for p in small_primes(level):
        if p <= threshold:
            continue
        for d, primes in list(support.items()):
            if d*p <= level:
                support[d*p] = primes+(p,)
    denominator = sum(Fraction(1, prod(p-1 for p in ps)) for ps in support.values())
    spectrum = defaultdict(Fraction)
    for left in support.values():
        for right in support.values():
            terms = {1: Fraction(1)}
            for p in set(left) | set(right):
                if p in left and p in right:
                    twinned = {p*d: c*Fraction(p-2, (p-1)**2) for d, c in terms.items()}
                    terms = {d: c/(p-1) for d, c in terms.items()}
                    terms.update(twinned)
                else:
                    terms = {d*p: -c/(p-1) for d, c in terms.items()}
            for d, c in terms.items():
                spectrum[d] += c/denominator**2
    assert spectrum.pop(1) == 1/denominator
    primes = list(small_primes(level))

    def ramanujan(p):
        return np.where(labels % p == 0, p-1, -1)

    wave = np.zeros(labels.shape)
    for ps in support.values():
        wave += prod(-ramanujan(p)/(p-1) for p in ps)
    wave /= float(denominator)
    centered = np.zeros(labels.shape)
    for v, coefficient in spectrum.items():
        ps = [p for p in primes if v % p == 0]
        assert prod(ps) == v and min(ps) > threshold
        assert abs(coefficient)*v*denominator <= 4**len(ps)
        centered += float(coefficient)*prod(ramanujan(p) for p in ps)
    screen = (labels % 5 != 0) & (labels % 7 != 0)
    error = np.max(np.abs(screen*(wave**2 - 1/float(denominator)-centered)))
    assert error < 1e-12
    print("Support, denominator groups, reconstruction error", len(support), len(spectrum), error)


def fit(flags):
    """Globally best one-bit split of sixteen suffix values, up to swapping the bit."""
    assert flags.shape == (128, 16, 8)
    packed = (flags*(1 << np.arange(16))[None,:,None]).sum(axis=1).astype(np.uint16)
    # Each possible message can make its own optimal choice of column at each high value.
    scores = np.empty(1 << 15, dtype=np.int32)
    totals = np.bitwise_count(packed)
    for start in range(0, len(scores), 1024):
        masks = np.arange(start, start+1024, dtype=np.uint16)
        counts = np.bitwise_count(masks[:, None, None] & packed[None, :, :])
        best = counts.max(axis=2) + (totals-counts).max(axis=2)
        scores[start:start+1024] = best.sum(axis=1)
    return int(scores.argmax()), int(scores.max())


def decode(mask, data, primes):
    """The receiver uses the upper bits and message to pick the highest scoring column."""
    sent = (mask >> np.arange(16)) & 1
    total = 0
    for message in (0, 1):
        active = sent == message
        picked = data[:, active, :].sum(axis=1).argmax(axis=1)
        total += int(primes[np.arange(128), :, picked][:, active].sum())
    return total


def reduced():
    q, wheel, size, k = 1_048_573, 35, 8, 1 << 16
    assert fmpz(q).is_prime()
    step = 24*q
    origin = 1+step//2
    z = np.arange(4096, dtype=np.int64).reshape(256, 16, 1)
    a = k+2*size*z
    labels = origin+step*(a+wheel*np.arange(8))
    assert np.unique(labels).size == 32768 and int(labels.max()) < q**3
    assert int(a.min()) >= k and int(a.max()) < 2*k and (a % (2*size) == 0).all()
    admissible = np.gcd(labels, wheel) == 1
    assert np.all(admissible == admissible[:, :, :1])
    screen = admissible.copy()
    for p in small_primes(719):
        screen &= labels % p != 0
    training, held = screen[:128], screen[128:]
    encoder, fit_total = fit(training)
    assert decode(encoder, training, training) == fit_total
    # Only now compute truth. Exhaustive check of both parts against the order test.
    flat = labels.ravel().tolist()
    prime = np.array([fmpz(n).is_prime() for n in flat], dtype=bool).reshape(labels.shape)
    proof = [any(linked(n, q, b) for b in (2, 3)) for n in flat]
    assert np.array_equal(proof, prime.ravel())
    assert not np.any(prime & ~screen)
    truth = prime[128:]
    optimal, ceiling = fit(truth)
    assert decode(optimal, truth, truth) == ceiling
    accepted = int(admissible[128:, :, 0].sum())
    print("Range, accepted test starts, prime labels on test", labels.min(), labels.max(),
          accepted, truth.sum())
    print("Training encoder, training screen hits, best test prime encoder", hex(encoder),
          fit_total, hex(optimal))
    print("Receiver inputs, no bit, parity, trained bit, all suffix bits")
    for name, data in (("screen", held), ("prime", truth)):
        best = data.argmax(axis=2)
        full = int(np.take_along_axis(truth, best[:, :, None], axis=2).sum())
        print(name, *(decode(m, data, truth) for m in (0, 0x5555, encoder)), full)
    assert (accepted, ceiling, decode(encoder, held, truth)) == (1404, 559, 403)
    print("Optimal one-bit hits, fixed column hits, starts with primes", ceiling,
          truth[:, :, 0].sum(), int(truth.any(axis=2).sum()))
    spectral_check(labels[:, :, 0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    bounds()
    generator_bounds()
    reduced()
    generate()
    print("CPU seconds", process_time()-started)
