"""Phase reuse on a short progression and a support bound at prize size."""

from math import gcd, prod
from time import process_time

from flint import arb, ctx
import numpy as np

from grid_select_fourier import reduced_grid
from grid_strip_holdout import small_primes


def limits():
    two = arb(2)
    h = 221_243_944 - 64
    assert 2*110_600_000 < h
    assert 2*(4*arb.pi()+1) < 28
    assert 2*(1-two**-48)/((332_192_810+1)*two.log()) > two**-27
    for b in (93_159_591, 96_878_845, 98_000_000, 110_600_000):
        t = int((b*arb("-0.06").exp()).floor().unique_fmpz())
        assert 4*t > 332_192_811 and t > 87_000_000
        # Remove higher prime powers from the log Mertens product.
        def error(bits):
            log_x = bits * two.log()
            return 1/(40*log_x**2) + 1/(15*log_x**3) + two**(-bits)

        assert error(t) + error(b) < two**-45
        lower = ((arb(b)/t).log() - two**-45 - two**-59)/3 - two**-36
        assert lower > arb("0.0200000009")
        print("cutoff, band start, support exponent, TV above", b, t, t-96, lower.str(15))


def prime_limits():
    two = arb(2)
    for r in (128, 4096, 1_460_000, 12_100_000):
        h = 221_243_944 - 2*r - 96
        t = 2*r + 96
        s = (h-3584-t-8)*t//(2*t+4)
        assert 64 <= t < s and (2*s+3584+t+8)*t+4*s <= h*t
        ratio = two**(arb(2)/t)
        assert 16*arb.pi()*ratio/(1-ratio/2) + 1/(64*(2*ratio-1)) < 128
        assert 7-t+r+(r+48) <= -41
        assert 24*332_192_810*two**-96 < two**-62
        inv_g = arb.const_euler().exp()*t*(1+arb("0.2")/(t*two.log())**2)*(1+two**-492)/s
        bound = (1+two**-41)*inv_g + two**-62
        fourteen = 1-(1-bound)**14
        if r <= 1_460_000:
            assert fourteen < arb("0.499896")
        assert bound < arb("0.499")
        print("support, t, s, single and 14 below", r, t, s,
              bound.str(13), fourteen.str(13))


def endpoint_controls():
    n = 4096
    positions = np.arange(n)
    for gap in (0.013, 0.000001):
        theta = np.array([0, gap, 0.357, 0.762])
        rank = len(theta)
        v = np.exp(2j*np.pi*np.outer(positions, theta))
        q, r = np.linalg.qr(v)
        _, previous = np.linalg.qr(v[:-1])
        endpoint = np.sum(abs(q[0])**2)
        ratio = np.prod(abs(np.diag(previous)/np.diag(r))**2)
        assert abs(1-endpoint-ratio) < 1e-11
        assert np.max(np.sum(abs(q)**2, axis=1)) <= 12*rank**2*np.log(n)/n
        print("frequency gap, leverage, determinant ratio", gap, endpoint, ratio)


def phase_controls(labels, step, keep):
    """Replay translated blocks by rephasing an existing cyclic mask."""
    size = len(keep)
    table = np.fft.fft(keep.astype(float))
    order = np.argsort(-np.abs(table))
    print("shift, new survivors, TV at supports 64, 1024, 8192, 16384")
    for shift in (0, 11, 128, 1900):
        new = labels + shift*step
        assert new[-1] < 2**26
        target = np.ones(size, dtype=bool)
        for p in small_primes(128):
            target &= new % p != 0
        phase = np.exp(2j*np.pi*((shift*np.arange(size)) % size)/size)
        distances = []
        wave = np.zeros(size, dtype=complex)
        for support in (64, 1024, 8192, size):
            indices = order[:support]
            wave[indices] = table[indices]*phase[indices]
            amplitude = np.fft.ifft(wave)
            law = np.abs(amplitude)**2
            distances.append(np.abs(law/law.sum() - target/target.sum()).sum()/2)
        recycled = np.roll(keep, -shift)
        assert np.max(abs(amplitude-recycled)) < 1e-12
        assert np.array_equal(recycled[:size-shift], target[:size-shift])
        overlap = np.logical_and(recycled, target).sum()
        exact = 1 - overlap/max(recycled.sum(), target.sum())
        assert abs(exact-distances[-1]) < 1e-12 and exact <= shift/keep.sum()
        print(shift, int(target.sum()), *(f"{x:.9f}" for x in distances))


def matrix_controls(labels, step):
    """Check additive band reconstruction, norm inequality and the weighted estimate."""
    width, height = 96, 417
    size = width + height - 1
    n = labels[:size]
    positions = np.arange(size)
    frequencies = []
    weights = []
    counts = np.zeros(size)
    mean = 0
    for p in small_primes(64):
        if p <= 32 or step % p == 0:
            continue
        counts += n % p == 0
        mean += 1/p
        for a in range(1, p):
            frequencies.append((a*step % p)/p)
            weights.append(np.exp(2j*np.pi*((int(n[0])*a) % p)/p)/p)
    restored = np.exp(2j*np.pi*np.outer(positions, frequencies)) @ weights
    assert np.max(abs(restored-(counts-mean))) < 2e-11
    indices = np.add.outer(np.arange(width), np.arange(height))
    centered = counts[indices]-mean
    operator = np.linalg.norm(centered, 2)
    rng = np.random.default_rng(251219)
    max_ratio = 0
    for rank in (1, 2, 3, 6, 14, 28):
        for _ in range(4):
            theta = rng.random(rank)
            coefficients = rng.normal(size=rank) + 1j*rng.normal(size=rank)
            amplitude = np.exp(2j*np.pi*np.outer(positions, theta)) @ coefficients
            amplitude /= np.linalg.norm(amplitude)
            power = abs(amplitude[indices])**2
            nuclear = np.linalg.norm(power, "nuc")
            assert max(power.sum(axis=0)) <= 1+1e-12
            assert max(power.sum(axis=1)) <= 1+1e-12
            assert nuclear <= rank+1e-11
            assert abs(np.sum(centered*power)) <= operator*nuclear+1e-11
            max_ratio = max(max_ratio, nuclear/rank)
    print("Band frequencies, spectral norm, max nuclear/rank", len(weights), operator, max_ratio)


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    limits()
    prime_limits()
    endpoint_controls()
    labels, step, _ = reduced_grid()
    wheel = prod(small_primes(128))
    keep = np.array([gcd(int(n), wheel) == 1 for n in labels])
    assert keep.sum() == 3986
    phase_controls(labels, step, keep)
    matrix_controls(labels, step)
    print("CPU seconds", process_time()-start)
