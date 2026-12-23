"""Group revised radial labels into at most 112 aligned series per row."""
from collections import Counter
from hashlib import sha256
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_radial_chi8_screen import PRIMORIAL, saved_mask
from grid_radial_common import scales, WHEEL
from grid_radial_common_density import BATCHES, CAP, N, PRIMES
from grid_radial_eisenstein import witness_field
from grid_radial_order_tree import HEIGHT
from grid_radial_theta import ODD, load_grid
from grid_radial_walk_extend import PACKED

LARGE = tuple(p for p in PRIMES if p >= 11)
POWERS = tuple(1 << e for e in range(7))
WORD = 1 << 64
CENTER_HASH = "be058055ab8299961c8fbd61696cce3bf80501b20926f6a8cd3c698829a4689e"


def components(a):
    """a = power*g*h, h odd and g the largest prime above seven or one."""
    if not 0 < a <= CAP or WHEEL % a:
        raise ValueError("Expected a scale of the radial grid")
    power = a & -a
    g = next((p for p in reversed(LARGE) if a % p == 0), 1)
    return power, g, a//(power*g)


def split_scales(values):
    power = values & -values
    g = np.ones_like(values)
    for p in LARGE:
        g[values % p == 0] = p
    h = values//(power*g)
    assert np.all(np.gcd(h, 2*g) == 1)
    return power, g, h


def assignment(a, q, u):
    """The common fallback replaces only the forbidden nonzero residue."""
    power, g, h = components(a)
    if g > 1 and (1+2*int(q % g)*h*(1+2*int(q % g)*u)) % g == 0:
        return power, 1, h*g
    return power, g, h


def code(power, g):
    return 68*(power.bit_length()-1)+g


def correction(power, g, k, q, u, d):
    """Choose the common F class by CRT. Only k mod 4 and q mod g enter."""
    G = power*g
    # F ≡ u (mod 4*power), and F ≡ 1+2qu (mod g) if g > 1.
    target = u + 4*power*((1 + (2*int(q % g)-1)*u)*pow(4*power, -1, g) % g)
    return ((target-G*int(k % 4))*pow(int(d % (4*G)), -1, 4*G)) % (4*G)


def multiplier(power, g, k, q, u, z, period=PRIMORIAL):
    G = power*g
    d = period//g
    t = correction(power, g, k, q, u, d)
    return G*k+d*t+4*G*period*(code(power, g)*z)


def label(q, shared, seeds, row, a):
    if not 0 <= row < BATCHES:
        raise ValueError("Unknown row")
    u, z = seeds[row]
    power, g, h = assignment(a, q, u)
    return 1+2*q*h*multiplier(power, g, shared.multiplier(row), q, u, z)


def row_choices(q, seeds, g):
    """For each h mod g, the bitset of rows using the common fallback."""
    masks = np.zeros(g, dtype=np.uint64)
    if g > 1:
        scalar = 2*int(q % g)
        for i, (u, _) in enumerate(seeds):
            first = (1+scalar*u) % g
            assert first
            forbidden = pow(-scalar*first, -1, g)
            masks[forbidden] |= np.uint64(1 << i)
    return masks


def groups(values, words, q, seeds):
    """Return pairs of odd multipliers and row masks per common center."""
    powers, factors, odds = split_scales(values)
    fallback = np.zeros_like(words)
    for g in (1, *LARGE):
        indices = np.flatnonzero(factors == g)
        h = odds[indices]
        taken = row_choices(q, seeds, g)[h % g]
        if g == 1:
            fallback[indices] = words[indices]
            continue
        fallback[indices] = words[indices] & taken
        direct = words[indices] & ~taken
        for power in POWERS:
            keep = (powers[indices] == power) & (direct != 0)
            yield power, g, h[keep], direct[keep]
    for power in POWERS:
        keep = (powers == power) & (fallback != 0)
        yield power, 1, values[keep]//power, fallback[keep]


def window_count(h, masks, low):
    """Split by the high factor of h. The low factor divides the window size."""
    high = h//np.gcd(h, low)
    order = high.argsort()
    starts = np.flatnonzero(np.r_[True, np.diff(high[order])])
    active = np.bitwise_or.reduceat(masks[order], starts)
    return int(np.bitwise_count(active).sum())


def layout(q, shared, seeds, values, words):
    codes = set()
    totals = Counter()
    windows = Counter()
    ks = [int(v//2) for v in shared.coefficients(fmpz(1), fmpz(2*WORD))]
    # A common product modulo 4W rad(W) is enough for every D modulo 4G.
    period = int(PRIMORIAL % (4*WHEEL*ODD))
    period_low = int(PRIMORIAL % WORD)
    qlow = int(q % (WORD*ODD))
    digest = sha256()
    restored = np.zeros_like(words)
    for power, g, h, masks in groups(values, words, qlow, seeds):
        key = code(power, g)
        assert key not in codes and 0 < key < 512
        codes.add(key)
        if not len(h):
            continue
        G = power*g
        assert (np.diff(h) > 0).all() and (h % 2 == 1).all()
        indices = values.searchsorted(G*h)
        assert np.array_equal(values[indices], G*h)
        assert not (restored[indices] & masks).any()
        restored[indices] |= masks
        if g != 1:
            assert not (masks & row_choices(qlow, seeds, g)[h % g]).any()
        count = int(np.bitwise_count(masks).sum())
        totals["positions"] += count
        totals["windows"] += int(np.bitwise_or.reduce(masks)).bit_count()
        if g == 1:
            totals["common fallback family"] += count
        for limit in (33_075, 4_729_725, 80_405_325):
            assert ODD % limit == 0
            windows[limit] += window_count(h, masks, limit)
        d = period//g
        dlow = period_low*pow(g, -1, WORD) % WORD
        for i, (u, z) in enumerate(seeds):
            k = ks[i]
            t = correction(power, g, k, qlow, u, d)
            assert (G*k+d*t-u) % (4*power) == 0
            assert (d*t-1-2*qlow*u) % g == 0
            F = (G*k+dlow*t+4*G*period_low*key*z) % WORD
            assert F % 4 == 2
            # bn = 2q(W_o/g)F + b, with b = (W_o/g)/h.
            center = (2*qlow*(ODD//g)*F) % WORD
            digest.update(center.to_bytes(8, "little"))
    assert len(codes) == 112 and np.array_equal(restored, words)
    assert totals["positions"] == 8_979_609
    assert totals["windows"] == 112*BATCHES == 6_944
    assert totals["common fallback family"] == 173_541
    assert digest.hexdigest() == CENTER_HASH
    assert windows == {33_075: 2_854_251, 4_729_725: 1_208_971, 80_405_325: 793_665}
    print("Nonempty group windows and positions", dict(totals))
    print("Center low-word hash", digest.hexdigest())
    for limit, count in windows.items():
        print("Local wheel, windows, maximum dense cells", limit, count, limit*count)


def full_checks(q, shared, seeds, values, words):
    """Construct complete numbers from both branches and test their screen gcd."""
    r = witness_field()
    assert q % r == 0
    old = np.frombuffer(PACKED.read_bytes(), dtype="<u8")
    for row, fallback, survives in ((0, False, True), (18, True, True),
                                     (36, False, False), (54, True, False)):
        u, z = seeds[row]
        k = shared.multiplier(row)
        bits = words if survives else old ^ words
        for j in np.flatnonzero(bits & (1 << row)):
            a = int(values[j])
            power, g, h = assignment(a, q, u)
            if components(a)[1] != 1 and (g == 1) == fallback:
                break
        else:
            raise AssertionError("Missing group sample")
        n = label(q, shared, seeds, row, a)
        assert n % 8 == 5 and n % q == 1 and N < n.bit_length() <= HEIGHT
        full_gcd = n.gcd(PRIMORIAL)
        assert full_gcd == (1+2*(q % PRIMORIAL)*a*(k % PRIMORIAL)).gcd(PRIMORIAL)
        assert (full_gcd == 1) == survives
        b = ODD//(g*h)
        F = multiplier(power, g, k, q, u, z)
        assert b*n == 2*q*(ODD//g)*F+b
        print("Row, scale, fallback, bits, screen gcd", row, a, fallback, n.bit_length(), full_gcd)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    start = process_time()
    q, shared, seeds = load_grid()
    words = saved_mask()
    values = np.array(scales(), dtype=np.int64)
    layout(q, shared, seeds, values, words)
    full_checks(q, shared, seeds, values, words)
    print("CPU seconds", round(process_time()-start, 3))
