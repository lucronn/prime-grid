"""Project Gaussian divisors onto the Proth archive and compare ordinary trial primes."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import ceil, exp, expm1, gcd, isqrt, log, log1p, log2, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_walk import E, STOP as START, walk_mask
from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_artin import WHEEL, clear, selected
from proth_eta_inverse import small_primes


CAP = 1 << 35
# Widen the norm range at both ends for the translation from z to z+1.
MIN_NORM = START - 2 * isqrt(START) - 3
MAX_NORM = CAP + 2 * isqrt(CAP) + 3
STOP = 17_183_108_573
MASK_SHA = "90b98da01aa24e640fa754bf1896b2ef566f3f5bd461d73d8fd1a6342e7e7e0a"

# Each CM row is (label, prime, real part of z, imaginary part of z).
CM_HITS = [
    (50_243_836, 17_450_263_253, 5_301, 131_993),
    (26_236_803, 17_511_361_429, 11_814, 131_802),
    (391_050, 17_541_834_641, -130_680, 21_560),
    (29_699_324, 17_867_058_529, -104_016, 83_952),
    (63_339_155, 18_911_063_257, 128_028, 50_196),
    (62_730_856, 19_317_094_369, 75_504, 116_688),
    (56_062_783, 19_519_650_253, -21_924, 137_982),
    (42_191_166, 20_591_794_213, 140_206, 30_558),
    (756_868, 21_651_272_161, -31_920, 143_640),
    (30_656_640, 21_929_713_789, 147_764, 9_758),
    (21_446_271, 23_102_402_497, -149_152, 29_264),
    (23_565_006, 23_961_905_761, -154_245, 13_065),
    (2_183_939, 23_995_196_161, -49_920, 146_640),
    (33_002_409, 24_913_975_637, 127_558, 92_966),
    (55_445_443, 24_978_311_317, -120_555, 102_201),
    (10_897_940, 26_576_883_089, 25_024, 161_092),
    (40_777_165, 26_880_035_141, -20_930, 162_610),
    (22_893_176, 26_922_928_129, -162_816, 20_352),
    (52_593_334, 26_938_296_001, -22_176, 162_624),
    (57_484_886, 29_754_417_001, 161_700, 60_060),
    (38_990_636, 30_891_547_633, 172_216, 35_112),
    (10_131_263, 33_053_173_609, 58_394, 172_172),
]
TRIAL_HITS = [
    (45_969_801, 17_180_824_147),
    (6_289_834, 17_180_827_921),
    (6_206_055, 17_180_857_919),
    (48_025_310, 17_180_910_211),
    (54_612_409, 17_180_924_911),
    (37_960_769, 17_180_988_353),
    (22_153_660, 17_181_080_221),
    (13_452_855, 17_181_140_701),
    (45_456_494, 17_181_251_431),
    (16_791_569, 17_181_265_561),
    (10_665_308, 17_181_275_807),
    (47_229_696, 17_181_373_579),
    (27_248_910, 17_181_517_669),
    (43_601_190, 17_181_518_161),
    (46_859_115, 17_181_592_823),
    (25_862_321, 17_181_653_627),
    (27_504_964, 17_181_656_057),
    (25_546_016, 17_181_671_203),
    (36_142_868, 17_181_727_457),
    (42_072_148, 17_181_747_203),
    (3_511_185, 17_181_812_533),
    (42_228_560, 17_181_841_223),
    (62_495_073, 17_181_912_841),
    (932_920, 17_181_920_573),
    (37_433_104, 17_181_932_791),
    (58_309_038, 17_181_976_367),
    (42_738_285, 17_181_990_649),
    (41_322_719, 17_182_041_091),
    (57_984_119, 17_182_150_847),
    (4_137_756, 17_182_278_017),
    (8_918_311, 17_182_411_877),
    (28_622_846, 17_182_413_793),
    (63_611_393, 17_182_530_817),
    (11_553_713, 17_182_619_249),
    (22_029_483, 17_182_751_983),
    (66_746_064, 17_182_894_231),
    (12_153_889, 17_183_013_863),
    (27_709_710, 17_183_044_961),
    (54_670_374, 17_183_087_633),
]
HITS = TRIAL_HITS + [(t, q) for t, q, a, b in CM_HITS]


def checked_mask(before):
    """Replay the explicit factors against the walk mask without redoing the scans."""
    assert len({t for t, q in HITS}) == len({q for t, q in HITS}) == 61
    primes = list(small_primes(isqrt(CAP)))
    for t, q in HITS:
        assert START < q <= CAP and selected(before, t)
        assert all(q % p for p in primes if p * p <= q)
        assert E % (q - 1) and E % (q + 1)
        value = (1 + (2 + 3 * t) * pow(2, EXPONENT, q * q)) % (q * q)
        assert value and value % q == 0
    for t, q, a, b in CM_HITS:
        norm = a * a + b * b
        assert q == (a + 1)**2 + b * b and q % 4 == 1
        assert E * a % norm == E * b % norm == 0
    after = clear(before, HITS)
    assert sha256(after).hexdigest() == MASK_SHA
    assert int.from_bytes(after, "little").bit_count() == 4_798_585
    return after


def cm_mask():
    return checked_mask(walk_mask())


def product_check(before):
    """Independently verify every exclusion with one shared modular power."""
    product = prod(q for _, q in HITS)
    modulus = product**2
    power = pow(2, EXPONENT, modulus)
    after = bytearray(before)
    for t, q in HITS:
        assert fmpz(q).is_prime()
        assert gcd((2+3*t)*power+1, modulus) == q
        bit = 1 << (t % 8)
        assert after[t//8] & bit
        after[t//8] ^= bit
    assert sha256(after).hexdigest() == MASK_SHA
    return int.from_bytes(after, "little").bit_count()


def direct_estimate(survivors):
    """Extrapolate the existing complete-cutoff model, omitting skipped primes."""
    gamma = 0.5772156649015329
    for cutoff in (START, STOP):
        p = exp(gamma) * log2(cutoff) / EXPONENT
        trials = ceil(log(0.5) / log1p(-p))
        assert trials <= survivors
        years = trials * 2_256_001 / (365*86400)
        print("Cutoff, modeled trials and T4-years", cutoff, trials, round(years, 4))
    print("Updated whole-pool probability under independence",
          -expm1(survivors * log1p(-p)))


def multiply(left, right):
    a, b = left
    x, y = right
    return a * x - b * y, a * y + b * x


def powers(base, exponent):
    values = [(1, 0)]
    for _ in range(exponent):
        values.append(multiply(values[-1], base))
    return values


def local_divisors(p, e):
    """Represent the Gaussian divisors of p^e up to units, keeping even z at 2."""
    if p == 2:
        return powers((1, 1), 2 * e)[1:]
    if p % 4 == 3:
        return powers((p, 0), e)
    x = next(a for a in range(1, isqrt(p) + 1) if isqrt(p - a * a)**2 == p - a * a)
    y = isqrt(p - x * x)
    return [multiply(a, b) for a in powers((x, y), e) for b in powers((x, -y), e)]


def partial_products(factors):
    rows = [(1, 1, 0)]
    for p, e in factors:
        parts = local_divisors(p, e)
        rows = [(m * (u * u + v * v), x * u - y * v, x * v + y * u)
                for m, x, y in rows for u, v in parts
                if m * (u * u + v * v) <= MAX_NORM]
    return sorted(rows)


def label(q):
    h = q - int(pow(fmpz(2), q - 1 - EXPONENT, q))
    if h < 3 * COUNT and h % 3 == 2:
        return h // 3
    return None


def project(factors):
    left = partial_products(factors[::2])
    right = partial_products(factors[1::2])
    norms = [m for m, x, y in right]
    shapes = attempts = 0
    primes = set()
    hits = []
    for m, x, y in left:
        lo = bisect_right(norms, (MIN_NORM - 1) // m)
        hi = bisect_right(norms, MAX_NORM // m)
        shapes += hi - lo
        for k, u, v in right[lo:hi]:
            a = x * u - y * v
            b = x * v + y * u
            # Conjugation reverses Im(z^4) and gives the same four norms.
            if a * b * (a * a - b * b) < 0:
                continue
            for real in (a, -a, b, -b):
                q = m * k + 1 + 2 * real
                if not START < q <= CAP:
                    continue
                attempts += 1
                if not fmpz(q).is_prime() or q in primes:
                    continue
                primes.add(q)
                t = label(q)
                if t is not None:
                    imag = abs(b if abs(real) == abs(a) else a)
                    hits.append((t, q, real, imag))
    assert (shapes, attempts) == (327_129, 660_494)
    return primes, hits


def conventional(count):
    """Visit as many consecutive primes as the other arm projected distinct primes."""
    size = 26 * count
    flags = bytearray([1]) * size
    for p in small_primes(isqrt(START + size)):
        first = (-START - 1) % p
        flags[first::p] = bytes((size - first + p - 1) // p)
    primes = []
    hits = []
    for i, prime in enumerate(flags):
        if prime:
            q = START + i + 1
            primes.append(q)
            t = label(q)
            if t is not None:
                hits.append((t, q))
            if len(primes) == count:
                return primes, hits
    raise AssertionError("interval too short")


def killed(multiplier, x0, d, q):
    """Test [multiplier]P=O on y²=x³−dx using the differential x-coordinate ladder."""
    left, right = (1, 0), (x0, 1)
    for bit in bin(multiplier)[2:]:
        x, z = left
        y, w = right
        total = (x * y + d * z * w)**2 % q, x0 * (x * w - y * z)**2 % q
        x, z = left if bit == "0" else right
        double = (x * x + d * z * z)**2 % q, 4 * x * z * (x * x - d * z * z) % q
        assert total != (0, 0) and double != (0, 0)
        left, right = (double, total) if bit == "0" else (total, double)
    return left[1] == 0


def verify_curve(q, norm):
    """Certify the predicted curve cardinality by an element order and Hasse's bound."""
    assert (norm - q - 1)**2 < 4 * q
    nonsquare = next(g for g in range(2, q) if pow(g, (q - 1) // 2, q) == q - 1)
    factors = [int(p) for p, e in fmpz(norm).factor()]
    for j in range(4):
        d = pow(nonsquare, j, q)
        for x in range(1, 256):
            if pow(x**3 - d * x, (q - 1) // 2, q) != 1:
                continue
            if not killed(norm, x, d, q):
                break
            order = norm
            for p in factors:
                while order % p == 0 and killed(order // p, x, d, q):
                    order //= p
            if order * order > 16 * q:
                assert E % order == 0 and killed(E, x, d, q)
                return d, x, order
    raise AssertionError("missing curve order witness")


def ceiling(factors):
    """Upper bound the reciprocal tail over every Gaussian divisor, without a cap."""
    coefficients = {0: 4}
    for p, e in factors:
        if p == 2:
            exponents = range(1, 2 * e + 1)
        elif p % 4 == 3:
            exponents = [2 * i for i in range(e + 1)]
        else:
            exponents = [i + j for i in range(e + 1) for j in range(e + 1)]
        steps = Counter((p**(64 * j)).bit_length() - 1 for j in exponents)
        updated = {}
        for s, value in coefficients.items():
            for step, count in steps.items():
                updated[s + step] = updated.get(s + step, 0) + value * count
        coefficients = updated
    assert sum(coefficients.values()) == 282_662_535_168
    precision = 2 * E.bit_length()
    tail = sum(count << (precision - max(34, s // 64))
               for s, count in coefficients.items() if s > 64 * 34 - len(factors))
    upper = Fraction(32768 * tail, 32767 << precision)
    assert 1 / (1 - upper) < Fraction(1_000_219, 1_000_000)
    print("Full divisor tail and modeled lift bounds", float(upper), float(1 / (1 - upper)))


def run():
    factors = sorted((int(p), int(e)) for p, e in fmpz(E).factor())
    before = walk_mask()
    checked_mask(before)
    direct_estimate(product_check(before))
    special = special_multipliers()
    start = process_time()
    primes, raw = project(factors)
    cm_time = process_time() - start
    start = process_time()
    ordinary, trial = conventional(len(primes))
    trial_time = process_time() - start
    assert len(primes) == len(ordinary) == 98_322 and ordinary[-1] == STOP
    # Recheck the complete interval using individual primality tests and inverses.
    assert ordinary == [q for q in range(START + 1, STOP + 1, 2)
                        if gcd(q, WHEEL) == 1 and fmpz(q).is_prime()]
    controls = []
    for q in ordinary:
        h = -pow(2, -EXPONENT, q) % q
        if h < 3 * COUNT and h % 3 == 2:
            controls.append((h // 3, q))
    assert controls == trial
    assert (len(raw), len(trial), len(primes.intersection(ordinary))) == (283, 390, 22)
    assert not special.intersection(row[0] for row in raw + trial)
    assert sorted((r for r in raw if selected(before, r[0])), key=lambda r: r[1]) == CM_HITS
    assert [r for r in trial if selected(before, r[0])] == TRIAL_HITS
    shared = set(trial).intersection((t, q) for t, q, a, b in raw)
    assert shared == {(65_638_654, 17_181_092_281)}
    print("CM and consecutive CPU seconds", round(cm_time, 4), round(trial_time, 4))
    print("New CM and consecutive hits", len(CM_HITS), len(TRIAL_HITS))
    novel = sum(E % (q - 1) != 0 and E % (q + 1) != 0 for q in primes)
    others = [q for q in ordinary if E % (q - 1) and E % (q + 1)]
    assert novel == 98_166 and len(others) >= novel
    assert TRIAL_HITS[-1][1] <= others[novel - 1]
    print("Prior-screen novel prime counts and equal-novel endpoint",
          novel, len(others), others[novel - 1])
    proofs = [verify_curve(q, a * a + b * b) for t, q, a, b in CM_HITS]
    print("Curve order proofs and first (d, x, order)", len(proofs), proofs[0])
    ceiling(factors)


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    run()
    print("Total CPU seconds", round(process_time() - started, 4))
