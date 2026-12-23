"""Shorter one-cubic screens using a certificate affine in surviving composites."""

from fractions import Fraction
from itertools import combinations
from math import comb

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MAX, V_MIN
from prime_norm_window_sampler_smooth import effective
from prime_norm_window_sampler_stages import ball

SCALE = 10**12
TAIL = 96
# (proofs, positions, coefficients of C at orders 1..4, D at orders 0..3).
PLANS = (
    (4, 12_000_000,
     (888_888_741_127, -777_777_675_703, 622_222_087_119, -377_777_665_874),
     (-2, -55_555_548_522, 60_075_423_133, -40_427_039_031)),
    (4, 16_000_000,
     (751_157_361_366, -502_314_920_489, 253_472_376_315, -73_743_487_500),
     (-2, -39_017_495_598, 35_110_185_958, -18_497_850_895)),
    (4, 24_000_000,
     (551_564_263_934, -255_901_931_461, 86_281_145_063, -15_970_448_254),
     (-3, -20_450_006_028, 12_358_756_615, -3_957_581_944)),
    (4, 32_000_000,
     (404_413_457_118, -131_078_151_475, 29_617_842_755, -3_511_061_720),
     (-2, -10_793_238_496, 4_401_593_090, -875_189_085)),
    (4, 56_000_000,
     (240_514_577_892, -44_363_851_642, 5_617_727_219, -401_741_240),
     (-2, -3_729_990_232, 825_394_248, -82_063_008)),
    (4, 2**26,
     (194_887_593_241, -28_828_812_127, 2_916_375_521, -166_400_095),
     (-1_872_427, -2_431_813_440, 425_968_622, -32_951_382)),
    (3, 24_000_000,
     (578_487_568_253, -284_248_061_540, 103_112_401_326, -20_911_908_798),
     (-2, -30_943_074_236, 19_461_905_787, -6_505_848_601)),
    (3, 56_000_000,
     (235_286_135_112, -43_043_910_885, 5_526_198_735, -401_685_698),
     (-2, -4_806_973_499, 1_020_706_770, -97_862_536)),
)


def polynomial(row, a, start):
    return sum(value*comb(a, j) for j, value in enumerate(row, start))


def minorant(proofs, intercept, slope):
    """Exhaust all positive values, then certify the infinite tails by differences."""
    for row, start in ((intercept, 1), (slope, 0)):
        assert all(abs(value) < SCALE for value in row)
        differences = [polynomial(row, a, start) for a in range(TAIL, TAIL+len(row)+start)]
        while differences:
            assert differences[0] < 0
            differences = [b-a for a, b in zip(differences, differences[1:])]
    checked = 0
    for a in range(TAIL):
        c = polynomial(intercept, a, 1)
        d = polynomial(slope, a, 0)
        assert d < 0
        for f in range(max(0, c//(-d)+1)):
            used = min(proofs, a+f)
            count = comb(a+f, used)
            assert (c+f*d)*count <= SCALE*(count-comb(f, used))
            checked += 1
    return checked


def selection_bound(proofs, n, intercept, slope):
    """Return the net constant, false-count multiplier, prime rate and gross constant."""
    two = arb(2)
    assert n <= 2**26 and proofs <= 4
    assert 3+110_730_949+2**21+START_BITS+81 < H-30
    assert H//2+30+78-START_BITS < -180
    assert (1+2*LEVEL_BITS*two.log())*two**(2*LEVEL_BITS-START_BITS) < two**-122
    lo = 1/(arb(V_MAX)*H*two.log())
    hi = (1+two**-WHEEL_BITS)**3/(arb(V_MIN)*(H-34)*two.log())
    assert 0 < lo < hi < arb(".001")

    def envelope(row, size, start):
        return sum(c*comb(size, j)*(lo if c > 0 else hi)**j/SCALE
                   for j, c in enumerate(row, start))

    direct = envelope(intercept, n, 1)
    mixed = envelope(slope, n-1, 0)
    assert mixed < 0
    error = 16*n**4*two**-180
    rank = proofs*n*two**-128
    base = direct-error-rank-ball(LOSS+DEBIT)
    if n == 2**26:
        assert base+mixed*arb("37.146") > arb(".5")
        assert base+mixed*arb("37.147") < arb(".5")
    return base, mixed, lo, direct


def certificate(proofs, n, intercept, slope):
    two = arb(2)
    base, mixed, lo, direct = selection_bound(proofs, n, intercept, slope)

    def net(level):
        rate = (1+two**-122)/(arb(V_MIN)*effective(level)*two.log())
        return base+mixed*n*(rate-lo+two**-180)

    low, high = (LEVEL_BITS+3)//4, LEVEL_BITS
    while low+1 < high:
        mid = (low+high)//2
        if net(mid) > arb(".5"):
            high = mid
        else:
            low = mid
    assert net(low) < arb(".5") < net(high)
    round_level = (high+999_999)//1_000_000*1_000_000
    left = 290*86400-10_800-120-Fraction(n, 1000)-(proofs*PRIMARY+REPLAY)*SQUARE
    print("proofs, N, crossing, rounded, net, seconds left, seconds per slot",
          proofs, n, high, round_level, float(net(round_level)), float(left), float(left/n))
    print("direct, mixed, adjacent floors", *map(float, (direct, mixed, net(low), net(high))))


def small_laws():
    """A false mark may be clustered. Compare complete orders to mixed moments."""
    n = 10
    checked = 0
    for proofs in (3, 4):
        for a in range(n+1):
            for f in range(n+1-a):
                used = min(a+f, proofs)
                wins = sum(any(j < a for j in draw)
                           for draw in combinations(range(a+f), used))
                count = comb(a+f, used)
                assert wins == count-comb(f, used)
                checked += count

    # Each subset of prime addresses is equally likely. Mark every remaining
    # address or none according to one common coin, introducing correlated errors.
    words = 2**n
    for i in range(4):
        lhs = sum(comb(n, a)*comb(a, i)*(n-a) for a in range(n+1))
        expected_f = Fraction(n, 4)
        rhs = Fraction(comb(n-1, i), 2**i)*expected_f
        assert Fraction(lhs, 2*words) == rhs
    second = sum(comb(n, a)*comb(n-a, 2) for a in range(n+1))
    assert Fraction(second, 2*words) == 2*Fraction(comb(n, 2), 4**2)
    print("hand counts, toy words, mixed moments", checked, 2*words, 4)


if __name__ == "__main__":
    with ctx.workprec(192):
        checks = 0
        for d, width, c, b in PLANS:
            checks += minorant(d, c, b)
            certificate(d, width, c, b)
        print("exact count-pair checks", checks)
    small_laws()
