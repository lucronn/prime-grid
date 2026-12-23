"""Exact TF25 incidence bounds and conditional budgets in zero_queries.md."""

from fractions import Fraction as F
from math import expm1, log1p, prod

from order import series
from probe import HI, LO, YEAR
from torsion_word import exp_lower
from word_sigma import BLOCK, C, HIGH_BITS, J, LOW_BITS, PROOF, S, SMALL, TAKE, RATE, hit_lower


FREE = 220_000_000
DELTA = F(1, 10_000)
DENSITY = prod(F(p-1, p) for p in (2, *SMALL))
TAIL = F(1, 2**128)


def parameter_checks():
    exponent = LOW_BITS-S
    assert exponent == 220_192_807
    assert exponent-J.bit_length()-BLOCK.bit_length()-1 > FREE
    assert C % 8 == 7 and C % 5 == 2 and all(C % p for p in SMALL)
    assert 3*S > HIGH_BITS+2
    assert 3010299956639811*LOW_BITS > 99_999_999*10**16
    assert 3010299956639812*HIGH_BITS < 100_000_000*10**16
    assert FREE*DELTA > 20_000 and FREE-(HIGH_BITS+1)//2 > 128
    assert FREE > 2*100_000_000+60+128
    assert FREE > 49_323_715+128
    density = F(62, 1000)/(2*DENSITY)
    mean = BLOCK*density
    assert mean > TAKE
    short = mean/(mean-TAKE)**2+TAIL
    print("density, minimal mean, shortage, prior through 20", float(DENSITY),
          float(mean), float(short), float(hit_lower(TAKE)))
    return short


def log_upper(ratio):
    """Round log of a small positive rational upward to .01 with a series witness."""
    lo, hi = 0, 3000
    assert ratio >= 1 and exp_lower(F(hi, 100)) > ratio
    while hi-lo > 1:
        mid = (lo+hi)//2
        if exp_lower(F(mid, 100)) > ratio:
            hi = mid
        else:
            lo = mid
    return F(hi, 100)


def mass(k, fraction=F(1)):
    modulus = 8*prod(SMALL[:k])
    classes = prod((p-1)//2 for p in SMALL[:k])
    first = F(0)
    if k <= 6:
        low = 25*LO-log_upper(F(modulus))
        assert low > 0 and modulus < BLOCK
    else:
        # Count the small part by the first seven signs through 19.
        step = 8*prod(SMALL[:7])
        count = prod((p-1)//2 for p in SMALL[:7])
        low = F(6) if k == 7 else F(1)
        first = count*(F(1, BLOCK)+(low+log_upper(F(modulus, BLOCK)))/step)
    upper = fraction*(LOW_BITS-S)*HI
    # For x>1, log x + 1/x is increasing.
    far = (log_upper(upper/low)+1/upper)/2**(k+1)
    assert classes*2**(k+2) == 4*prod(p-1 for p in SMALL[:k])
    return first+far


def bound(k, extra=0):
    total = mass(k)
    correction = series(total*BLOCK/(BLOCK-1))
    # Charge every repeated factor separately, even on a squarefree-pass design.
    small = correction/(DENSITY*100_000_000*LO*BLOCK)+TAIL
    large = F(1, 2**60-1)+TAIL
    repeats = BLOCK*(small+large)
    minimum_weight = 3*(1-DELTA)-F(HIGH_BITS, FREE)
    assert minimum_weight > F(14897, 10000)
    price = 2*correction/(DENSITY*FREE*LO)+TAIL
    single = BLOCK*total*price/(minimum_weight*2**extra)+repeats
    alpha = F(1, 10)
    # For p > W^alpha, use the whole conductor even for the widest case.
    log_modulus = (8*J).bit_length()*HI
    ratio = (FREE*LO-log_modulus)/(alpha*FREE*LO-log_modulus)
    high = (log_upper(ratio)+1/(FREE*LO-log_modulus))/2**(k+1)
    pair_weight = 2*(1-DELTA)-F(HIGH_BITS, FREE)-alpha
    assert pair_weight > F(389, 1000)
    low = mass(k, alpha)
    cost = low**2/(2*(1-DELTA-2*alpha))+low*high/pair_weight+high/minimum_weight
    paired = BLOCK*price*cost/2**extra+repeats
    print("k, extra, T, low, high, repeated, single, pair",
          k, extra, *(float(x) for x in (total, low, high, repeats, single, paired)))
    return min(single, paired)


def allocation(attempts, ratio=1):
    seconds = (YEAR-76)*86400-F(BLOCK, 1000)-(attempts+1)*ratio*PROOF
    return seconds/TAKE


def price():
    shortage = parameter_checks()
    hit = hit_lower(TAKE)
    for attempts in range(1, 6):
        for false in range(1, 101):
            failure = max(F(0), 1-F(attempts, false+1))
            assert failure <= F(false, 4*attempts-2)
        print("proposals, net seconds/input at 1x, 2x, 3x",
              attempts, *(float(allocation(attempts, j)) for j in (1, 2, 3)))
    for k, extra in ((4, 0), (5, 0), (6, 0), (6, 2), (7, 0), (12, 0)):
        false = bound(k, extra)
        chances = [hit-shortage-4*TAIL-false/(4*c-2) for c in range(1, 6)]
        print("conditional for 1..5", *(round(float(x), 9) for x in chances))
        first = next((c for c, x in enumerate(chances, 1) if x > F(1, 2)), None)
        if first:
            assert allocation(first) > 0
            loss = shortage+4*TAIL+false/(4*first-2)
            for width in (.25, .5, 1):
                mixed = sum(-expm1(TAKE*log1p(-float(RATE)*(1+w*width)))
                            for w in (-1, 1))/2
                print("first, width, sensitivity", first, width, mixed-float(loss))


if __name__ == "__main__":
    price()
