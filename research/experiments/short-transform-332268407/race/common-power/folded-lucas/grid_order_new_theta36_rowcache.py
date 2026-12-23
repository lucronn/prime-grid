"""External traffic of grouped binary Euler chains given a free allowance per gate."""
from math import log2

from flint import arb, ctx

from grid_order_new_theta36_rowuniform import (
    ERROR, FULL_BITS, MAX_LARGE, MIN_W, N, RAW, TWO, UNIQUE_BITS, YEAR_BITS,
    bounds as uniform_bounds,
)


CACHE = 20*8*2**20
CHEAP = 175_200_000
SUM_LIMIT = 221_000_000
RECT_X = 178_000_000
RECT_Y = 130_000_000
RATE = 1_600_000
LOST = 1024
NOMINATIONS = YEAR_BITS//((N-LOST)*RATE) + 1


def exceptional_draws():
    """Use the private parts, prime counts and orders from the uniform-cost proof."""
    assert RAW < 2**28 and N+1 < 2**29
    assert (N+1)*RAW < 2**56
    assert MIN_W-128 > N-MIN_W and 1+N//FULL_BITS == 5
    assert 5*128 + 67 + 2 < LOST
    assert YEAR_BITS+CACHE < 2**67

    # A nonzero discrepancy has at most 2^29 possible individual prime divisors.
    assert 2*SUM_LIMIT+2 < 2**29
    choices = N-UNIQUE_BITS + 29*MAX_LARGE
    sum_exp = SUM_LIMIT + 32 + 28 + choices - MIN_W
    assert sum_exp < -190_000

    # If ax²-y=t*n is small, y is fixed modulo q by x,t,a.
    assert N-MIN_W < RECT_Y < N
    rect_exp = 3*RECT_X + RECT_Y - 2*N + 36
    assert rect_exp < -385_000

    # For two consecutive small discrepancies, count y on each half-line.
    multiplier = 2*CHEAP-N+2
    assert 0 < multiplier < N//2-2
    assert RECT_Y*2 > CHEAP and CHEAP < N-2
    pair_exp = 2*CHEAP + 2*multiplier - N//2 + 40 - MIN_W
    assert pair_exp < -500_000
    extra = TWO**sum_exp + TWO**rect_exp + TWO**pair_exp + TWO**-68
    assert extra < TWO**-67 and ERROR + extra < TWO**-39
    print("Exceptional log2 bounds for sum, rectangle, two consecutive gates",
          sum_exp, rect_exp, pair_exp)


def charge():
    """Verify the potential credits, including an immediately preceding cheap gate."""
    def log_ratio(high, low):
        return (arb(high)/(low-1)).log()/TWO.log()

    extra = arb("1.5")
    assert 1 + log_ratio(CHEAP, RECT_Y) < extra
    assert CHEAP < RECT_X < 185_000_000 < N
    rows = [
        ("shared up to 2^36 bits", (UNIQUE_BITS-2)//2-CACHE//2, 1+extra+36),
        ("shared above 2^36 bits", (UNIQUE_BITS-2)/TWO*(1-CACHE/TWO**36), 1+extra+67),
        ("single at least N bits", N-CACHE, 1+extra+67),
        ("single input through 178M", CHEAP-CACHE, 1+extra+log_ratio(RECT_X, RECT_Y)),
        ("through 185M", RECT_X-CACHE, 1+extra+log_ratio(185_000_000, SUM_LIMIT-185_000_000)),
        ("larger, output above 3M", 185_000_000-CACHE, 1+extra+log_ratio(N, 3_000_000)),
        ("output through 3M", SUM_LIMIT-3_000_000-CACHE, 1+extra+log_ratio(N, 2)),
    ]
    for case, paid, units in rows:
        assert paid > RATE*units
        print(case, "bits above required charge", (paid-RATE*units).str(11))
    assert NOMINATIONS == 151_893
    print("Annual paid limit, including a free success", NOMINATIONS-1, NOMINATIONS)


def potential(x):
    return log2(max(1, log2(abs(x))))


def controls():
    """Check elimination and telescoping, including negative representatives."""
    chains = pairs = exact = neutral = 0
    for n in range(101, 2050, 2):
        for balanced in (False, True):
            x = 1
            credit = 0
            last = None
            digits = bin(n//2)[2:]
            for digit in digits:
                a = 1 << int(digit)
                y = (a*x*x) % n
                if balanced and 2*y > n:
                    y -= n
                t, rem = divmod(a*x*x - y, n)
                assert y and not rem
                if last is not None and t:
                    prior_x, prior_a, prior_t = last
                    assert prior_t*y == prior_t*a*x*x + t*x - t*prior_a*prior_x**2
                    pairs += 1
                last = (x, a, t) if t else None
                if t:
                    credit += 1 + potential(x) - potential(y)
                elif abs(x) == 1:
                    credit += 1
                    neutral += 1
                else:
                    assert potential(y) >= 1+potential(x)-1e-12
                    exact += 1
                x = y
            assert x % n == pow(2, n//2, n)
            assert credit+potential(x) >= len(digits)-1e-10
            chains += 1
    print("Chains, adjacent discrepancies, exact growth, unit inputs", chains, pairs, exact, neutral)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    uniform_bounds()
    exceptional_draws()
    charge()
    controls()
