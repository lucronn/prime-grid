"""Gap counts and one-year pricing for fixed-upper-argument binomial probes."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, prod

from proth_eta_band34 import LIVE as N, MASK_SHA
from proth_eta_stages import LOW, HIGH, N as BEFORE, TEST, YEAR


REMOVED = 463_838
LAST = 166_096_418
RATE = Fraction(426_463, 10**9)
LARGE = Fraction(9, 8 << 80)
TRIALS = 7
AVAILABLE = YEAR-2*TEST


def check_rate(depth, extra, window, rate, coverage=LAST):
    """Positive root bound from second moments of sliding-window counts."""
    assert depth <= extra and window < 1 << depth and coverage > depth
    # 1/p + p/X is convex. Its larger endpoint is at the small prime end.
    inverse = Fraction(1, 1 << depth)+Fraction(1, 1 << min(280, coverage))
    padding = 1+Fraction(window, 1 << extra)
    pairs = Fraction((window-1)*(window-2), 3*window)*inverse
    assert rate**2 > padding*(rate/window+pairs)


def prime_prefix(size):
    """Use only the original 31-bit prime-count comparison and uniform sampling."""
    if not 0 < size <= N:
        raise ValueError("invalid prefix")
    fraction = Fraction(size, N)
    low, high = Fraction(LOW)*fraction, Fraction(HIGH)*fraction
    independent = sum((-1)**(i-1)*comb(BEFORE, i)*low**i for i in range(1, 13))
    truncation = comb(BEFORE, 13)*high**13
    loss = sum(comb(BEFORE, i)*high**i*comb(i, 2)/(2**28-i-1) for i in range(1, 13, 2))
    return independent-truncation-loss


def prefix_floor(size):
    excess = sum(RATE**j for j in range(1, TRIALS))
    return prime_prefix(size)*(1-excess-size*RATE**TRIALS)


def fixed_price():
    check_rate(34, 34, 4688, RATE)
    check_rate(240, 256, 1 << 81, LARGE)
    assert N*RATE**TRIALS < Fraction(1, 1 << 56)
    assert N+REMOVED == BEFORE and 2*LAST > 332_192_835
    assert MASK_SHA == "dfa4e02bf0221954c94d36237358c7b34b27aeb4dcaddd37e5abb5a9f98ad2f8"
    assert LAST+20_000 < 332_192_807
    print("Error at 3, 4 and 7 independent probes",
          *(float(N*RATE**r) for r in (3, 4, TRIALS)))
    left, right = 0, N
    while left+1 < right:
        mid = (left+right)//2
        if prefix_floor(mid) >= Fraction(1, 2):
            right = mid
        else:
            left = mid
    assert prefix_floor(left) < Fraction(1, 2) <= prefix_floor(right)
    for size in (right, 3_840_000, N):
        allowance = AVAILABLE/(size+TRIALS-1)
        print("Prefix, prime floor, schedule floor, seconds, ns/bit",
              size, float(prime_prefix(size)), float(prefix_floor(size)), allowance,
              1e9*allowance/(LAST+34))
    cap = AVAILABLE*2//11
    extra_mean = N*sum(RATE**j for j in range(1, TRIALS))
    markov = extra_mean/(cap-N-TRIALS+2)
    print("5.5s cap, expected extra upper, Markov loss, floor",
          cap, float(extra_mean), float(markov),
          float(prime_prefix(N)*(1-markov-N*RATE**TRIALS)))


def increasing_width():
    depths = [35*3**j for j in range(1, 14)]+[LAST]
    widths = [b+34 for b in depths[:-1]]+[LAST+256]
    assert depths[1] > 240 and all(b <= 3*a for a, b in zip(widths, widths[1:]))
    check_rate(34, 34, 4688, RATE, depths[0])
    # Any fixed p below 2^240 can miss all these checks only by passing stages 2..14.
    error = N*max(RATE**(len(widths)-1), LARGE)
    assert error < Fraction(1, 1 << 56)
    lam = Decimal("1.125")/sum(widths)
    moment = Decimal(1)
    elapsed = 0
    for a, w in zip([34]+depths[:-1], widths, strict=True):
        entry = min(Decimal(1), Decimal("37.4")/a)
        moment += entry*((lam*(elapsed+w)).exp()-(lam*elapsed).exp())
        elapsed += w
    nominal = int((N*moment.ln()+Decimal(20).ln())/lam)+1
    inflation = 3*RATE/(1-3*RATE)
    cap = int(nominal*(1+25*inflation))+1
    floor = (prime_prefix(N)-Fraction(1, 20))*Fraction(24, 25)-error
    assert floor > Fraction(509, 1000)
    print("Depths", depths)
    print("Fresh bits, nominal cap, adjusted cap, ms/bit, error, schedule floor",
          sum(widths), nominal, cap, 1000*AVAILABLE/cap, float(error), float(floor))


def arithmetic_controls():
    comparisons = roots = wrapped = paired = 0
    for p in (3, 5, 7, 11, 13):
        for e in (1, 2, 3):
            modulus = p**e
            n = modulus*(p*p+1)
            m = n//p
            limit = min(n, 4*p*p+7)
            length = (limit+p-1)//p
            good = [(-1)**k*comb(m-1, k)%modulus == 1 for k in range(length)]
            passed = 0
            for x in range(limit):
                direct = (-1)**x*comb(n-1, x)%modulus
                assert direct == (-1)**(x//p)*comb(m-1, x//p)%modulus
                passed += direct == 1
                comparisons += 1
                wrapped += x >= p*p
            assert passed <= p*sum(good)
            for h in range(1, p):
                positions = [k for k in range(length-h) if good[k] and good[k+h]]
                assert len(positions) <= (h-1)*((length+p-1)//p)
                for k in positions:
                    difference = prod(k+i-m for i in range(1, h+1))-prod(k+i for i in range(1, h+1))
                    assert difference % (m*p) == 0
                    paired += 1
                roots += 1
            for d in range(2, p+1):
                windows = [sum(good[max(0, j-d+1):j+1]) for j in range(length+d-1)]
                second = sum(c*c for c in windows)
                ceiling = d*sum(good)+((length+p-1)//p)*d*(d-1)*(d-2)//3
                assert sum(windows) == d*sum(good)
                assert sum(windows)**2 <= second*len(windows) and second <= ceiling
    assert wrapped and paired
    print("Direct residues, indices >= p², gap sets, passing pairs",
          comparisons, wrapped, roots, paired)


def selection_controls():
    # Hypergeometric thinning and a shuffled scan with unequal composite work.
    for m in range(1, 9):
        subsets = list(combinations(range(8), m))
        for k in range(9):
            fail = sum(min(indices) >= k for indices in subsets)
            assert Fraction(fail, len(subsets)) <= Fraction(8-m, 8)**k
    ranks = list(permutations(range(6)))
    charges = (TRIALS, 2, 4, 1, 1, 1)
    extra = sum(c-1 for c in charges[1:])
    for cap in range(TRIALS, 20):
        wins = sum(sum(charges[i] for i in order[:order.index(0)+1]) <= cap for order in ranks)
        lower = Fraction(min(6, cap-TRIALS+1)-extra, 6)
        assert Fraction(wins, len(ranks)) >= lower
    print("Sampling comparisons, permutations, budgets", 72, len(ranks), 20-TRIALS)


if __name__ == "__main__":
    arithmetic_controls()
    selection_controls()
    fixed_price()
    with localcontext() as context:
        context.prec = 55
        increasing_width()
