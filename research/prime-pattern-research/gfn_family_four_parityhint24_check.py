"""Independent rational bounds for a joint parity hint, with small syndrome controls."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import ceil, comb, floor, gcd
from operator import xor


SIZES = (2**20, 2**19, 2**17, 2**16)
N = sum(SIZES)
P = F(445, 10**9)
C = 256
T = 405_946_879_917 << 22
SCALE = 10**48


def syndrome(mask):
    return reduce(xor, (i for i in range(mask.bit_length()) if mask >> i & 1), 0)


def adjust(mask):
    return mask ^ (1 << syndrome(mask))


def local_checks():
    classes = identities = 0
    for m in (2, 4, 8):
        assert adjust(0) == 1 and adjust(1) == 0
        for background in range(1 << m):
            answers = [adjust(background ^ (1 << i)) for i in range(m)]
            counts = Counter(answers)
            check = syndrome(background)
            assert all(syndrome(a) == 0 for a in answers)
            if check:
                assert set(counts.values()) == {2}
                assert all(answers[i] == answers[i ^ check] for i in range(m))
            else:
                assert counts == {background: m}
            classes += 1
        for i in range(m):
            # Enumerate the XOR on the other labels with Bernoulli(1/4) parities.
            law = Counter()
            for mask in range(1 << m):
                if not mask >> i & 1:
                    law[syndrome(mask)] += F(3**(m-1-mask.bit_count()), 4**(m-1))
            assert sum(law.values()) == 1
            half = F(1, 2)
            for y in range(m):
                total = F(0)
                for w in range(m):
                    # Remove the known label i from the negative half of a character.
                    negative = m//2-((i & w).bit_count() % 2) if w else 0
                    total += (-1)**((y & w).bit_count() % 2)*half**negative
                assert law[y] == total/m
                assert law[y] <= F(1, m)+half**(m//2-1)
                identities += 1
            # Two chunks. A raw odd row becomes zero only if the other XOR is zero.
            odd_added = F(1, 4)*law[0]
            even_kept = F(3, 4)*(1-law[i])
            actual = (odd_added+even_kept)**2-even_kept**2
            assert actual <= (odd_added+F(3, 4))**2-F(3, 4)**2
    print("Checked backgrounds and Walsh probabilities", classes, identities)


def parity_interval():
    """At q=Pr(even), (2q-1)^128=2P. Use an integer bisection."""
    left, right = SCALE//2, SCALE
    threshold = 2*P*SCALE**(C//2)
    while right-left > 1:
        mid = (left+right)//2
        if (2*mid-SCALE)**(C//2) <= threshold:
            left = mid
        else:
            right = mid
    assert (2*left-SCALE)**128 <= threshold < (2*right-SCALE)**128
    return F(left, SCALE), F(right, SCALE)


def down_power(base, n):
    """Repeated squaring rounded down at 48 decimal places."""
    a, b = SCALE, floor(base*SCALE)
    assert 0 < b <= SCALE and n >= 0
    while n:
        if n & 1:
            a = a*b//SCALE
        n >>= 1
        b = b*b//SCALE
    return F(a, SCALE)


def success():
    assert N == 1_769_472
    q0, q1 = parity_interval()
    raw0, raw1 = down_power(q0, C), ceil(q1**C*SCALE)/F(SCALE)
    assert P < raw0 < raw1 < 1
    # An exact Poisson winner is always raw-zero. Count 1..8 raw rows
    # jointly with a nonempty set of winners, avoiding a second union bound.
    gross = F(0)
    for k in range(1, 9):
        mass = raw0**k-(raw0-P)**k
        gross += comb(N, k)*mass*down_power(1-raw1, N-k)
    # e<11/4 implies h>1/20. For every nontrivial character the
    # characteristic function of the other-label XOR is <=exp(-(m-2)h).
    assert 2*P*F(11, 4)**13 < 1 and 2**((min(SIZES)-2)//20) > SCALE
    missing = additions = F()
    for m in SIZES:
        d = F(1, m)+F(1, SCALE)
        missing += m*P*C*d
        # At least one odd bit had to be corrected. Expand with all originally
        # even bits granted free preservation, since the subtraction alone
        # would count losses at those bits as a negative addition.
        stay_or_gain = q1+(1-q0)*d
        additions += m*(ceil(stay_or_gain**C*SCALE)/F(SCALE)-raw0)
    # Both laws assign >=1-N/(2t) to no hits and >=1/(2t)-256(N-1)/(2t)^2
    # to each singleton. Ignore every common multiple-hit outcome.
    coupling = F(256*N*(N-1), 4*(T-1))
    overshoot = F(N*C, 2*T)
    vari = F(874093, 10**6)*4_093_353
    stock = vari/(vari+(1_844_326-N+1)**2)+F(1, 10**10)
    lower = gross-missing-additions-coupling-overshoot-stock
    print("Raw zero mean bracket", float(N*raw0), float(N*raw1))
    print("Gross floor, missing, additions, coupling, overshoot, stock",
          *(float(x) for x in (gross, missing, additions, coupling, overshoot, stock)))
    print("Success floor rounded down at 1e-12", floor(lower*10**12))
    assert lower > F(54, 100)


def positions():
    # Each completed period allows only A positions. With j from zero,
    # t_j >= T+W floor(j/A) >= W/A (b+j), b=A(T-W)/W.
    wheel = 3*5*7*11*13
    allowed = sum(gcd((1 << 24)*t+1, wheel) == 1 for t in range(wheel))
    assert (wheel, allowed) == (15015, 5760)
    b = F(allowed*(T-wheel), wheel)
    exponent = 2*wheel//allowed
    count = ceil((b-1)*((2*P)**(-exponent)-1))
    plain = ceil((T-1)*((2*P)**-2-1))
    assert count > plain > 2*10**30
    seconds = 31_557_600-8*(332_192_639*F(5, 1000)+3*F("32.214769"))-F("2916162.38575408310")
    print("All-integer and 15015-wheel minimum gate counts", plain, count)
    print("Remaining seconds, implied positions per second", float(seconds), floor(count/seconds))
    assert 0 < seconds < 15_352_959


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    local_checks()
    success()
    positions()
