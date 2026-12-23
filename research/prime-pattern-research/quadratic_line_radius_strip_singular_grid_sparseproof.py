"""Short traces in wide dyadic cells. No target candidate is constructed."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, exp, factorial, gcd, log, log1p, prod, sqrt

from flint import arb, fmpz

from quadratic_line_radius_strip_riesel import half_ladder
from structure import primes_through


H0 = 332_192_807
W = 1024
TAGS = (1, 5, 13, 17, 25, 29)
MULTIPLIERS = (10_900_583, 10_901_183, 10_902_209, 10_902_473, 10_905_989)
SQUARE = .0066899224
DAY = 86400


def tag_start(d, tag):
    """One odd residue of b modulo 18 produces this representative modulo 36."""
    residue = (tag-1)*pow(2, 1-d, 9) % 9
    start = residue if residue % 2 else residue+9
    assert (start*pow(2, d-1, 36)+1) % 36 == tag
    return start


def double(x, count, n):
    for _ in range(count):
        x = (x*x-2) % n
    return x


def negative_trace(x, count, n):
    """The replay stores -V, including through the two odd short powers."""
    for _ in range(count):
        x = (2-pow(x, 2, n)) % n
    return x


def together(x, a, b, n, replay):
    """Share the initial square and use a difference of squares in the replay."""
    first = (x*x-2) % n
    answer = []
    squares, products, linears = 1, 0, 1
    for exponent in (a, b):
        low, high = x, first
        for bit in bin(exponent)[3:]:
            if replay:
                left, right = low*low % n, high*high % n
                twice = (left+right-(low-high)**2) % n
                middle = (twice+(twice % 2)*n)//2-x
                even = left if bit == "0" else right
                squares += 3
                linears += 7
            else:
                middle = low*high-x
                even = (low if bit == "0" else high)**2 % n
                squares += 1
                products += 1
                linears += 2
            low, high = ((even-2, middle) if bit == "0" else (middle, even-2))
            low, high = low % n, high % n
        answer.append(low)
    bits = a.bit_length()+b.bit_length()-2
    assert squares+2*products == 1+3*bits
    assert linears == 1+(7 if replay else 2)*bits
    return answer


def small(widths, gap):
    stats = Counter()
    wheel = prod(primes_through(31))
    for width in widths:
        for k in range(3*width+gap, 3*width+gap+4):
            d = k-width
            D = 1 << d
            direct = set()
            for tag in TAGS:
                for b in range(tag_start(d, tag), 1 << width, 18):
                    assert b not in direct
                    direct.add(b)
                    w = b*D//2+1
                    H = 2*k+3
                    n = (1 << H)-w*w
                    a = (1 << (2*width+5))-b*b
                    c = a*D//4-b
                    assert n == c*D-1 and n % 24 == 7 and w % 36 == tag
                    assert 32*n > 31 << H
                    assert min(c % D, -c % D) >= (c-1)//(D-1)
                    prime = bool(fmpz(n).is_prime())
                    single = half_ladder(d, c, n)
                    assert (single == 0) == prime
                    for replay in (False, True):
                        chain = negative_trace if replay else double
                        common = chain(-4 if replay else 4, d-1, n)
                        left, right = together(common, a, b, n, replay)
                        left = chain(left, d-2, n)
                        assert ((left+right) % n == 0) == prime
                        assert ((left-right) % n != 0) or not prime
                    stats["tests"] += 1
                    stats["primes"] += prime
                    stats["wrong sign errors"] += ((left-right) % n == 0) != prime
                    if gcd(n, wheel) == 1:
                        stats["screened"] += 1
                        stats["screened primes"] += prime
            assert direct == {b for b in range(1, 1 << width, 2) if (b*D//2+1) % 3}
    assert stats["wrong sign errors"] >= stats["primes"] > 0
    print("Widths, controls", widths, dict(stats))


def supply():
    # Rosser--Schoenfeld product at 2^45, with a deliberately weaker floor.
    x = 45*arb(2).log()
    assert (1-1/x**2)/(arb.const_euler().exp()*x) > arb(".0175")
    assert -(3*arb(".0175")).log()*2 < 6
    density = Q(3, 4)*Q(3*175, 10000)**2-Q(6**22, factorial(22))
    # At most 2^(46*j) endpoint errors at order j.
    count = (1 << W)//18
    certified = count*density-(1 << (46*21+1))
    assert certified > 1 << 1010
    print("Uniform density before endpoint error, certified bits", float(density),
          int(certified).bit_length()-1)
    log2 = arb(2).log()
    threshold = 99_999_999*arb(10).log()/log2
    assert H0-1 < threshold < H0+arb(31/32).log()/log2
    assert H0*log2 < 100_000_000*arb(10).log()
    print("Minimum log2 size and guaranteed bit margin", threshold,
          H0+arb(31/32).log()/log2-threshold)
    heights = {shift: [] for shift in (0, 1 << 27)}
    for shift, group in heights.items():
        for q in MULTIPLIERS:
            for base in (61, 67):
                n = base*q+shift
                d = (n-1)//2-W
                assert d >= max(32, 2*W+7, n//3+2)
                assert len({tag_start(d, t) for t in TAGS}) == 6
                group.append(n+2)
    assert H0-2 < min(heights[0])
    return [H0]+[h for group in heights.values() for h in (min(group), max(group))]


def local_constant():
    L = log(1+sqrt(2))/sqrt(2)
    correction = 1.0
    for p in primes_through(65536):
        if p >= 5:
            chi = 1 if p % 8 in (1, 7) else -1
            correction *= 1-chi/((p-1)*(p-chi))
    return 9*correction/(4*L)


def costs(H, linear):
    k = (H-3)//2
    d = k-W
    bits = 3*W+3
    # a<2^(2W+5), b<2^W.
    squares = 2*d-2+3*bits
    first = (SQUARE*squares+linear*(2*d-1+2*bits))/DAY
    replay = (SQUARE*squares+linear*(2*d-1+7*bits))/DAY
    old_bits = H-d-1
    # The half-trace identity T_(2i+1)=(T_(i+1)-T_i)^2+1 uses two squares per bit.
    single = (SQUARE*(2*old_bits+d-2)+linear*(4*old_bits+2*(d-2)))/DAY
    return first, replay, single


def model(heights):
    constant = local_constant()
    print("Heuristic singular constant", constant)
    for H in heights:
        for linear in (0, .001):
            first, replay, single = costs(H, linear)
            print("H, linear, primary, both, earlier single ladder",
                  H, linear, first, first+replay, single)
    for bits in (25, 36, 45):
        log_bound = bits*log(2)
        active = (1 << (bits-1))*sum(factorial(i)/log_bound**(i+1) for i in range(4))
        wheel = exp(-.5772156649015329)/log_bound
        survive = constant*wheel
        for H in (heights[0], heights[-1]):
            probability = 1/(wheel*H*log(2))
            trials = ceil(log(.5)/log1p(-probability))
            slots = 1 << ceil(log(1.25*trials/survive, 2))
            assert slots <= 1 << 28
            visits = slots*.001
            generation = (1 << (bits-1))*1e-8
            marking = (6*slots+2*active)*5e-8
            print("TF, H, active, survival, probability, trials, slots, table GiB",
                  bits, H, active, survive, probability, trials, slots, 24*active/2**30)
            setups = [10*DAY+visits]
            if bits == 45:
                print("Generation/marking/visits days, 10/30-day active budget us",
                      generation/DAY, marking/DAY, visits/DAY,
                      [(days*DAY-generation-marking-visits)*1e6/active for days in (10, 30)])
                setups = [days*DAY for days in (10, 30)]
                setups.extend(generation+marking+visits+active*price*1e-6
                              for price in (10, 100))
            for setup in setups:
                for linear in (0, .001):
                    first, replay, _ = costs(H, linear)
                    years = (75+setup/DAY+trials*first+replay)/365.25
                    allowed = max(0, int((290-setup/DAY-replay)//first))
                    required = 1-2**(-1/allowed) if allowed else None
                    print("Sieve days, linear, median years, attempts, minimum p",
                          setup/DAY, linear, years, allowed, required)


if __name__ == "__main__":
    small(range(2, 7), 7)
    small(range(7, 9), 10)
    model(supply())
