"""One extra anchor bit: rigorous proposal bounds and masked-twin controls."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb

from prime_norm_half_aliasloss import TWIN, large_sieve
from prime_norm_half_rounds import EXTRA, K_BITS, L, LOSS, PAIR, U, V


def no_bits(n):
    v = n*V/L
    assert v < F(1, 2)
    return (1-(1-2*v)**2+2*n*TWIN)/2


def coefficients(n, refined):
    u, v = n*U/L, n*V/L
    assert v < F(1, 2)
    pairs = n*(n-1)*PAIR/L**2
    both = 4*pairs+2*n*TWIN
    # A checksum admits the stronger overlap coefficient.
    overlap = (1 if refined else F(2, 3))*u*pairs/2
    constant = u-pairs/2-LOSS-3*n*EXTRA/L-n*TWIN
    linear = u*(1-u)+overlap
    square = -(1-u)*both/4-overlap
    return constant, linear, square


def net(n, p, refined=True):
    assert F(4, 5) <= p <= 1
    a, b, c = coefficients(n, refined)
    return a+p*(b+p*c)


def optimize(n):
    _, b, c = coefficients(n, True)
    assert c < 0
    p = -b/(2*c)
    assert F(4, 5) < p < 1
    return p, net(n, p)


def omitted_eighth(n):
    """One common omitted block, averaged over the eight equally likely choices."""
    assert n % 8 == 0
    length = n//8
    x = n*U/L
    pairs = n*(n-1)*PAIR/L**2
    both = 4*pairs+2*n*TWIN
    same = 4*n*(length-1)*PAIR/L**2+2*n*TWIN
    gross = x-(1-x/8)*pairs/2+(1-x)*(7*x/8-3*both/16)-same/32
    return gross-LOSS-3*n*EXTRA/L-n*TWIN


def blocks():
    # For z>=4 the lower bound using just the retained pair count
    # has increasing slack. At z<=3 enumerate all multiplicity patterns.
    from itertools import combinations_with_replacement

    checks = 0
    for z in range(7):
        for locations in combinations_with_replacement(range(8), z):
            kept = [z-locations.count(j) for j in range(8)]
            same = sum(comb(z-v, 2) for v in kept)
            pairs = sum(comb(v, 2) for v in kept)
            useful = sum(v in (1, 2) for v in kept)
            slack = useful-7*z+pairs
            assert pairs == 6*comb(z, 2)+same
            assert slack >= 0 and useful+slack >= z-same
            checks += 1
    assert omitted_eighth(3_689_544) < F(".5") < omitted_eighth(3_689_552)
    print("block counts", checks)
    for n in (3_670_016, 3_689_552, 3_702_784, 3_720_504):
        print("width, blinded ceiling and single block floor",
              n, float(no_bits(n)), float(omitted_eighth(n)))


def thresholds():
    low, high = 3_000_000, int(L/(2*V))
    while high-low > 1:
        n = (low+high)//2
        if no_bits(n) < F(1, 2):
            low = n
        else:
            high = n
    assert no_bits(low) < F(1, 2) <= no_bits(high)
    print("last passing negative comparison", low)
    for n in (7*L//4, 3_686_400, 3_720_508, low):
        p, optimum = optimize(n)
        print("width", n, "upper, crude and refined 7/8, 27/32, maximizing p and floor",
              *(float(x) for x in (no_bits(n), net(n, F(7, 8), False),
                                   net(n, F(7, 8)), net(n, F(27, 32)), p, optimum)))
        for mask_bits, numerators in ((3, range(7, 9)), (5, range(26, 33))):
            choices = [(net(n, F(x, 2**mask_bits)), x) for x in numerators]
            best, chosen = max(choices)
            assert best <= optimum
            print("best numerator", mask_bits, chosen)
    assert no_bits(7*L//4) < F(".499873")
    assert net(7*L//4, F(27, 32)) > F(".5")
    assert net(3_720_508, F(27, 32)) > F(".50269")
    for n in (7*L//4, 3_720_508):
        seed = 5*(22+1+1)
        stream = (3*K_BITS-32+seed+7)//8
        remaining = (365-75)*86400-10_800-F(3*n, 1000)-2*546_863_877*F(".0066899224")
        print("inputs, label positions, charged reads, calendar", stream, 2*n, 3*n,
              int(remaining-80-2*761_534_917*F(".001")), int(remaining-16))


def useful_probability(z, p):
    if z == 0:
        return F(0)
    if z < 4:
        return z*p-comb(z, 2)*p*p
    return F(0)


def rational_laws():
    """A slope law is supported on zero and two unordered counts of high completions."""
    atoms = [(x, y) for x in range(6) for y in range(x, 6) if x+y]
    checked = 0
    for p in (F(4, 5), F(27, 32), F(7, 8), F(1)):
        for z in range(26):
            c = useful_probability(z, p)
            lower = p*z-p*p*comb(z, 2)
            assert c >= lower and 2*c-lower >= p*(1-p)*z
            assert (z if z >= 3 else int(z == 2)) <= comb(z, 2)
            assert comb(z, 2)-z >= 2 or z < 4
        for mean, share in product((F(1, 3), F(49, 100), F(1, 2)), (F(0), F(1, 4), F(1, 2))):
            for one, two in combinations(atoms, 2):
                law = [(mean*2*w/(x+y), x, y) for (x, y), w in zip((one, two), (share, 1-share))]
                empty = 1-sum(w for w, x, y in law)
                assert empty >= 0
                a = e = f = c = both = F(0)
                for w, x, y in law:
                    a += w*(int(1 <= x <= 2)+int(1 <= y <= 2))/2
                    e += w*(int(x in (0, 3))+int(y in (0, 3)))/2
                    f += w*(comb(x, 2)+comb(y, 2))
                    c += w*useful_probability(x+y, p)
                    both += w*(x+y)*(x+y-1)
                r = mean-a
                d = f/2-r
                upper_slack = c-2*p*mean+p*p*both/2
                assert d >= 0 and empty+e >= 1-mean+r-d/2
                assert upper_slack >= 0 and c+upper_slack >= 2*mean*p*(1-p)
                bound = mean-(1-mean*p*(1-p))*f/2+(1-mean)*(2*p*mean-p*p*both/2)/2
                actual = a+(empty+e)*c/2
                assert actual >= bound
                checked += 1
    print("rational conditional laws", checked)


def adverse():
    # On a slope of mass 1/8 both completions have two hits with probability
    # 1/4 and neither has a hit otherwise. On the other slopes one hits once.
    p = F(7, 8)
    fallthrough = F(3, 4), F(1, 2)
    b = (4*p*(1-p)**3+6*p*p*(1-p)**2)/4, p
    weights = (F(1, 8), F(7, 8))
    joint = sum(w*x*y for w, x, y in zip(weights, fallthrough, b))
    naive = sum(w*x for w, x in zip(weights, fallthrough))*sum(w*y for w, y in zip(weights, b))
    assert joint < naive
    print("adverse fallback times B", float(joint), float(naive))


if __name__ == "__main__":
    large_sieve()
    blocks()
    thresholds()
    rational_laws()
    adverse()
