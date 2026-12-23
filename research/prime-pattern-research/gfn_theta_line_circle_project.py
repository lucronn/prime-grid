"""Mixed-slot harmonic bound and low binary digits of a local circle moment."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import factorial, isqrt, perm, prod

from gfn_theta_line_circle_cofactor import (
    EXTRA, LOG_LOW, N, SINGLE, SLOPE, T, Y, estimate,
    exp_upper, log_upper, net, up,
)
from gfn_theta_line_circle_pick import representations
from gfn_theta_line_linear import FLOOR, rate, walk
from structure import primes_through


B = T//2
MASS = SLOPE*B


@cache
def worst(length):
    """Each prefix conductor and each residue-class ceiling increase with q."""
    return estimate(SINGLE[len(SINGLE)-length:], True)


@cache
def partitions(sizes):
    """Sum products of reciprocal bounds by number of distinct witness ranks."""
    if not sizes:
        return (F(1),)
    totals = [F(0)]*(len(sizes)+1)
    for mask in range(1 << (len(sizes)-1)):
        marked = sizes[0]
        rest = []
        for i, size in enumerate(sizes[1:]):
            if (mask >> i) & 1:
                marked += size
            else:
                rest.append(size)
        bound = worst(marked)[0]
        for blocks, weight in enumerate(partitions(tuple(rest))):
            totals[blocks+1] += weight*bound
    return tuple(totals)


def collision(sizes, bins):
    width, rem = divmod(N, bins)
    assert rem == 0
    total = F(0)
    for t, weight in enumerate(partitions(sizes)):
        if 2 <= t <= width:
            total += weight*bins*perm(width, t)*factorial(t)/MASS**t
    return up(total*EXTRA)


def group_bounds():
    for groups in range(2, 11):
        sizes = tuple(sorted(len(SINGLE[j::groups]) for j in range(groups)))
        debit = worst(10)[3]+sum(worst(k)[4] for k in sizes)
        for power in range(1, 24):
            bins = 2**power
            pairs = collision(sizes, bins)
            score = net(D(".99"), debit+pairs)
            if score >= FLOOR:
                break
        assert score >= FLOOR and net(D(".99"), debit+collision(sizes, bins//2)) < FLOOR
        if groups == 2:
            assert bins <= 2048
        print("Groups, max fields, bins, collision, score",
              groups, max(sizes)+2, bins, float(pairs), round(score, 10))


def split_log(low, high):
    """Upper log of the split-prime reciprocal product between two bit lengths."""
    assert 25 <= low <= high
    eta_low = 1/(2*(low*LOG_LOW)**2)
    eta_high = 1/(2*(high*LOG_LOW)**2)
    ratio = F(1782*high, 1781*low)*(1+eta_high)/(1-eta_low)
    signed = F("6.4")/(low*LOG_LOW) + F(7, 2**min(32, low//2))
    return up((log_upper(ratio)+signed)/2)


def conditional(k):
    u = B//(3*k)
    assert k*u < B and B+B//3 < 332_192_808
    harmonic = split_log(25, u)
    residual = exp_upper(split_log(u, B))
    total = F(0)
    for t in range(k):
        slack = F(2*B, 2*B-t*u)**2
        missing = F(Y, Y-1)**(2*t)
        remaining = 1 if t == k-1 else residual
        total += slack*missing*remaining*harmonic**t/factorial(t)
    return up(total)


def gaussian_bounds():
    log_c = split_log(25, B)
    c = exp_upper(log_c)
    assert c < 2234 and log_c < 8
    square = up(N*(F(1, 2**64)+F(1, Y**2)+F(1, 2**191)
                   + EXTRA*c*(1+F(1, Y))/(Y*SLOPE*(B-64))))
    print("Gaussian C, square", float(c), float(square))
    weights = []
    for k in range(1, 8):
        z = F(k, 8)
        thin = up(exp_upper(z*log_c + F(1, Y))/z**k)
        conditioned = conditional(k)
        weights.append((c, thin, conditioned))
        print("k, thinning, conditioning", k, float(thin), float(conditioned))
    for r in range(4, 8):
        errors = []
        for arm in range(3):
            mass = sum(2**j*w[arm] for j, w in enumerate(weights[:r]))
            errors.append(up(2*N*EXTRA*mass/MASS**2))
        floors = [net(D(".99"), square+error) for error in errors]
        for rho in (D(1), D(".99")):
            mean = N*rate(25, rho)
            grouped = net(rho, square+errors[-1])+(-mean).exp()-(-mean+D(".17")*mean**2).exp()
            assert (grouped >= FLOOR) == (r <= 5)
            print("Bits, rho, conditioned all, adaptive", r, rho,
                  round(net(rho, square+errors[-1]), 10), round(grouped, 10))
        assert [p >= FLOOR for p in floors] == [r <= 4, r <= 5, r <= 6]
        print("Errors", *(float(x) for x in errors))


def check_partitions():
    # Direct assignment of ranks to each group, allowing arbitrary coincidences.
    for sizes in ((5, 5), (3, 3, 4), (2, 2, 3, 3), (2,)*5):
        for width in (1, 2, 4):
            totals = F(0)
            for assignment in product(range(width), repeat=len(sizes)):
                groups = set(assignment)
                if len(groups) < 2:
                    continue
                widths = [sum(size for rank, size in zip(assignment, sizes) if rank == j)
                          for j in groups]
                totals += prod(worst(s)[0] for s in widths)*factorial(len(widths))/MASS**len(widths)
            assert up(EXTRA*totals*(N//width)) == collision(sizes, N//width)
    checked = correct = 0
    for groups, width in ((2, 4), (3, 3), (4, 3)):
        for masks in product(range(1 << width), repeat=groups):
            occupied = all(masks)
            unambiguous = len(set(masks)) == 1 and masks[0].bit_count() == 1
            aliases = any(len(set(indices)) >= 2 for indices in product(*(
                [j for j in range(width) if mask >> j & 1] for mask in masks)))
            assert aliases == (occupied and not unambiguous)
            if unambiguous:
                assert sum(j for j in range(width) if masks[0] >> j & 1) == masks[0].bit_length()-1
                correct += 1
            checked += 1
    print("Mask tuples, unambiguous", checked, correct)


def mixed_denominator():
    primes = (5, 7, 11, 13)
    checked = 0
    for tags in product(range(4), repeat=len(primes)):
        for limit in (37, 101):
            density = F(0)
            for size in range(len(primes)+1):
                for positions in combinations(range(len(primes)), size):
                    if prod(primes[j] for j in positions) <= limit:
                        density += prod(F(tags[j].bit_count(), primes[j]-tags[j].bit_count())
                                        for j in positions)
            allowed = []
            for mask in (1, 2):
                values = [1]
                for p, tag in zip(primes, tags):
                    if tag & mask:
                        for v in values.copy():
                            while v*p <= limit:
                                v *= p
                                values.append(v)
                allowed.append(values)
            pairs = sum(F(1, a*b) for a in allowed[0] for b in allowed[1] if a*b <= limit)
            assert pairs <= density
            checked += 1
    print("Mixed denominators", checked)


def terminal(counts):
    return sum(i*count for i, count in enumerate(counts)) % len(counts)


def local_checks():
    checked = passed = lost = 0
    for width, alphabet in ((4, (0, 1, 2, 4, 8)), (8, (0, 1, 2, 8))):
        for counts in product(alphabet, repeat=width):
            labels = [i for i, a in enumerate(counts) if a == 1]
            assert sum(counts) % 2 == len(labels) % 2
            if not labels:
                continue
            hazard = any(i != j and j*a % width for i in labels for j, a in enumerate(counts))
            found = sum(counts) % 2 and terminal(counts) in labels
            if not hazard:
                assert len(labels) == 1 and found
                passed += 1
            lost += not found
            checked += 1
    assert lost and passed
    print("Nonempty label boards, clean boards, failures outside guarantee", checked, passed, lost)
    # At r=5 the 18 parity requests apply to blocks of 32. The all-even path
    # implicitly selects the final block. Compare to the exact tree walker.
    trees = 0
    for depth in range(1, 5):
        blocks = 1 << depth
        sizes = [1 << j for j in range(depth-1, -1, -1)]+[1]
        for parity in range(1 << blocks):
            result, calls, visits = walk(parity, sizes)
            start = 0
            any_odd = False
            for length in sizes:
                any_odd |= bool((parity >> start & ((1 << length)-1)).bit_count() % 2)
                start += length
            assert result == any_odd and calls <= depth and visits < blocks
            trees += 1
    print("Parity trees", trees)


def literal_checks():
    primes = primes_through(512)
    clean = dirty = square = primes_seen = 0
    for start in (5, 65_525):
        grid = []
        for n in range(start, start+12*512, 12):
            # Count positive odd-even pairs independently of any factor information.
            count = 0
            for x in range(1, isqrt(n)+1, 2):
                y = isqrt(n-x*x)
                count += y > 0 and y % 2 == 0 and x*x+y*y == n
            divisors = [p for p in primes if p*p <= n and n % p == 0]
            prime = not divisors
            primes_seen += prime
            if count and any(n % (p*p) == 0 for p in divisors):
                square += 1
                continue
            assert count % 2 == prime
            grid.append((count, prime))
        for width in (2, 4, 8, 16):
            for i in range(0, len(grid)-width+1, width):
                block = grid[i:i+width]
                counts = [a for a, _ in block]
                labels = [j for j, (_, p) in enumerate(block) if p]
                if not labels:
                    assert sum(counts) % 2 == 0
                    continue
                hazard = any(j != h and j*a % width for h in labels for j, a in enumerate(counts))
                if hazard:
                    dirty += 1
                else:
                    assert sum(counts) % 2 and terminal(counts) in labels
                    clean += 1
    assert clean and dirty and square
    print("Literal prime labels, square debits, clean and dirty positive blocks",
          primes_seen, square, clean, dirty)
    # At k=3 and a cutoff of eight, one small split factor can leave two more.
    example = 2405
    split = [p for p in primes if example % p == 0]
    assert example % 12 == 5 and split == [5, 13, 37] and prod(split) == example
    assert sum(p <= 8 for p in split) == 1 and all(p % 4 == 1 for p in split)
    # A nonsquarefree composite can give odd ordinary counts in both fields.
    square_hit = 17*11**2
    assert square_hit % 12 == 5 and square_hit % 8 == 1
    assert representations(square_hit, (1, 0, 1)) == 8
    assert representations(square_hit, (1, 0, 2)) == 12


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        group_bounds()
        gaussian_bounds()
    check_partitions()
    mixed_denominator()
    local_checks()
    literal_checks()
