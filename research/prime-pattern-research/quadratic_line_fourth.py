"""Fourth powers, positive theta counts and the finite binary-query budget."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from character import jacobi
from cycle_bit import SQUARE_SECONDS
from quadratic_line_content_theta import lines as coefficient_lines
from quadratic_line_cubes import BAND, B, INDEX_BITS, U, W, first_term
from quadratic_line_masks import lines as old_lines
from quadratic_line_start import K_BITS
from quadratic_section import affine_box, solve_h
from quadratic_theta_block import theta
from structure import primes_through


def factor(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def square(n):
    return isqrt(n)**2 == n


def flag(factors):
    residues = [e for _, e in factors if e % 4]
    return len(residues) == 1 and residues[0] % 8 in (1, 3)


def divisor_checks(n, factors, stats):
    divisors = [(1, True)]
    count = 1
    for p, e in factors:
        allocations = sum(e-i-j+1 for i in range(e+1) for j in range(e+1-i))
        assert allocations == comb(e+3, 3)
        count *= allocations
        divisors = [(d*p**j, allowed and j % 4 < 2)
                    for d, allowed in divisors for j in range(e+1)]
    stats["labels"] += 1
    if square(n):
        stats["squares"] += 1
        return
    assert count % 4 == 0
    target = flag(factors)
    assert count//4 % 2 == target
    pairs = [d for d, _ in divisors if d*d < n]
    assert sum(square(gcd(d, n//d)) for d in pairs) % 2 == target
    stats["pairs"] += len(pairs)
    if n % 3 == 2:
        assert sum(eligible and d % 3 == 2 for d, eligible in divisors) % 2 == target
        stats["oriented"] += 1
    prime = len(pairs) == 1
    stats["primes"] += prime
    stats["ordinary errors"] += len(pairs) % 2 != prime
    stats["corrected errors"] += target != prime
    if target and not prime and len(factors) > 1:
        assert any(e >= 4 for _, e in factors)
        stats["mixed false marks"] += 1


def divisor_replay():
    stats = Counter()
    for bases, width in (((2, 5), 13), ((7, 17, 23), 5)):
        for powers in product(range(width), repeat=len(bases)):
            factors = [(p, e) for p, e in zip(bases, powers) if e]
            divisor_checks(prod(p**e for p, e in factors), factors, stats)
    assert stats["mixed false marks"]
    print("Synthetic", dict(stats))
    raw, kept = Counter(), Counter()
    for _, line in old_lines():
        for n, screened, prime in line:
            factors = factor(n)
            assert bool(fmpz(n).is_prime()) == prime
            divisor_checks(n, factors, raw)
            if screened:
                divisor_checks(n, factors, kept)
    print("Quartic raw, kept", dict(raw), dict(kept))
    stats = Counter()
    for k in (12, 18, 24):
        a = 2*4**k-1
        z = 7*2**(3*k//4)
        t0 = first_term(z)
        count = 1+((4**k//2-1)//z-t0)//18
        period = 1 << (count.bit_length()-1)
        for i in (*range(32), *range(period-32, period)):
            d = z*(t0+18*i)
            n = a*a-2*d*d
            divisor_checks(n, factor(n), stats)
            stats["imprimitive"] += gcd(a, d) > 1
    print("Long line", dict(stats))


def positive_replay():
    stats = Counter()
    for a in range(7, 256, 8):
        for d in range(8, isqrt((a*a-1)//2)+1, 8):
            n = a*a-2*d*d
            if square(n):
                continue
            factors = factor(n)
            points = theta(n)
            target = flag(factors)
            corrected = [(x, y) for x, y in points if square(gcd(x, y))]
            assert len(corrected) % 2 == target
            assert len(points) % 2 == prod(e+1 for _, e in factors)//2 % 2
            g = gcd(a, d)
            if all(p % 8 in (1, 7) for p, _ in factors):
                sign = jacobi(-2, a//g)
                assert all((-1)**y == sign for _, y in points)
                stats["sign tests"] += 1
            if g == 1:
                assert all(y % 2 for _, y in points)
            if fmpz(n).is_prime():
                assert len(points) == 1 and target and points[0][1] % 2
                stats["primes"] += 1
            stats["wrong odd only"] += any(y % 2 == 0 for _, y in points)
            stats["imprimitive"] += g > 1
            stats["positive pairs"] += len(points)
            stats["ordinary errors"] += len(points) % 2 != bool(fmpz(n).is_prime())
            stats["marked composites"] += target and not fmpz(n).is_prime()
            stats["labels"] += 1
    assert stats["wrong odd only"]
    print("Positive forms", dict(stats))


def form_points(n, coefficient):
    points = set()
    for y in range(isqrt(n//coefficient)+1):
        x = isqrt(n-coefficient*y*y)
        if x*x+coefficient*y*y == n:
            points.update(product({-x, x}, {-y, y}))
    return points


def sign_checks():
    stats = Counter()
    for a in range(1, 128, 2):
        for d in range(2, isqrt((a*a-1)//2)+1, 2):
            n = a*a-2*d*d
            if square(n):
                continue
            g = gcd(a, d)
            sign = jacobi(-2, a//g)
            residue = (-1)**((n-1)//8)
            points = theta(n)
            stats["inputs"] += 1
            stats["represented"] += bool(points)
            for x, y in points:
                h = gcd(x, y)
                content = jacobi(2, h)
                assert (-1)**y == residue*content*sign
                stats["points"] += 1
                stats["square content"] += square(h)
                stats["missing residue"] += residue < 0
                stats["missing content"] += content < 0
                stats["missing gcd"] += sign != jacobi(-2, a)
    print("General sign law", dict(stats))


def cofactor_checks():
    stats = Counter()
    modulus = 2**13
    for p, w, r in product((7, 17, 23, 31), range(1, 129, 2), (1, 3)):
        n = p**r*w**4
        if not flag(factor(n)):
            continue
        reduced = n*pow(w, -4, modulus) % modulus
        recovered = pow(reduced, pow(r, -1, modulus//4), modulus)
        assert recovered == p
        stats["marked"] += 1
        stats["shared"] += w % p == 0
        stats["wrong exponent"] += pow(reduced, pow(4-r, -1, modulus//4), modulus) != p
    assert stats["shared"] and stats["wrong exponent"]
    print("Fourth cofactor checks", dict(stats))


def inert_collision():
    first, second = 7, 23
    multiple = first*second
    assert multiple % 8 == 1
    for p in (17, 41, 73):
        n = p*multiple**2
        assert flag(factor(p)) and not flag(factor(n))
        for c in (1, 2, 8):
            before = form_points(p, c)
            after = form_points(n, c)
            assert before and after == {(x*multiple, y*multiple) for x, y in before}
            assert Counter((x % 8, y % 8) for x, y in before) == Counter(
                (x % 8, y % 8) for x, y in after)
    for e in (2, 4):
        n = 17*7**e
        points = theta(n)
        assert len(points) == 1
        assert not any(gcd(x, y) == 1 for x, y in points)
        assert flag(factor(n)) == (e == 4)
        print("Planted", n, points, "target", int(flag(factor(n))))
    print("Complete matching definite spectra", 9)


def even_lines():
    for a, z, first, period in coefficient_lines():
        if z % 2 == 0:
            yield a, z, first, period
    z = 8
    for k in (4, 5, 6):
        a = 2*4**k-1
        first = next(t for t in range(1, 18, 2) if (a*a-2*(z*t)**2) % 9 == 2)
        count = 1+((a//2)//z-first)//18
        if count:
            yield a, z, first, 1 << (count.bit_length()-1)


def coefficients(a, z, first, period, stats):
    """From line coefficients only, build the square-content and odd-dilation counts."""
    plain = []
    dilated = []
    for i in range(period):
        n = a*a-2*(z*(first+18*i))**2
        points = theta(n)
        kept = [(x, y) for x, y in points if square(gcd(x, y))]
        plain.append((len(kept), sum(y % 2 for _, y in kept)))
        stats["theta probes"] += isqrt((n-1)//8)
        full = odd = 0
        for h in range(1, isqrt(n//9)+1, 2):
            stats["scales"] += 1
            # Scan the coefficient h²(x²+8y²) directly without a divisibility sieve.
            for y in range(1, isqrt((n-h*h)//(8*h*h))+1):
                x = isqrt(n-8*(h*y)**2)//h
                stats["dilation probes"] += 1
                if (h*x)**2+8*(h*y)**2 == n:
                    full += 1
                    odd += y % 2
                    stats["nonunit scale hits"] += h > 1
        dilated.append((full, odd))
    return plain, dilated


def lift(n, y0, step):
    """Return x mod M with x=1 mod 4 and x²+8(y0+step*j)²=n mod 2M."""
    modulus = 4*step*step
    x0 = 1+4*solve_h(0, 2, (n-1)//8-y0*y0, modulus//4)
    slope = -8*y0*step*pow(x0, -1, modulus) % modulus
    return x0, slope


def section_controls():
    checked = wrong = 0
    for r in range(1, 6):
        step = 2**r
        modulus = 4*step*step
        for n in range(1, 258, 8):
            for y0 in range(1, step+1):
                x0, slope = lift(n, y0, step)
                for j in range(16):
                    y = y0+step*j
                    x = (x0+slope*j) % modulus
                    assert x % 4 == 1 and (x*x+8*y*y-n) % (2*modulus) == 0
                    wrong += (x0*x0+8*y*y-n) % (2*modulus) != 0
                    checked += 1
    assert wrong
    print("Signed lift checks, failures without slope", checked, wrong)


def section_points(n, odd, stats):
    top = isqrt(n)
    ymax = isqrt((n-1)//8)
    step = 1 << max(1, (2*ymax.bit_length()+2)//3)
    modulus = 4*step*step
    for y0 in range(1, min(step, ymax)+1, 2 if odd else 1):
        stats["prefixes"] += 1
        x0, slope = lift(n, y0, step)
        size = 1+(ymax-y0)//step
        empty = True
        for j, x in affine_box(x0, slope, modulus, -top, top, size, stats):
            empty = False
            stats["hits"] += 1
            y = y0+step*j
            if x*x+8*y*y == n:
                assert x % 3 == 0 and y % 9 in (4, 5)
                stats["solutions"] += 1
                yield abs(x), y
        stats["empty"] += empty


def wrapped_checks():
    stats = Counter()
    sections = [Counter(), Counter()]
    for a, z, first, period in even_lines():
        start = process_time()
        plain, dilated = coefficients(a, z, first, period, stats)
        seconds = process_time()-start
        marks = []
        for i, (count, lifted) in enumerate(zip(plain, dilated)):
            d = z*(first+18*i)
            n = a*a-2*d*d
            assert n % 9 == 2 and n % 8 == 1
            bit = flag(factor(n))
            assert count[0] % 2 == lifted[0] % 2 == bit
            assert count[1] % 2 == lifted[1] % 2
            expected = theta(n)
            for odd in (0, 1):
                begin = process_time()
                recovered = list(section_points(n, odd, sections[odd]))
                sections[odd]["CPU"] += process_time()-begin
                assert sorted(recovered) == sorted((x, y) for x, y in expected if y % 2 >= odd)
                assert sum(square(gcd(x, y)) for x, y in recovered) == count[odd]
            if z == 8 and gcd(a, d) == 1:
                assert count[1] == count[0]
            if z == 8 and fmpz(n).is_prime():
                assert count[1] % 2
            marks.append(bit)
            stats["wrong unrestricted projection"] += count[1] % 2 != bit
            stats["labels"] += 1
        for offset, step in ((0, 1), (period-1, 3), (period//2, 5)):
            for length in sorted({1, max(1, period//2), period}):
                indices = [(offset+step*j) % period for j in range(length)]
                parity = sum(marks[i] for i in indices) % 2
                for counts in (plain, dilated):
                    assert parity == sum(counts[i][0] for i in indices) % 2
                stats["wrapped"] += 1
        print("Input A, Z, period, acquisition CPU", a, z, period, round(seconds, 6))
    print("Positive acquisition", dict(stats))
    print("All and odd section costs", *map(dict, sections))


def fourth_lifts():
    stats = Counter()
    for p in primes_through(19)[1:]:
        for valuation in range(4):
            a = p**valuation
            roots = [t for t in range(p**4) if (a*a-2*t*t) % p**4 == 0]
            split = p % 8 in (1, 7)
            exponent = max(2, 4-valuation)
            expected = 1 if valuation >= 2 else 2*int(split)
            base = {t % p**exponent for t in roots}
            assert len(base) == expected and len(roots) == expected*p**(4-exponent)
            stats["simple bound failures"] += len(roots) > 2
            stats["residues"] += p**4
            stats["profiles"] += 1
    assert stats["simple bound failures"]
    print("Fourth lifts", dict(stats))


def order_square_mass():
    mass = Q()
    repeated = Q()
    lower = 2**26
    for factors in product((1, 67), (1, 751), (1, 3301)):
        order = prod(factors)
        if order == 1:
            continue
        step = 2*order
        first = lower+1+(-lower % step)
        for multiplicity in (1, 2):
            count = order//(26*multiplicity)
            if not count:
                continue
            last = first+step*(count-1)
            cap = Q(1, first**2)+(Q(1, first)-Q(1, last))/step
            if multiplicity == 1:
                mass += cap
            else:
                repeated += cap
    assert prod((67, 751, 3301)) == 2*K_BITS+1
    assert repeated <= mass
    return mass, repeated


def fourth_budget():
    mass, repeated = order_square_mass()
    endpoint = Q(1, 2**300)
    generic = Q(1, 3*B**3)
    # At simple factors of A use p^-3, and charge every possible repeated factor separately.
    local = generic+2*mass/2**26+repeated
    print("A reciprocal squares, repeated only, all fourth risk per W",
          float(mass), float(repeated), float(W*(local+endpoint)))
    # For w <= 2^100, the congruences for each exact divisor multiply over primes.
    # At an exceptional prime power q^e the density is at most 2/q^(2e).
    higher = Q(2, 3*B**3)/(1-Q(1, B**2))
    total = local+higher
    prime_cap = Q(".00000124")
    assert Q(".000001239318653")/(1-Q(8, B-1)) < prime_cap
    small = total/(1-total)*prime_cap*(1+Q(1, 2**100))
    assert INDEX_BITS-400 > 73_000_000
    assert 4*K_BITS+1-400 > 36_000_000
    assert 3*(2*U+1) > 4*K_BITS+2
    assert INDEX_BITS-K_BITS > 310
    tail = Q(2, 2**100)+Q(25, 24*2**96)+endpoint
    risk = W*(small+tail)
    print("Small w, large w and full fourth-mark risks per W",
          float(W*small), float(W*tail), float(risk))
    return risk


def capacities(depth, scans):
    return [2**(depth-1-min(j, scans-2)) for j in range(scans)]


def balanced(caps, slots):
    """Equalize the unconstrained lengths after filling smaller capacity bounds."""
    sizes = list(caps)
    assert 0 <= slots <= sum(caps)
    for remaining in range(len(caps), 0, -1):
        if remaining*caps[remaining-1] >= slots:
            width, extra = divmod(slots, remaining)
            sizes[:remaining] = [width+1]*extra+[width]*(remaining-extra)
            break
        slots -= caps[remaining-1]
    return sizes


def chance(sizes, risk, band=BAND, width=W):
    def miss(mean):
        hits = [size*mean/width for size in sizes]
        return prod(1-x+x*x for x in hits)

    return 1-max(map(miss, band))-risk*sum(sizes)/width


def balance_controls():
    checks = 0
    for depth in range(2, 5):
        for blocks in range(2, depth+2):
            caps = capacities(depth, blocks)
            scores = {}
            for sizes in product(*(range(n+1) for n in caps)):
                length = sum(sizes)
                score = chance(sizes, Q(), width=2**depth)
                scores[length] = max(scores.get(length, Q()), score)
                checks += 1
            for length, score in scores.items():
                equal = balanced(caps, length)
                assert chance(equal, Q(), width=2**depth) == score
    print("Capped integer allocations", checks)


def minimum(scans, risk):
    caps = capacities(23, scans)
    left, right = 0, 7*W//8
    assert chance(balanced(caps, right), risk) > Q(1, 2)
    while right > left+1:
        mid = (left+right)//2
        if chance(balanced(caps, mid), risk) >= Q(1, 2):
            right = mid
        else:
            left = mid
    sizes = balanced(caps, right)
    assert chance(balanced(caps, left), risk) < Q(1, 2) <= chance(sizes, risk)
    return right, sizes


def schedules(risk):
    balance_controls()
    ordinary = Q(".000387")
    for debit in (Q(), risk, ordinary, Q(".0005"), Q(".005"), Q(".01")):
        prices = [minimum(count, debit)[0] for count in range(3, 25)]
        assert prices == sorted(prices, reverse=True)
        print("Risk and minimum sizes at 3, 4, 6, 9, 12, 24 scans",
              float(debit), *(prices[i-3] for i in (3, 4, 6, 9, 12, 24)))
    narrow = (Q("1.124"), Q("1.125"))
    for debit, u in ((risk, U), (ordinary, 55_365_475)):
        for scans in (3, 4, 6, 12, 24):
            full = chance(capacities(23, scans), debit)
            sizes = balanced(capacities(23, scans), 4*3**13)
            print("u, scans, full floor, 4a broad and narrow floors", u, scans,
                  float(full), float(chance(sizes, debit)), float(chance(sizes, debit, narrow)))
        lengths = balanced(capacities(23, 6), 4*3**13)
        print("Six-scan lengths", lengths)
        for extra in (Q(), Q(1, 1000), SQUARE_SECONDS):
            path = (4*K_BITS-1)*SQUARE_SECONDS+(4*K_BITS-2*u+1)*extra
            spare = 290*86400-Q(sum(lengths), 1000)-2*path
            print("u, extra, path days, days per bit, seconds per slot", u, float(extra),
                  float(path/86400), float(spare/(23*86400)), float(spare/sum(lengths)))


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    divisor_replay()
    positive_replay()
    sign_checks()
    cofactor_checks()
    inert_collision()
    fourth_lifts()
    section_controls()
    wrapped_checks()
    schedules(fourth_budget())
    print("CPU excluding imports", process_time()-start_time)

