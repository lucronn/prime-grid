"""A two-base dyadic prime grid, its shared screen and six order checks."""

from decimal import Decimal, ROUND_CEILING, localcontext
from hashlib import sha256
from itertools import combinations, product
from math import gcd, prod

from flint import arb, ctx, fmpz

from gfn_aligned_octet_axes import packed
from gfn_aligned_octet_supply import fields
from gfn_discovery_parity_grid import HIGH, N, PRIMES as CARRY_PRIMES, SIZE
from gfn_discovery_resident_price import PREFIXES, STEPS, WINDOWS, baseline, blocks
from structure import primes_through, progression_primes


DEGREE = 1 << 24
PRIMES = primes_through(1024)
EXPECTED = {
    32: (15, 5_645_285, "36ba8abd1551c5d25a62f23e99f38dbac70639646ff9d47ac55c61bc091ee82d"),
    36: (167, 5_075_454, "ef0234fad07865f07e43b58c7ee6c2e9b72c83a692c5e34c6c72633f5c3e2300"),
    38: (628, 4_817_632, "3d2293ccf1c30b0226a8d1f16cb009a87be341a434452e1722e2269d240b9e23"),
}


def axes():
    # Mark smooth numbers by removing the full allowed part of each even a.
    small = [p for p in PRIMES if p <= 211 and p != 3]
    left = []
    for a in range(912_988, 1_260_513, 2):
        rest = a
        for p in small:
            while rest % p == 0:
                rest //= p
        if rest == 1:
            left.append(a)
            if len(left) == SIZE:
                break
    large = [p for p in PRIMES if p > 211][:74]
    right = sorted(p*q for p, q in combinations(large, 2))[:SIZE]
    assert len(left) == len(right) == SIZE
    assert len(set(left+right)) == 2*SIZE and max(right) < min(left)
    assert gcd(prod(left), prod(right)) == 1
    assert all(x % 3 for x in left+right)
    assert all(x % 2 == 0 for x in left) and all(x % 2 for x in right)
    print("Axis endpoints", left[0], left[-1], right[0], right[-1])
    # Bound a^D ≤ P < 2a^D. Consecutive rows cannot overlap by Bernoulli.
    assert max(left) < DEGREE
    for base in (10, 2):
        lower = DEGREE*arb(min(left)).log()/arb(base).log()
        upper = (DEGREE*arb(max(left)).log()+arb(2).log())/arb(base).log()
        low, high = (int(v.floor().unique_fmpz())+1 for v in (lower, upper))
        print("Base, lower and upper lengths", base, low, high)
        if base == 10:
            assert low >= 100_000_000
        else:
            assert high <= 340_000_000
    return left, right, high


class SharedPowers:
    """Store one multiplication per distinct composite subproduct of an axis."""

    def __init__(self, left, right):
        self.seeds = [p for p in PRIMES if any(x % p == 0 for x in left+right)]
        indices = {p: i for i, p in enumerate(self.seeds)}
        self.products = []

        def node(x):
            if x in indices:
                return indices[x]
            parts = []
            rest = x
            for p in self.seeds:
                while rest % p == 0:
                    rest //= p
                    parts.append(p)
            assert rest == 1 and len(parts) >= 2
            a = b = 1
            for p in reversed(parts):
                a *= p
                if a > b:
                    a, b = b, a
            assert a*b == x and min(a, b) > 1
            first, second = node(a), node(b)
            self.products.append((first, second))
            indices[x] = len(indices)
            return indices[x]

        self.left = [node(x) for x in left]
        self.right = [node(y) for y in right]

    def evaluate(self, exponent, modulus):
        values = [pow(p, exponent, modulus) for p in self.seeds]
        for i, j in self.products:
            values.append(values[i]*values[j] % modulus)
        return [values[i] for i in self.left], [values[i] for i in self.right]


def screen(plan, left, right):
    live = [(1 << SIZE)-1]*SIZE
    flags = [1 << i for i in range(SIZE)]
    primes = progression_primes(2*DEGREE, (1 << max(EXPECTED))-1)
    used = 0
    for depth, reference in EXPECTED.items():
        while used < len(primes) and primes[used] < 1 << depth:
            q = primes[used]
            xs, ys = plan.evaluate(DEGREE, q)
            if used in (0, 1, 14, 166, 627):
                assert xs+ys == [pow(x, DEGREE, q) for x in left+right]
            # Collect all colliding columns at once, including repeated powers.
            hits = {}
            for value, flag in zip(ys, flags, strict=True):
                hits[value] = hits.get(value, 0) | flag
            for i, value in enumerate(xs):
                live[i] &= ~hits.get(q-value, 0)
            used += 1
        count = sum(mask.bit_count() for mask in live)
        digest = sha256(packed(live, SIZE)).hexdigest()
        print("Bits, prime positions, survivors, digest", depth, used, count, digest)
        assert (used, count, digest) == reference
    return count


def order_hits(xs, ys, modulus):
    """Return which of P−1, P+1, P+1±2A, P+1±2B vanish somewhere."""
    xx = {x*x % modulus for x in xs}
    neg_yy = {-y*y % modulus for y in ys}
    return (
        any((v-1) % modulus in neg_yy for v in xx),
        any((v+1) % modulus in neg_yy for v in xx),
        any((x-1)**2 % modulus in neg_yy for x in xs),
        any((x+1)**2 % modulus in neg_yy for x in xs),
        any(-(y-1)**2 % modulus in xx for y in ys),
        any(-(y+1)**2 % modulus in xx for y in ys),
    )


def proof_support(plan):
    # A simultaneous bound for all six orders at every cell. Most tests
    # finish at the first modulus. Increase it if any pair still matches.
    caps = [1]*6
    raises = [0]*6
    primes = primes_through(4096)
    for p in primes:
        modulus = p
        while modulus < (1 << 42):
            modulus *= p
        pending = range(6)
        while pending:
            xs, ys = plan.evaluate(DEGREE//2, modulus)
            hits = order_hits(xs, ys, modulus)
            for i in pending:
                if hits[i]:
                    raises[i] += 1
                else:
                    caps[i] *= modulus//p
            pending = [i for i in pending if hits[i]]
            modulus *= p
            assert modulus.bit_length() <= 192
    bits = [x.bit_length() for x in caps]
    assert bits == [20_310]*4+[20_347, 20_310]
    print("Order support primes, modulus increases and bit caps", len(primes), raises, bits)


def carry_coverage(left, right):
    """Find every a^8 ± b^8 divisible by a transform prime, retaining ties."""
    assert DEGREE == 8*N and HIGH < 2*(min(left)**8-max(right)**8)
    candidates = fields()
    assert set(CARRY_PRIMES) <= set(candidates) and min(candidates) > max(left)
    matches = {}
    for q in candidates:
        table = {}
        for b in right:
            table.setdefault(pow(b, 8, q), []).append(b)
        for a in left:
            power = pow(a, 8, q)
            for sign in (1, -1):
                for b in table.get((-sign*power) % q, ()):
                    assert (a**8+sign*b**8) % q == 0
                    matches.setdefault((a, b, sign), set()).add(q)
    # A cell cannot support both signs, even allowing a different q for each.
    assert len({(a, b) for a, b, _ in matches}) == len(matches)
    assert all(len(qs) == 1 for qs in matches.values())
    for pool, expected in ((CARRY_PRIMES, (5, 2)), (candidates, (145, 64))):
        hits = [(a, b, sign) for (a, b, sign), qs in matches.items() if qs.intersection(pool)]
        within = sum(a**8+sign*b**8 <= HIGH for a, b, sign in hits)
        print("Fields, coefficient hits, hits within height", len(pool), len(hits), within)
        assert (len(hits), within) == expected


def small_relations():
    """Compare all small modular relations to signed permutations of ternary carries."""
    for n, a, b in ((2, 7, 2), (4, 4, 1), (4, 5, 2)):
        modulus = a**n+b**n
        height = 2*(a-b)-1
        assert fmpz(modulus).is_prime()
        roots = [x for x in range(modulus) if pow(x, n, modulus) == modulus-1]
        assert len(roots) == n
        root = a*pow(b, -1, modulus) % modulus
        checked = 0
        for s in range(1, 2*n, 2):
            x = pow(root, s, modulus)
            roots.remove(x)
            images = []
            for i in range(n):
                sign, index = divmod(i*s, n)
                images.append((index, (-1)**sign))
            allowed = set()
            for h in product((-1, 0, 1), repeat=n):
                c = [a*u-b*v for u, v in zip(h, (-h[-1], *h[:-1]), strict=True)]
                if max(map(abs, c)) <= height:
                    allowed.add(tuple(c[i]*sign for i, sign in images))
            values = [pow(x, i, modulus) for i in range(n)]
            for coeff in product(range(-height, height+1), repeat=n):
                vanishes = sum(t*r for t, r in zip(coeff, values, strict=True)) % modulus == 0
                assert vanishes == (coeff in allowed)
                checked += 1
            large = (2*a, -2*b, *([0]*(n-2)))
            example = tuple(large[i]*sign for i, sign in images)
            assert sum(t*r for t, r in zip(example, values, strict=True)) % modulus == 0
            assert max(map(abs, example)) > a+b
        assert not roots
        print("Small ring length, A, B, relation checks", n, a, b, checked)


def controls():
    for degree, first, start, end in ((8, 2000, 5, 100), (16, 4000, 101, 200)):
        left = [x for x in range(first+2, first+202, 2) if x % 3][:64]
        right = [y for y in range(start, end+1, 2) if y % 3]
        xs = [a**(degree//2) for a in left]
        ys = [b**(degree//2) for b in right]
        orders = [(x*x+y*y-1, x*x+y*y+1, (x-1)**2+y*y, (x+1)**2+y*y,
                   x*x+(y-1)**2, x*x+(y+1)**2) for x in xs for y in ys]
        moduli = [p**j for p in primes_through(97) for j in (1, 2, 3)]
        positive = [0]*6
        for m in moduli:
            actual = order_hits([x % m for x in xs], [y % m for y in ys], m)
            for i, hit in enumerate(actual):
                assert hit == any(row[i] % m == 0 for row in orders)
                positive[i] += hit
        assert 0 < min(positive) <= max(positive) < len(moduli)
        total = primes = passed = 0
        seen = set()
        for a in left:
            for b in right:
                if gcd(a, b) != 1:
                    continue
                n = a**degree+b**degree
                assert n % 12 == 5 and n not in seen
                seen.add(n)
                sign = pow(3, (n-1)//2, n) == n-1
                prime = bool(fmpz(n).is_prime())
                assert not prime or sign
                total += 1
                primes += prime
                passed += sign
        assert primes and passed < total
        print("Reduced degree, cases, primes, composite passes, positive order controls",
              degree, total, primes, passed-primes, positive)


def price(height, supply, products):
    """Price necessary conditions at equal gross odds, giving proof for free."""
    case, bills = baseline(Decimal(1))
    budget = max(bills)
    depth = blocks.depth.depth(WINDOWS)
    p = blocks.depth.GRID.PROBABILITY*depth
    trial = p*(depth+3)/depth*blocks.HEIGHT/height
    log_miss = case.jobs*(1-p).ln()
    count = int((log_miss/(1-trial).ln()).to_integral_value(rounding=ROUND_CEILING))
    assert (1-trial)**count <= (1-p)**case.jobs < (1-trial)**(count-1)
    print("Depth, inverse yield, matched gross count", depth+3, 1/trial, count)
    print("Required retention after 38 bits %, heuristic surviving count",
          100*Decimal(count)/supply, supply*38/(depth+3))
    old_steps = case.jobs*332_192_429
    print("Primary steps vs historical minimum, saved %", 100*(1-Decimal(count*height)/old_steps))
    # Match the old gross odds on the largest whole quota saving 1% of steps.
    maximum = 99*old_steps//(100*height)
    required = 1-(log_miss/maximum).exp()
    print("Largest quota saving 1% of steps, tolerated relative yield loss %",
          maximum, 100*(1-required/trial))
    assert count == 1_539_824 and count <= maximum
    year_ms = blocks.rates.YEAR_MS
    rate = blocks.K_RATES[0]
    power = count*height*rate/year_ms
    distinct = PREFIXES[Decimal(1)][1]
    discount = sum(n*(s-k) for n, s, k in zip(STEPS, blocks.RATES, blocks.K_RATES, strict=True))
    old_power = (blocks.amount(distinct, case.jobs)-case.jobs*discount)/year_ms
    assert round(old_power, 6) == Decimal("90312.198294")
    print("Power-only years at K rate, % leeway under old power price",
          power, 100*(old_power/power-1))
    late = WINDOWS-blocks.depth.EARLY
    screen = (late*Decimal(".086546788")*Decimal("1.25")**2
              + ((late+63)//64)*Decimal(".353919623"))/blocks.depth.YEAR
    for scale in (Decimal(1), Decimal(products)/8928, Decimal(2)):
        max_extra = old_power-power-screen*(scale-1)
        print("Window price multiplier, remaining T4-years, % of full budget",
              scale, max_extra, 100*max_extra/budget)


def main():
    if not __debug__:
        raise RuntimeError("Enable screen and order checks")
    controls()
    small_relations()
    with ctx.workprec(192), localcontext() as context:
        context.prec = 60
        left, right, height = axes()
        plan = SharedPowers(left, right)
        products = 24*len(plan.seeds)+len(plan.products)
        assert products == 8845
        print("Seeds, products after powering, total products", len(plan.seeds),
              len(plan.products), products)
        supply = screen(plan, left, right)
        proof_support(plan)
        carry_coverage(left, right)
        price(height, supply, products)


if __name__ == "__main__":
    main()
