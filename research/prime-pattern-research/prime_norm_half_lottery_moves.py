"""All-ones Hasse orders on independently sampled rows of top dyadic lifts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import floor, isqrt, prod

from flint import fmpz

from prime_norm_half_jump import positive
from prime_norm_half_lottery_cut import coefficient, planes
from prime_norm_prefix import H, LOSS
from theta_decode import Field, decode, moments


K = H//2
W = 2**22
GUARDS = W//4
ELL = 52*GUARDS+2+459
LN_LO = F(".69314")
LN_HI = F(".69315")
RHO_MAX = F("3.2")
SCALE = 10**20


def up(x):
    return F(-floor(-SCALE*x), SCALE)


def down(x):
    return F(floor(SCALE*x), SCALE)


def eligibility():
    inert = F(2**26-2**24, 2*26)/LN_HI-(26*2**13+24*2**12)*LN_HI
    assert inert > GUARDS
    rate = F(GUARDS, 2**24-1)
    assert 3*(1+rate+rate**2/(2*(1-rate))) < RHO_MAX
    assert 3*(K-ELL)-H-30 > 2_500_000
    assert F(1, 2**27)+F(1, 2**54) < F(24, 2**31)
    assert 24*(W+GUARDS) < 2**30
    assert F(3, H)/LN_HI-F(1, 2**371) > F(1, 2**27)
    assert 2**23*RHO_MAX/((H-27)*LN_LO)+F(1, 2**348) < F(".118")
    assert all({(a+i*s) % 5 for i in range(5)} == set(range(5))
               for a, s in product(range(5), range(1, 5)))
    print("guard supply, ell cap, distance exponent", floor(inert), ELL, 3*(K-ELL)-H-30)


def gap_average():
    """Direct gap product vs. squarefree divisor expansion, with end corrections."""
    primes = [p for p in range(5, 1001) if fmpz(p).is_prime()]
    bound = up(prod(1+F(1, p*(p-1)) for p in primes)*F(1000, 999))
    weight = [F(1)]*128
    coefficients = {1: F(1)}
    for p in primes:
        if p >= 128:
            break
        for d in range(p, 128, p):
            weight[d] *= F(p, p-1)
        coefficients.update({p*r: value/(p-1) for r, value in coefficients.items() if p*r < 128})
    for n in range(2, 129):
        direct = sum(2*(n-d)*weight[d] for d in range(1, n))
        grouped = 0
        for r, value in coefficients.items():
            count = (n-1)//r
            pairs = 2*n*count-r*count*(count+1)
            assert r*pairs <= n*(n-1)
            grouped += pairs*value
        assert direct == grouped and direct < n*(n-1)*bound
    print("gap average upper, controls", float(bound), 127)
    return bound


def rates():
    # Count ordered prime pairs. Retain the common wheel ratio until minimizing.
    alpha = W*(F(1, H)/LN_HI-F(1, 2**371))
    beta = 2*W*(W-1)*(1+F(1, 2**820))*gap_average()/(83_048_000*LN_LO)**2
    cauchy = down(alpha**2/(alpha/3+beta))
    choices = []
    for j in range(1, 9):
        assert all(F(2*j*z-z*(z-1), j*(j+1)) <= (z > 0) for z in range(65))
        hit = min((2*j*alpha*r-beta*r*r)/(j*(j+1)) for r in (3, RHO_MAX))
        choices.append((down(hit), j))
    best, contact = max(choices)
    pairs = up(beta*RHO_MAX**2)
    # 1/f^2 for f>1 prime to six, using pi < 22/7.
    mass = F(22, 7)**2/9-1
    extra_rate = W*RHO_MAX/((H-283)*LN_LO)
    extra = up(extra_rate*mass+F(W, 2**126))
    late = up(extra_rate/2**16+F(W, 2**126))
    print("mean lower, pair upper, extras, late, Cauchy, quadratic, contact",
          float(3*alpha), float(pairs), float(extra), float(late),
          float(cauchy), float(best), contact)
    return max(best, cauchy), pairs, extra, late


def calendar(rows, capacity):
    squares = 3*K+ELL-4
    linear = 5*K+3*ELL-4
    budget = (365-75)*86_400-10_800-2*squares*F(".0066899224")-rows*capacity
    print("bytes, proof squares, linear", rows*((K+400+7)//8), squares, linear)
    for multiplier in (1, capacity, 4*capacity):
        charged = rows*W*multiplier
        net = budget-F(charged, 1000)
        print("term charges, reader seconds", charged,
              floor(net-40*rows-F(2*linear, 1000)), floor(net-8*rows))


def schedule():
    hit, pairs, extra, late = rates()
    records = []
    for t in range(4, 33):
        overflow, r = min(((pairs+2*r*extra)/(r*(2*t+1-r)), r) for r in range(1, t+1))
        for z in range(65):
            f = max(0, t+1-z)
            assert z*(z-1)+2*r*f >= r*(2*t+1-r)
        debit = up(overflow+late)
        if debit >= hit:
            continue
        prob = F(0)
        crossing = None
        for rows in range(1, 129):
            prob = down(hit-debit+(1-hit)*prob)
            net = prob-LOSS
            if crossing is None and net > F(".50"):
                crossing = rows
                records.append((rows*t, -net, rows, t, r, debit))
            if t in (12, 14, 16, 24) and rows in (48, 64, 80):
                print("capacity, rows, success", t, rows, float(net))
    terms, loss, rows, t, r, debit = min(records)
    print("least moment count, rows, capacity, overload contact, debit, net",
          terms, rows, t, r, float(debit), float(-loss))
    assert terms*4*W < 16_000_000_000
    calendar(rows, t)
    return t


def toy():
    field = Field(4)
    beta = field.generator()
    stats = Counter()
    for g in (4096, 8192, 16384):
        size = g//4
        width = 8
        limit = width*size
        left = [u*(3*u-1)//2 for u in range(-isqrt(limit), isqrt(limit)+1)
                if u*(3*u-1)//2 < limit]
        right = [8*t*t+3*t for t in range(-isqrt(limit), isqrt(limit)+1)
                 if 8*t*t+3*t < limit]
        counts = positive(24*(width+2)*g+7)
        protected = [e for e in range(1, g, 4)
                     if all((24*(e+j*g)+7) % p == 0 and (24*(e+j*g)+7) % (p*p)
                            for j, p in ((8, 11), (9, 17)))][:4]
        assert protected
        stats["protected"] += len(protected)
        for e in protected+list(range(1, 65, 4)):
            start = (e-1)//4
            marked = []
            for j in range(10):
                label = 24*(e+j*g)+7
                bit = counts[label] % 2
                if j < 8:
                    assert fmpz(label).is_prime() <= bit
                    if bit:
                        marked.append(j)
                    stats["core labels"] += 1
                elif e in protected:
                    assert not counts[label]
            for power in (1, 3, 5):
                xi = field.power(beta, power*pow(size, -1, field.order))
                wanted = 0
                for j in marked:
                    wanted ^= field.power(beta, j*power)
                seen = 0
                for strip in range(4):
                    low = 2*strip*size
                    a = [(x+size-1-start, field.power(xi, x-start))
                         for x in left if low <= x < low+2*size]
                    b = [(y, field.power(xi, y)) for y in right if y < limit-low]
                    piece = coefficient(field, a, b, size, size-1)
                    seen ^= piece
                if e in protected:
                    assert wanted == seen
                    stats["protected powers"] += 1
                    stats["dropped strip"] += bool(piece)
                else:
                    stats["unguarded powers"] += 1
                    stats["unguarded errors"] += wanted != seen
    assert stats["dropped strip"] and stats["unguarded errors"]
    print("toy", dict(stats))


def decoder(t):
    field = Field(23)
    generator = field.generator()
    slots = tuple(i*(W-1)//(t-1) for i in range(t))
    powers = moments(field, generator, slots, t)
    assert decode(field, generator, powers) == slots
    print("physical support recovered", len(slots))


def blocks():
    field = Field(4)
    size, low = 65536, 4096
    limit = 8*size
    left = [j*(3*j-1)//2 for j in range(-isqrt(limit), isqrt(limit)+1)
            if j*(3*j-1)//2 < limit]
    right = [8*j*j+3*j for j in range(-isqrt(limit), isqrt(limit)+1)
             if 8*j*j+3*j < limit]
    weights = [field.power(2, i) for i in range(field.order)]
    block_mask = (1 << low)-1
    stats = Counter()
    for strip in range(4):
        start = 2*size*strip
        for values in ([x for x in left if start <= x < start+2*size],
                       [x for x in right if x < limit-start]):
            assert len({x % low for x in values}) == len(values)
            for shift in (0, 1, low-1, low, low+1, size//2-1, size-1):
                raw = {(x+shift) % size//low for x in values}
                assert len(raw) == size//low
                weighted = [(x+shift, weights[x % field.order]) for x in values]
                transformed = planes(field, weighted, size)
                for offset in range(0, size, low):
                    assert any((plane >> offset) & block_mask for plane in transformed)
                    stats["occupied blocks"] += 1
                stats["panels"] += 1
    # Equal low keys with weights one. At the low output block the two cancel.
    failed = planes(field, [(1, 1), (1+low, 1)], size)
    assert not any(plane & block_mask for plane in failed)
    assert any(plane >> low for plane in failed)
    print("high block control", dict(stats))


if __name__ == "__main__":
    eligibility()
    capacity = schedule()
    toy()
    decoder(capacity)
    blocks()
