"""Binary location by short periodic tags and a sum of overlapping projections."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
from random import Random

from flint import ctx, fmpz

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_moments import response_prices
from quadratic_line_radius_strip import DEBIT, EPS, P as FLOOR, UPPER
from quadratic_line_radius_strip_channel import CAP, SHIGH, SLOW
from quadratic_line_radius_strip_cube import crt, distortions, sampler, vertices
from quadratic_line_radius_strip_direct import rounded_down
from quadratic_line_radius_strip_repair import N, word
from theta_check import shift_power


MIXED = (47, 31, 31, 31, 15)
EXTRA = (5, 3, 2, 1, 1)
POLY = {3: 3, 4: 3, 5: 5, 6: 3}


def same_color(size, period):
    complete, rest = divmod(size, period)
    return period*comb(complete, 2)+rest*complete


def detection(m, degree, defect, rho):
    period = 2**degree-1
    total = comb(N, 2)+same_color(N, period)
    shared = m*(comb(N//m, 2)+same_color(N//m, period))
    pair = rho*(rho+defect*(CAP-rho))
    return N*rho-(total-shared)*pair-shared*CAP*rho


def zero_bound(masks, lo):
    """Walsh inversion, taking absolute values only where the sign is unknown."""
    size = 1 << max(masks).bit_length()
    factors = {}
    for mask in set(masks):
        d = mask.bit_count()
        order = 2**d-1
        factors[mask] = max(F(1, order), 1-F(order+1, order)*lo[d])
    return sum(prod(factors[v] for v in masks if t & v) for t in range(size))/size


def affine_zero(degree, base_floor, pair_floor):
    order = 2**degree-1
    plain = max(F(1, order), 1-F(order+1, order)*base_floor)
    touched = 1-pair_floor
    total = 0
    for t in range(8):
        count = sum(bool(t & mask) for mask in EXTRA)
        total += touched**count*(1+order*plain**(5-count))
    return total/(8*(order+1))


def bit_price(masks):
    rows = []
    for i in range(max(masks).bit_length()):
        size = 0
        for mask in masks:
            if mask >> i & 1:
                half = 2**(mask.bit_count()-1)
                full, rem = divmod(N, 2*half-1)
                size += full*half+min(rem, half)
        rows.append(size)
    bits = max(j+(s-1).bit_length() for j, s in enumerate(rows, 1))
    # Each descent tests floor(size/2) entries and keeps at most ceil(size/2).
    attempts = max(sum(rows[:j])+size-1 for j, size in enumerate(rows, 1))
    print("Masks, rows, bits, binary visits, packed visits, prices",
          masks, rows, bits, attempts, len(masks)*N+max(rows)-1,
          response_prices(len(masks)*N, bits))
    return bits


def projections():
    plans = ((31,)*5, MIXED, (63,)*5)
    assert [bit_price(masks) for masks in plans] == [27, 26, 28]
    for k in (9, 10, 11, 12):
        m = 2**k
        tilt, noise, defect = distortions(m)
        endpoints = (FLOOR*(1-tilt)/SHIGH, UPPER*(1+tilt)/SLOW)
        floors = {d: min(detection(m, d, defect, r) for r in endpoints) for d in POLY}
        assert min(floors.values()) > 0
        per_slot = DEBIT*noise/SLOW
        loss = 5*N*per_slot+sampler(k, 5)+EPS
        separate = [1-(1-floors[3])**4-4*N*per_slot-sampler(k, 4),
                    1-(1-floors[3])**5-loss]
        mixed = [1-zero_bound(masks, floors)-loss for masks in plans]
        print("k, four and five separate, all31, mixed, all63",
              k, *(rounded_down(x) for x in separate+mixed))
        assert (mixed[1] > F(1, 2)) == (k == 11)
        assert separate[0] < F(1, 2) and mixed[0] < F(1, 2) < mixed[2]
        shared = m*comb(N//m, 2)
        lower = []
        for r in endpoints:
            pairs = (comb(N, 2)-shared)*r*(r+defect*(CAP-r))+shared*CAP*r
            lower.append(N*r-pairs*(1+F(1, N-1)))
        affine = [1-affine_zero(d, floors[d], min(lower))-loss for d in (3, 4)]
        print("Affine rows at 25 and 26 bits", *(rounded_down(x) for x in affine))
        assert affine[0] < F(1, 2) < affine[1]
        if k == 11:
            print("Low and high detection by bits",
                  {d: [float(detection(m, d, defect, r)) for r in endpoints] for d in POLY})
            assert separate[1] > F(1, 2)
    rank_size = 15**5*(2*(N-1))**sum(x.bit_count() for x in EXTRA)
    sizes = [5*(8*(N//15)+min(8, N % 15))]*4 + [2*N, N, N//2]
    visits = max(sum(sizes[:j])+size-1 for j, size in enumerate(sizes, 1))
    assert max(j+(size-1).bit_length() for j, size in enumerate(sizes, 1)) == 26
    print("Extra random bytes, query sizes, binary visits, packed visits",
          (rank_size.bit_length()+135)//8, sizes, visits, 5*N+max(sizes)-1)


def affine_check():
    signs = Counter()
    rows = 0
    for linear in range(1, 8):
        for constant in (0, 1):
            bits = [constant ^ ((linear & i).bit_count() % 2) for i in range(8)]
            assert sum(bits) == 4
            # Pairs encode the constant and epsilon coefficients, epsilon^2 = 0.
            terms = [(1, constant)]
            for d in range(3):
                slope = linear >> d & 1
                terms += [(a, b ^ (a & slope)) for a, b in terms]
            assert [b for a, b in terms] == bits
            for count in (1, 2):
                for group in combinations(range(8), count):
                    signs[group] += (-1)**sum(bits[i] for i in group)
            rows += 1
    assert all(s == (0 if len(group) == 1 else -2) for group, s in signs.items())
    print("Affine masks and exact character sums", rows, len(signs))


def subspace_counts():
    masks = (5, 3, 3, 3, 1)
    patterns = 0
    cancellations = 0
    for active in product((0, 1), repeat=len(masks)):
        counts = Counter({0: 1})
        for flag, mask in zip(active, masks):
            if flag:
                new = Counter()
                for x, mass in counts.items():
                    for y in range(1, 8):
                        if y & mask == y:
                            new[x ^ y] += mass
                counts = new
        for output in range(8):
            mass = 0
            for t in range(8):
                sign = (-1)**((t & output).bit_count())
                mass += sign*prod(-1 if t & mask else 2**mask.bit_count()-1
                                  for mask, flag in zip(masks, active) if flag)
            assert mass == 8*counts[output]
            patterns += 1
        cancellations += any(active) and counts[0] > 0
    print("Character entries and cancelling supports", patterns, cancellations)
    assert cancellations > 0


def field_checks():
    periods = {}
    tests = 0
    for d, poly in POLY.items():
        period = 2**d-1
        powers = [shift_power(d, poly, i) for i in range(period)]
        assert sorted(powers) == list(range(1, period+1))
        assert shift_power(d, poly, period) == 1
        periods[d] = powers
        for width in (8, 16, 32, 64, 128):
            for m in (2, 4, 8):
                pairs = [(i, j) for i, j in combinations(range(width), 2)
                         if powers[i % period] == powers[j % period]]
                assert len(pairs) == same_color(width, period)
                assert sum((i-j) % m == 0 for i, j in pairs) == m*same_color(width//m, period)
                tests += 1
    assert periods[3][0] ^ shift_power(3, 3, 7) == 0
    print("Balanced color and same-vertex counts", tests)
    return periods


def scatter(x, mask):
    result = 0
    while mask:
        bit = mask & -mask
        if x & 1:
            result |= bit
        mask -= bit
        x >>= 1
    assert not x
    return result


def draw(random, roots, H):
    local = []
    for p, forbidden in roots.items():
        while True:
            a, b, c = (random.randrange(p) for _ in range(3))
            values = vertices(a, [b, c], p)
            if forbidden.isdisjoint(values):
                local.append(values)
                break
    a, b = random.randrange(H), random.randrange(H)
    return [crt([x[i % 4] for x in local]+[(a+b*i) % H], [*roots, H]) for i in range(8)]


def locate(bits, tags, scalar, stats):
    for row in range(6):
        selected = [i for i, tag in enumerate(tags) if tag >> row & 1]
        answer = sum(bits[i] for i in selected) % 2
        assert answer == scalar >> row & 1
        if not answer:
            continue
        stats["found"] += 1
        stats["large"] += sum(bits) > 2
        while len(selected) > 1:
            mid = len(selected)//2
            if sum(bits[i] for i in selected[:mid]) % 2:
                selected = selected[:mid]
            else:
                selected = selected[mid:]
            assert sum(bits[i] for i in selected) % 2
        assert bits[selected[0]]
        return
    assert not scalar
    stats["zero"] += 1


def signed(periods):
    random = Random(61207)
    stats = Counter()
    H = 11
    Q = 7*17*H
    for a in (11, 13):
        X = 2**a
        labels = [(X-1)**2-X*((1+2*j+Q) % (2*Q)-Q)**2 for j in range(Q)]
        roots = {p: {j for j in range(p) if labels[j] % p == 0} for p in (7, 17)}
        assert all(len(r) == 2 for r in roots.values())
        flags = [positive_parity(x) if x > 0 else 0 for x in labels]
        for x, bit in zip(labels, flags):
            if x > 0:
                prime = bool(fmpz(x).is_prime())
                assert prime == (pow(2, (x-1)//4, x) == x-1)
                assert not prime or bit
                stats["labels"] += 1
        for _ in range(128):
            scalar = 0
            bits, tags = [], []
            for mask in MIXED:
                slots = draw(random, roots, H)
                assert all(labels[s] % p for s in slots for p in roots)
                hits = [flags[s] for s in slots]
                powers = periods[mask.bit_count()]
                offset = random.randrange(len(powers))
                values = [powers[(offset+i) % len(powers)] for i in range(8)]
                scalar ^= scatter(word(values, hits), mask)
                tags.extend(scatter(v, mask) for v in values)
                bits.extend(hits)
            assert word(tags, bits) == scalar
            locate(bits, tags, scalar, stats)
    print("Signed descent", dict(stats))
    assert stats["found"]+stats["zero"] == 256 and stats["large"] and stats["zero"]


if __name__ == "__main__":
    ctx.threads = 1
    projections()
    affine_check()
    subspace_counts()
    signed(field_checks())
