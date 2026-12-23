"""One Hasse coefficient for a rectangular address, with both exact and false guards."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, floor

from prime_moment_row import evaluate
from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery import L, PAIR, V
from prime_norm_half_lottery_guard import DEPTH, PERIOD, power, times
from prime_norm_half_lottery_merge import unary
from prime_norm_half_lottery_slope import MODULUS, SEED
from prime_norm_half_lottery_window import EPSILON, lift, projected_floor, window
from prime_norm_prefix import H
from theta_decode import Field, decode


def pascal(word, size):
    """Packed binary polynomial substitution y = 1+z, truncated at a dyadic size."""
    mask = (1 << size)-1
    step = 1
    while step < size:
        low = mask//((1 << step)+1)
        word ^= (word >> step) & low
        step *= 2
    return word


def transformed(terms, size, unit, offset):
    raw = 0
    for _, degree in terms:
        raw ^= 1 << ((unit*degree+offset) % size)
    return pascal(raw, size)


def hasse(left, right, gap, rows, step, origin, unit, upper=True):
    """Evaluate the transformed product from its two binary sides and 2R mask terms."""
    size = 2*gap if upper else gap
    free = [(step << j, 2 << j) for j in range(rows.bit_length()-1)]
    if upper:
        free.append((gap, 1))
    outside = size-1-sum(place for place, _ in free)
    lhs = transformed(left, size, unit, -unit*origin)
    rhs = transformed(right, size, unit, outside)
    reflected = int(format(rhs, f"0{size}b")[::-1], 2)
    weights = {0: 1}
    for place, addr in free:
        factor = 1 ^ power(addr)
        weights = {**{j: times(v, factor) for j, v in weights.items()},
                   **{j+place: v for j, v in weights.items()}}
    word = 0
    for shift, value in weights.items():
        if ((lhs << shift) & reflected).bit_count() % 2:
            word ^= value
    return word


def compare_rows():
    stats = Counter()
    step = 4
    for gap in (512, 1024, 65536):
        direct = positive(24*(3*gap)+7)
        protected = [e for e in range(1, 100, 4)
                     if (24*(e+2*gap)+7) % 121 in range(11, 121, 11)]
        assert len(protected) >= 2
        for rows, odd in product((4, 8), (3, 5, 7)):
            if gap == 65536:
                odd *= 121
                origins = protected[:1]
            else:
                origins = sorted(set(range(1, 62, 4)) | set(protected[:2]))
            unit = pow(odd, -1, 2*gap//step)
            for origin in origins:
                starts = [origin+i*step*odd for i in range(rows)]
                if starts[-1] >= gap//2:
                    continue
                left, right = unary(starts[-1]+gap)
                triangle = sum(1 << b for _, b in right)
                tape = 0
                for _, a in left:
                    tape ^= triangle << a
                core = spill = lower = 0
                for i, e in enumerate(starts):
                    for j in (0, 1):
                        bit = (tape >> (e+j*gap)) & 1
                        assert bit == direct[24*(e+j*gap)+7] % 2
                        stats["core marks checked"] += 1
                        if bit:
                            core ^= power(2*i+j)
                            lower ^= power(2*i)
                    if (tape >> (e+2*gap)) & 1:
                        spill ^= power(2*i)
                        stats["extra terms"] += 1
                        assert gap != 65536
                        assert i > 0 or origin not in protected
                    if gap == 65536:
                        assert direct[24*(e+2*gap)+7] == 0
                        stats["protected guards"] += 1
                args = left, right, gap, rows, step, origin
                result = hasse(*args, unit)
                assert result == core ^ spill
                stats["words"] += 1
                stats["unprotected errors"] += core != result
                stats["only first protected errors"] += origin in protected and core != result
                stats["inverse errors"] += hasse(*args, 1) != result
                smaller = hasse(*args, unit, upper=False)
                assert smaller == lower ^ spill
                stats["lost upper bit"] += smaller != result
    assert all(stats[key] for key in ("unprotected errors", "only first protected errors",
                                     "inverse errors", "lost upper bit"))
    print("clipped grids", dict(stats))


def transformed_sides():
    """Use all free-factor assignments on one side, with independent submask expansion."""
    gap, block = 64, 16
    size = 2*gap
    stats = Counter()
    for terms, unit, offset, subset in product(unary(39), range(1, 64, 2), (0, 1, 31), range(4)):
        # The two low place weights in y are T^2+y^4 and T^4+y^8.
        shifts = [4*j for j in range(4) if j & subset == j]
        levels = [(unit*a+offset+s) % size for _, a in terms for s in shifts]
        keys = Counter(z % block for z in levels)
        unique = {z % gap//block for z in levels if keys[z % block] == 1}
        all_blocks = {z % gap//block for z in levels}
        raw = [0]*size
        direct = [0]*size
        for _, a in terms:
            for shift, top in product(shifts, (0, 1)):
                value = power(2*(subset-shift//4)+1-top)
                degree = (unit*a+offset+shift+top*gap) % size
                raw[degree] ^= value
                index = degree
                while True:
                    direct[index] ^= value
                    if index == 0:
                        break
                    index = (index-1) & degree
        bit = 1
        while bit < size:
            for j in range(size):
                if j & bit:
                    raw[j-bit] ^= raw[j]
            bit *= 2
        assert raw == direct
        observed = {j//block for j, value in enumerate(raw[:gap]) if value}
        assert unique <= observed
        stats["transforms"] += 1
        stats["forced blocks"] += len(unique)
        stats["unforced blocks"] += len(all_blocks-unique)
    # One shared low key at z^0 and z^16 cancels the constant term.
    assert pascal(1 | (1 << block), size) == 1 << block
    print("low keys", dict(stats))


def product_counts():
    """Check the high-bucket envelope by reindexing through the signed products."""
    stats = Counter()
    for gap, block, wheel in product((64, 128), (8, 16), (3, 5, 15)):
        odd = range(1, 16, 2)
        bound = 16*block
        products = Counter()
        for value in range(1, bound):
            multiplicity = sum(value % j == 0 and value//j < block for j in odd)
            for sign in (-1, 1):
                products[sign*wheel*value % gap] += multiplicity
        products[0] += len(odd)
        assert sum(products.values()) == len(odd)*(2*block-1)
        # Extra control at raw degrees 0 and gap, outside the ordinary panels.
        assert products[gap % gap] == sum((j*gap) % gap == 0 for j in odd)
        stats["synthetic zero pairs"] += products[0]
        for terms in unary(4*gap//3):
            differences = Counter(a-b for _, a in terms for _, b in terms if a != b)
            by_product = sum(count*products[t % gap] for t, count in differences.items())
            observed = naive = inside = 0
            for j in odd:
                unit = pow(wheel*j, -1, gap)
                wrong = pow(j, -1, gap)
                for t, count in differences.items():
                    r = (unit*t+gap//2) % gap-gap//2
                    observed += count*(abs(r) < block)
                    stats["zero residues"] += count*(r == 0)
                    wrong_hit = abs((wrong*t+gap//2) % gap-gap//2) < block
                    naive += count*wrong_hit
                    stats["wrong term"] += count*(wrong_hit != (abs(r) < block))
                bins = Counter((unit*a % gap)//block for _, a in terms)
                inside += sum(v*(v-1) for v in bins.values())
            assert inside <= observed == by_product
            stats["panels"] += 1
            stats["counted"] += observed
            stats["in blocks"] += inside
            stats["wheel failures"] += naive != observed
    print("odd products", dict(stats))
    assert stats["wrong term"] and stats["synthetic zero pairs"] and not stats["zero residues"]


def rotation_bound():
    stats = Counter()
    for n in (1, 2, 4, 8):
        limit = (1 << n)-1
        for mask in range(1, limit+1):
            rows = [((mask << j) | (mask >> (n-j))) & limit for j in range(n)]
            translated = [pascal(row, n) for row in rows]
            for shifts in range(1, limit+1):
                active = [i for i in range(n) if shifts >> i & 1]
                before = [rows[i] for i in active]
                after = [translated[i] for i in active]
                union = support = 0
                for row, image in zip(before, after):
                    union |= row
                    support |= image
                dimension = rank(before)
                assert dimension == rank(after) <= support.bit_count()
                assert len(active) <= union.bit_count() <= dimension*mask.bit_count()
                stats["rotation panels"] += 1
                stats["dependent"] += dimension < len(active)
    assert stats["dependent"]
    print("cyclic masks", dict(stats))


def sharpen():
    k = H//2
    block = k+384
    assert (DEPTH+1)//3+1 < DEPTH-block
    # 4 for the unary, 16 for short divisors, 5 for the CRT interval.
    assert 4*16*5*(H+1)*2**(28*8) < 2**270
    lost = 23+270+DEPTH-block
    assert lost < k-90
    terms = k-31
    moment = 19
    scaled = 2*moment+(block+3)*(moment-1)+DEPTH+2+28*(2**moment-1)
    collisions = ceil(scaled/moment)+1
    all_units = 2*terms-collisions-23
    assert collisions < k+9_600_000 and all_units > 156_000_000
    # For the full odd inverse, M=2JD. The two second moments cost at most 2^84 each.
    product_bits = 1+k+368+block
    assert 4*product_bits < 5*2**28
    assert 4**2*8*12 < 2**12
    canonical = 2*terms-(block+160)-23
    assert canonical > k-630
    assert 92-160+1 < -65
    print("bad keys, collision power, arbitrary, canonical", lost, collisions, all_units, canonical)


def forward():
    field = Field(23)
    beta = field.generator()
    roots = [field.power(beta, j) for j in (1, 3, 5)]
    scales = [field.inverse(evaluate(field, SEED, x)) for x in roots]
    middle = 2**22
    panels = ((), (0,), (PERIOD-1,), (middle-1, middle), (1, middle, PERIOD-1))
    assert power(PERIOD) == power(0)
    for bits in (65, 69):
        stats = Counter()
        for slots in panels:
            state = 0
            for index in slots:
                state ^= power(index)
            word = window(times(SEED, state), MODULUS, bits)
            first = lift(word, MODULUS, bits)
            choices = []
            for i in range(1 << (69-bits)):
                odd = [field.mul(inv, evaluate(field, first ^ i, x))
                       for inv, x in zip(scales, roots)]
                answer = decode(field, beta, odd)
                stats["lifts"] += 1
                if answer is not None:
                    choices.append(answer)
            assert slots in choices
            assert len(choices) == len(set(choices))
            assert bits < 69 or choices == [slots]
            stats["valid"] += len(choices)
            stats["truth shortest"] += len(slots) == min(map(len, choices))
        print("forward register", bits, dict(stats))


def physical():
    k = H//2
    block_bits = k+20_000_000
    # Two signs, both Euler inputs, and a factor of two in the triangular difference.
    pairs = 4+5*560_000+ceil((H+1)/21)
    assert pairs < 18_620_000
    contaminated = 22+H-block_bits+pairs
    assert contaminated < k-1_000_000
    occupied = 2*(k-31)-(block_bits+4+pairs)
    assert occupied > 127_000_000
    assert DEPTH > block_bits and 117_521_799-2+22 < block_bits
    print("pair exponent, contaminated, occupied", pairs, contaminated, occupied)
    eta = 2*31**2*(1+F(1, 2**820))/(83_048_000*F(".69314"))**2
    for bits in (64, 65, 69):
        net, _, triple, _, _ = projected_floor(PERIOD, bits, guard=False)
        penalty = (PERIOD-1)*(F(1, 2)-triple/3)*(eta-PAIR/L**2)
        score = net-penalty-(V+EPSILON)/L
        assert (score > F(1, 2)) == (bits > 64)
        print("bits, net floor, paired loss", bits, float(score), float(penalty))
    base = (365-75)*86400-10800-2*546_863_877*F(".0066899224")
    for scalar in (1, 65, 69):
        visits = (PERIOD+1)*scalar
        mask = PERIOD+1+(PERIOD+1)//2+69
        available = base-F(visits+mask, 1000)
        print("passes, seconds", scalar, floor(available-80-2*761_534_917*F(".001")),
              floor(available-16))


if __name__ == "__main__":
    physical()
    forward()
    compare_rows()
    transformed_sides()
    sharpen()
    product_counts()
    rotation_bound()
