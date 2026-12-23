"""Binary Euler endpoint masks, fixed dyadic rows and first-odd packet selection."""

from collections import Counter
from fractions import Fraction as Fr
from functools import reduce
from itertools import product
from math import ceil, floor, gcd, isqrt, prod
from operator import xor
from random import Random
from unittest.mock import patch

from prime_norm_half_jump import positive
from prime_norm_half_lottery_cut import coefficient
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_relabel import binary_rank, raw_polynomial, unaries
from prime_norm_prefix import H, LOSS
from prime_norm_section_shift import log_bounds
from quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice import half_trace
from structure import primes_through
from theta_decode import Field, MODULI, powers


def euler_section(limit):
    """Use E^7 = E(z) E(z^2) E(z^4), taking the 1 mod 4 section."""
    top = 4*limit+1
    mask = (1 << (top+1))-1
    radius = isqrt(top)+1
    powers = [j*(3*j-1)//2 for j in range(-radius, radius+1)]
    tape = 1
    for scale in (1, 2, 4):
        tape = reduce(xor, (tape << (scale*i) for i in powers if scale*i <= top)) & mask
    return int(format(tape, f"0{top+1}b")[::4], 2)


def section(tape, residue, stride, length):
    binary = format(tape, f"0{length}b")[::-1]
    return int(binary[residue:length:stride][::-1] or "0", 2)


def bit(tape, index):
    return 0 if index < 0 else (tape >> index) & 1


def inverse(tape, stride, length):
    mask = (1 << length)-1
    while stride < length:
        tape ^= (tape << stride) & mask
        stride *= 2
    return tape


def prefixes(tape, stride, length, b):
    base = inverse(tape, stride, length)
    return [base]+[inverse(base, stride << j, length) for j in range(b)]


def word(tapes, index):
    return sum(bit(tape, index) << j for j, tape in enumerate(tapes))


def chain(tape, stride, b, indices):
    """Descending complementary products on one tape, indexed at upper endpoints."""
    assert b >= 2
    mask = (1 << (max(indices)+1))-1
    for j in range(b-1):
        tape ^= (tape << (stride << j)) & mask
    half = stride << (b-1)
    out = [bit(tape, i) ^ bit(tape, i-half) for i in indices]
    for j in reversed(range(1, b)):
        for k, i in enumerate(indices):
            out[k] ^= bit(tape, i) << (j+1)
        if j > 1:
            tape ^= (tape << (stride << (j-1))) & mask
    for k, i in enumerate(indices):
        out[k] ^= (bit(tape, i) ^ bit(tape, i-stride)) << 1
    return out


def direct(tape, start, stride, count):
    return reduce(xor, (1+2*j for j in range(count) if bit(tape, start+j*stride)), 0)


def joint(residues, shifts):
    registers = [0, 0, 0]
    for r, data in enumerate(residues):
        y, x = divmod(r, 4)
        group = x ^ shifts[y]
        if group < 3:
            registers[group] ^= (data & 1)*(1+2*y) ^ ((data & ~1)*len(shifts))
    registers[2] &= ~1
    return registers


def ranks(shifts, b, stats):
    low = len(shifts).bit_length()-1
    for depth in range(b+1):
        rows = []
        for group in range(3):
            labels = {}
            for t in range(1 << depth):
                for y, shift in enumerate(shifts):
                    address = t*len(shifts)+y
                    labels[4*address+(group ^ shift)] = address
            if group != 2 or depth < b:
                rows.append(sum(1 << i for i in labels))
            for k in range(low+depth):
                rows.append(sum(1 << i for i, addr in labels.items() if bit(addr, k)))
        assert binary_rank(rows) == 3*(1+low+depth)-(depth == b)
        stats["ranks"] += 1


def masked():
    stats = Counter()
    rng = Random(156)
    limit = 52_000
    source = euler_section(limit)
    left, right = unaries(limit)
    assert raw_polynomial(left, right) % (1 << (limit+1)) == source
    counts = positive(96*limit+31)
    assert all(bit(source, j) == counts[96*j+31] % 2 for j in range(limit+1))
    for step, size, b in product((3, 4, 10, 16, 20), (2, 4, 16), (2, 3, 4)):
        period, turns = 4*size, 1 << b
        n = period*turns
        shifts = [[0]*size, [y % 4 for y in range(size)], [rng.randrange(4) for _ in range(size)]]
        for pattern in shifts:
            ranks(pattern, b, stats)
        for start in (step//2, n*step+1, 49*n*step//32+1):
            stop = start+(n-1)*step
            assert stop <= limit
            dyadic = step & -step
            odd = step//dyadic
            base = start//dyadic
            tape = section(source, start % dyadic, dyadic, stop+1)
            length = stop//dyadic+1
            for contiguous in (False, True):
                jump, next_r = (1, turns) if contiguous else (period, 1)
                gap = odd*jump
                starts = [base+r*next_r*odd for r in range(period)]
                ends = [i+(turns-1)*gap for i in starts]
                scans = prefixes(tape, gap, length, b)
                short = chain(tape, gap, b, ends)
                for r, end in enumerate(ends):
                    target = direct(source, start+r*next_r*step, step*jump, turns)
                    high, low = word(scans, end), word(scans, end-turns*gap)
                    assert high ^ low == short[r] == target
                    stats["omitted lower"] += high != target
                    reversed_word = direct(tape, end, -gap, turns)
                    assert reversed_word ^ target == 2*(turns-1)*(target & 1)
                    stats["wrong orientation"] += reversed_word != target
                    stats["residues"] += 1
                for shift in shifts:
                    expected = [0, 0, 0]
                    for i in range(n):
                        if not bit(source, start+i*step):
                            continue
                        if contiguous:
                            r, s = divmod(i, turns)
                        else:
                            s, r = divmod(i, period)
                        y, x = divmod(r, 4)
                        group = x ^ shift[y]
                        if group < 3:
                            expected[group] ^= 1+2*(y+size*s)
                    expected[2] &= ~1
                    assert joint(short, shift) == expected
                    stats["joint"] += 1
    for b in range(2, 19):
        turns = 1 << b
        pattern = [rng.randrange(4) for _ in range(16)]
        words = [0]*64
        expected = [0]*3
        for r in range(64):
            marks = {0, turns-1, *(rng.randrange(turns) for _ in range(17))}
            tape = sum(1 << j for j in marks)
            words[r], = chain(tape, 1, b, [turns-1])
            assert words[r] == reduce(xor, (2*j+1 for j in marks))
            group = (r % 4) ^ pattern[r//4]
            if group < 3:
                expected[group] ^= reduce(xor, (1+2*(r//4+16*j) for j in marks))
            stats["long masks"] += 1
        expected[2] &= ~1
        assert joint(words, pattern) == expected
    assert stats["omitted lower"] and stats["wrong orientation"]
    print("masked", dict(stats), "positive degrees", limit+1)
    print("full shifts, reads", 2*b-3, 3*16*(b+1), "first", b-1, 2*2*16)


def elementary_prime(value):
    return value > 1 and all(value % p for p in range(2, isqrt(value)+1))


def dyadic():
    stats = Counter()
    source = euler_section(512*32-1)
    for step, modulus in product((64, 128, 256, 512), (32, 64, 128)):
        count = step//modulus
        if not count:
            continue
        start = 49*step//64
        while (96*start+32) % (2*modulus) != modulus:
            start += 1
        for w in range(2, 6):
            n = 2**w
            size = n*step
            left, right = unaries(size-1)
            rectangle = raw_polynomial(left, right)
            clipped = rectangle & ((1 << size)-1)
            assert clipped == source % (1 << size)
            for a in range(count):
                origin = start+a*(modulus//16)
                assert origin < step
                stats["rounded past toy band"] += 64*origin >= 54*step
                expected = direct(clipped, origin, step, n)
                shift = step-1-origin
                orders = [step-1]+[step-1+(step << j) for j in range(w)]
                small = pascal((clipped << shift) % (1 << size), size)
                large = pascal((rectangle << shift) % (1 << (2*size)), 2*size)
                lower = sum(bit(large, k) << i for i, k in enumerate(orders))
                upper = sum(bit(large, k+size) << i for i, k in enumerate(orders))
                assert sum(bit(small, k) << i for i, k in enumerate(orders)) == expected
                assert lower ^ upper == expected
                stats["unclipped errors"] += lower != expected
                stats["dropped top"] += bit(expected, w)
                raw = section(clipped, origin, step, size)
                assert direct(raw, 0, 1, n) == expected
                parity = inverse(raw, 1, n)
                assert bit(parity, n-1) == expected % 2
                for i in range(n):
                    label = 96*(origin+i*step)+31
                    c, rem = divmod(label+1, modulus)
                    assert rem == 0 and c % 2 and label % 24 == 7
                    prime = elementary_prime(label)
                    assert not prime or bit(raw, i)
                    stats["extras"] += bit(raw, i) and not prime
                    path = [half_trace(label, c, modulus.bit_length()-1, signed)
                            for signed in (False, True)]
                    assert sum(path) % label == 0
                    distance = min(c % modulus, -c % modulus)
                    if distance > (c-1)//(modulus-1):
                        assert (path[0] == 0) == prime
                        stats["guarded"] += 1
                    stats["labels"] += 1
                    stats["primes"] += prime
    for modulus, f, g in product((32, 64, 128), range(1, 33), range(1, 33)):
        label = (modulus*f-1)*(modulus*g+1)
        c = (label+1)//modulus
        assert min(c % modulus, -c % modulus) <= (c-1)//(modulus-1)
        stats["factored"] += 1
    assert all(stats[key] for key in ("unclipped errors", "dropped top", "guarded", "extras"))
    print("dyadic", dict(stats))


D_BITS = 117_521_287
START_BITS = H-40-D_BITS
LOW = Fr("1.30288e-8")
HIGH = Fr("1.30289e-8")
PAIR = Fr("3.643e-15")
EXTRA = Fr("1.259e-9")
MIXED = Fr(".124")


def parameters():
    lo, hi = log_bounds(Fr(2))
    assert (H-34)*lo+log_bounds(Fr(9, 8))[0] > 99_999_999*(3*hi+log_bounds(Fr(5, 4))[1])
    assert 96*49 > 72*64 and 96*2**22 < 2**30
    assert START_BITS == 214_671_513 and START_BITS >= D_BITS-1
    assert 3*D_BITS-H-29 > 60
    assert H//2+29+128-START_BITS < -200
    assert LOW < 3/(H*hi)-Fr(1, 2**200)
    assert HIGH > 3/((H-34)*lo)+Fr(1, 2**200)
    assert LOW-Fr(1, 2**60) > Fr(1, 2**27)
    eps = (Fr(355, 113)**2/9-1)*3/((H-290)*lo)+Fr(1, 2**126)
    assert eps < EXTRA
    z = 107_335_500
    assert 2*z-(START_BITS-257) < -200
    small = [p for p in primes_through(97) if p >= 5]
    avg = prod(1+Fr(1, p*(p-1)) for p in small)
    cofactor = prod(1+Fr(p, (p-1)*(p*p-1)) for p in small)
    # The sums over omitted integers > 99 telescope. Use exp(x) <= 1/(1-x).
    assert avg/(1-Fr(1, 99)) < Fr("1.12")
    assert cofactor/(1-Fr(1001, 99000))-1 < MIXED
    assert 18*(1+Fr(1, 2**190))*Fr("1.12")/(z*lo)**2 < PAIR
    print("pair and mixed multipliers", float(avg/(1-Fr(1, 99))),
          float(cofactor/(1-Fr(1001, 99000))-1), "extra", float(eps))
    print("start bits and log2 eligible supply lower", START_BITS, START_BITS-27)


def sieve_controls():
    primes = [p for p in primes_through(511) if p >= 5]
    terms = [Fr(0)]*512
    singular = [Fr(1)]*512
    for d in range(1, 512):
        selected = [p for p in primes if d % p == 0]
        singular[d] = prod((Fr(p, p-1) for p in selected), start=Fr(1))
        if prod(selected) == d:
            terms[d] = Fr(1, prod(p-1 for p in selected))
        assert sum(terms[h] for h in range(1, d+1) if d % h == 0) == singular[d]
    for n in (2, 3, 4, 7, 8, 16, 31, 32, 64, 128, 256, 512):
        pairs = sum(2*(n-h)*singular[h] for h in range(1, n))
        expanded = 0
        for d in range(1, n):
            q, r = divmod(n, d)
            collisions = d*q*(q-1)+2*r*q
            assert d*collisions <= n*(n-1)
            expanded += collisions*terms[d]
        assert pairs == expanded < Fr("1.12")*n*(n-1)
    stats = Counter()
    for gap, f in product(range(1, 17), range(5, 101)):
        if gcd(f, 6) != 1:
            continue
        step = 6*64
        # B is forced to equal zero modulo f^2. A differs by 96*F*gap.
        start = 127
        residue = -start*pow(step, -1, f*f) % (f*f)
        divided = (start+step*residue)//(f*f)
        for p in primes:
            if p > 97:
                break
            roots = {(t % p) for t in range(p)
                     if (divided+step*t)*((divided+step*t)*f*f-96*512*gap) % p == 0}
            if gap*f % p:
                assert len(roots) == 2
            else:
                assert roots
            stats[len(roots)] += 1
    print("gaps and one/two/all-root controls", len(singular)-1, dict(stats))


def masses(w):
    n = 2**w
    return n*LOW, n*(n-1)*PAIR, n*EXTRA


def checks():
    for t, z, extras in product((Fr(0), Fr(1, 2), Fr(3, 4)), range(20), range(4)):
        value = int(z == 1 and extras == 0) if (z+extras) % 2 else t
        assert value >= t+(1-t)*z*(2-z)-int(extras > 0)
    for count in (2, 4, 8):
        for theta in (Fr(1, 100), Fr(1, 7), Fr(1, 2)):
            hit = Fr(0)
            for flags in product(range(2), repeat=count-1):
                size = count//2
                seen = 0
                while size:
                    if sum(flags[seen:seen+size]) % 2:
                        marked = sum(flags)
                        hit += theta**marked*(1-theta)**(count-1-marked)
                        break
                    seen += size
                    size //= 2
            miss = (1-(1-2*theta)**count)/(2*count*theta)
            assert hit == 1-miss
    # Each entry is (number of primes, number of extras, probability).
    laws = [[(0, 0, 83), (1, 0, 11), (2, 0, 4), (0, 1, 2)],
            [(0, 0, 80), (1, 0, 14), (1, 1, 1), (3, 0, 1), (0, 1, 4)]]
    for law in laws:
        gain = sum(Fr(p*z*(2-z), 100) for z, _, p in law)
        debit = sum(Fr(p*f, 100) for _, f, p in law)
        lower, exact = Fr(0), Fr(0)
        for r in range(1, 5):
            lower = lower+(1-lower)*gain-debit
            exact = Fr(0)
            for rows in product(law, repeat=r):
                first = next(((z, f) for z, f, _ in rows if (z+f) % 2), None)
                if first == (1, 0):
                    exact += Fr(prod(p for _, _, p in rows), 100**r)
            assert lower <= exact


def batch_floor(w, size, calls):
    mu, nu, e = masses(w)
    a = size*(mu-nu)-size*(size-1)*(2**w*HIGH)**2
    if a <= size*e:
        return 0
    # Grid display only. Certify the two threshold cases separately.
    return float(1-size*e/a)*(1-(1-float(a))**calls)-float(LOSS)


def batch_grid():
    passing = []
    for total in range(26, 29):
        for w in range(12, 23):
            for packet in range(total-w+1):
                calls = 2**(total-w-packet)
                score = batch_floor(w, 2**packet, calls)
                if score > .5:
                    passing.append((2**(total-w), calls+packet+w, total, w, packet, score))
    print("batch grid, smallest row count, then fewest bits", len(passing), min(passing))
    for w, packet in ((16, 6), (17, 0), (18, 0)):
        size = 2**packet
        calls = 2**(26-w-packet)
        mu, nu, e = masses(w)
        a = size*(mu-nu)-size*(size-1)*(2**w*HIGH)**2
        exact = (1-size*e/a)*(1-(1-a)**calls)-LOSS
        assert exact+LOSS <= Fr(".75")
        assert (exact > Fr(".5")) == (w != 18)
        assert abs(float(exact)-batch_floor(w, size, calls)) < 1e-12
        print("equal packets", w, size, calls, calls+packet+w, float(exact))


def miss(rate, power):
    """Product of even-packet probabilities with 10^-25 outward rounding."""
    scale = 10**25
    value = scale
    base = ceil(scale*(1-2*rate))
    for _ in range(power):
        value = (value*(scale+base)+2*scale-1)//(2*scale)
        base = (base*base+scale-1)//scale
    return Fr(value, scale)


def schedule():
    w = 20
    mu, nu, e = masses(w)
    a = mu-nu
    top = 2**w*HIGH+e

    def trigger(t):
        return 1-(1-(1-2*t)**128)/(256*t)

    slope = (trigger(top)-trigger(a))/(top-a)
    assert a > e and top < Fr(1, 2)
    assert slope > (a/4-e)*trigger(a)/(a*(a-e)) > 0
    score = (1-e/a)*trigger(a)-LOSS
    assert score > Fr(".54")
    assert 0 <= miss(a, 7)-(1-trigger(a)) < Fr(1, 10**21)
    print("width 20, 127 rows", float(a), float(e), float(slope), float(score))
    for w in range(12, 21):
        mu, nu, e = masses(w)
        good = mu-(1+MIXED)*nu-Fr(2**w, 2**127)
        bad = e+nu/6
        theta = good+bad
        bound = miss(theta, 26-w)
        plain = good*(1-bound)/theta-LOSS
        final = plain+good*bound
        if w <= 15:
            assert final > Fr(".5")
        print("26 bits, width, starts, no default, default", w, 2**(26-w),
              float(plain), float(final))
    assert 2**25*HIGH < Fr(".438")


def calendar(w, rows, bits, d=D_BITS, length=START_BITS, n=None):
    b, z = H-d-1, d-2
    squares, linear = 2*b+z, 4*b+z+2
    total = (365-75)*86400-10800-2*squares*Fr(".0066899224")
    packed = (rows*length+7)//8
    n = n or 2**w
    slots = rows*n
    # One pass per root, use the saved bits to bisect, then one row of address bits.
    visits = slots+n
    fixed = total-Fr(slots+visits+bits+2*rows, 1000)
    slow = floor(fixed-2*linear*Fr(".001")-ceil(Fr(packed*80, 41_524_201)))
    fast = floor(fixed-ceil(Fr(packed*16, 41_524_201)))
    print("calendar", w, rows, "proof", squares, linear, "bytes", packed,
          "slots, visits, seconds", slots, visits, slow, fast)
    assert slow > 0


def guarded_rate(slots, anchor_bits, low, high):
    """Bound one interval for the product of p/(p-1) on assigned guards."""
    ln_lo, _ = log_bounds(Fr(2))
    level = (anchor_bits-257)//2-110
    pair = 18*Fr("1.12")*(1+Fr(1, 2**190))*high**2/(level*ln_lo)**2
    joint = slots*(slots-1)*pair
    clean = slots*LOW*low-(1+MIXED)*joint-Fr(slots, 2**127)
    bad = slots*EXTRA*high+joint/6
    theta = clean+bad
    assert 0 < theta < Fr(1, 2)
    empty = miss(theta, 11)
    return clean*((1-empty)/theta+empty)-LOSS


def guarded():
    d, slots = 110_731_001, 32767
    assert 3*d-H-27 >= 60
    for v in range(55, 60):
        below = 49 << (v-46)
        count = 2*below+slots-1
        assert below+2*slots < 2**24
        for bits in (25, 26):
            # Upper bound sqrt(2^25) < 5793.
            root = 5793 if bits == 25 else 8192
            ln_hi = Fr(".69315")
            supply = Fr(2**bits-2**24, 2*bits)/ln_hi-(bits*root+24*4096)*ln_hi
            if supply < count:
                print("supply shortfall", v, bits, floor(supply), count)
                continue
            length = H-d-2*bits*count-v+2
            assert length-257 > H//2+500 and length > d
            assert 96*(below+slots) < 2**(v-30)
            low = 1+Fr(count, 2**bits)
            high = 1/(1-Fr(count, 2**24))
            separate = guarded_rate(slots, length, low, high)
            endpoints = [low+(high-low)*j/64 for j in range(65)]
            joint = min(guarded_rate(slots, length, a, b)
                        for a, b in zip(endpoints, endpoints[1:]))
            print("guard", v, bits, "supply, guards, start", floor(supply), count, length,
                  "ratio", float(low), float(high), "floors", float(separate), float(joint))
            if v >= 58:
                calendar(15, 2048, 26, d, length, slots)
                assert joint > Fr(".5")


def field_masks():
    with patch.dict(MODULI, {15: 3}):
        field = Field(15)
    generator = field.generator()
    alphabet = powers(field, generator, 32768)
    assert len(set(alphabet[:32767])) == 32767 and alphabet[-1] == alphabet[0]
    stats = Counter()
    inert = [p for p in primes_through(1000) if p > 64 and p % 3 == 2]
    for step, degree, below in product((64, 128, 256), (2, 3, 4), (0, 1, 3, 7)):
        field = Field(degree)
        n = field.order
        beta = field.generator()
        xi = field.power(beta, pow(step, -1, n))
        endpoint = (below+n-1)*step+step//4-1
        left, right = unaries(endpoint)
        tape = raw_polynomial(left, right)
        turns = range(-below, below+2*n-1)
        guards = [j for j in turns if not 0 <= j < n]
        assert len(guards) == 2*below+n-1
        for j, p in zip(guards, inert, strict=False):
            residue = (p-j*96*step) % (p*p)
            assert (residue+j*96*step) % (p*p) == p
            assert all((residue+96*step*i) % p for i in range(n))
            assert pow(-3, (p-1)//2, p) == p-1
            stats["local guards"] += 1
        assert len(inert) >= len(guards)
        # Include every possible origin in the short interval when enforcing
        # both guards is feasible. Otherwise test three actual products.
        offsets = range(step//4) if len(guards) <= 2 else (1, 2, step//4-1)
        for offset in offsets:
            start = below*step+offset
            assert (2*endpoint-start)//step <= turns.stop-1
            assert start//step == below
            raw = [j for j in turns if bit(tape, start+j*step)]
            core = [j for j in raw if 0 <= j < n]
            active = [j for j in guards if bit(tape, start+j*step)]
            expected = reduce(xor, (field.power(beta, j) for j in core), 0)
            actual = reduce(xor, (field.power(beta, j) for j in raw), 0)
            correction = reduce(xor, (field.power(beta, j) for j in active), 0)
            assert actual ^ correction == expected
            stats["negative marks"] += sum(j < 0 for j in raw)
            stats["guard omissions"] += actual != expected
            stats["origin omissions"] += field.mul(actual, field.power(xi, start)) != actual
            for weight, target in ((1, len(raw) % 2), (xi, actual)):
                lhs = [(a+step-1-start, field.power(weight, a-start)) for a, _, _ in left]
                rhs = [(b, field.power(weight, b)) for b, _ in right]
                assert coefficient(field, lhs, rhs, step, step-1) == target
                stats["Taylor coefficients"] += 1
            if len(guards) == 2:
                labels = [96*(start+j*step)+31 for j in guards]
                # Small inert primes. They must protect every core position.
                if all(any(x % p == 0 and x % (p*p) and
                           all((96*(start+i*step)+31) % p for i in range(n))
                           for p in (5, 11, 17, 23, 29, 41, 47, 53, 59)) for x in labels):
                    assert not active
                    stats["integrated"] += 1
    assert all(stats[k] for k in ("negative marks", "origin omissions", "guard omissions", "integrated"))
    print("field alphabet", generator, len(alphabet)-1, dict(stats))


def affine_masks():
    stats = Counter()
    field = Field(4)
    beta = field.generator()
    for step, odd, rows in product((64, 128, 256, 512), (1, 3, 5, 7), (2, 4, 8)):
        unit = step//16
        n = odd
        delta = unit*odd
        assert (delta-n*step) % field.order == 0
        dilation = -pow(odd, -1, 16)
        target = step-1-(rows-1)*unit
        start = step+7
        end = start+(rows-1)*delta+(n-1)*step
        left, right = unaries(end)
        origins = [start+delta*r for r in range(rows)]
        assert len({origin % step for origin in origins}) == rows
        xi = field.power(beta, pow(step, -1, field.order))
        for weight in (1, xi):
            tag = 1 if weight == 1 else beta
            actual = 0
            for value, _, _ in left:
                for other, _ in right:
                    total = value+other
                    for r, origin in enumerate(origins):
                        turn, remainder = divmod(total-origin, step)
                        if remainder == 0:
                            actual ^= field.power(tag, n*r+turn)
                            stats["extra turns"] += not 0 <= turn < n
            lhs = [(step-1+dilation*(v-start), field.power(weight, v-start))
                   for v, _, _ in left]
            rhs = [(dilation*v, field.power(weight, v)) for v, _ in right]
            result = coefficient(field, lhs, rhs, step, target)
            translated = reduce(xor, (coefficient(
                field, [(pos+unit*r, val) for pos, val in lhs], rhs, step, step-1)
                for r in range(rows)))
            assert actual == result == translated
            wrong = [(2*(step-1)-pos, val) for pos, val in lhs]
            negated = [(-pos, val) for pos, val in rhs]
            stats["wrong sign"] += coefficient(field, wrong, negated, step, target) != result
            stats["wrong order"] += coefficient(field, lhs, rhs, step, target+1) != result
            stats["wrong weight"] += field.mul(result, field.power(weight, start)) != result
            stats["packets"] += 1
            stats["injective"] += rows*n <= field.order
    assert all(stats[key] > 0 for key in ("extra turns", "wrong sign", "wrong order", "wrong weight"))
    print("affine contraction", dict(stats))


def frozen():
    stats = Counter()
    # A small separated rectangle. The field order is prime to the anchor step in S.
    anchors, slopes, period, step, origin = 24, 4, 7, 1024, 127
    n = 3
    initial = n*step % period
    if initial % 2 == 0:
        initial += period
    increments = [initial+2*period*b for b in range(slopes)]
    assert 3*increments[-1]+anchors < step
    bound = origin+96*(3*increments[-1]+anchors+n*step)
    flags = bytearray(bound+1)
    for p in primes_through(bound):
        flags[p] = 1
    for r, s in product(range(4), repeat=2):
        if r >= s:
            continue
        modulus = 96*2*period*(s-r)
        for i, j in product(range(n), repeat=2):
            direct_count = sum(flags[origin+96*(a+r*t+i*step)]*flags[origin+96*(a+s*t+j*step)]
                               for a, t in product(range(anchors), increments))
            count = 0
            for z in range(r*initial, r*increments[-1]+anchors):
                valid = [t for t in increments if 0 <= z-r*t < anchors]
                if not valid:
                    stats["empty"] += 1
                    continue
                assert valid == list(range(valid[0], valid[-1]+1, 2*period))
                first = origin+96*(z+i*step)
                second = origin+96*(z+(s-r)*valid[0]+j*step)
                values = range(second, second+modulus*len(valid), modulus)
                if gcd(second, modulus) > 1:
                    assert all(not flags[x] for x in values)
                    stats["nonunit"] += 1
                count += flags[first]*sum(flags[x] for x in values)
                stats["clipped"] += len(valid) < slopes
            assert count == direct_count
            stats["panels"] += 1
            stats["prime pairs"] += count
    assert stats["nonunit"] and stats["prime pairs"] and stats["clipped"]
    print("frozen", dict(stats))


def affine_prices(degree, calls, parity, d, start_bits, slope_bits, n):
    bits = degree+int(parity)
    rows = 2**(degree-15)
    packed = (calls*(start_bits+slope_bits)+7)//8
    slots = calls*rows*n
    b, tail = H-d-34, d-2
    squares, linear = 2*b+tail, 4*b+tail+2
    total = (365-75)*86400-10800-2*squares*Fr(".0066899224")
    after = total-Fr(2*slots+bits*calls, 1000)
    low = floor(after-2*linear*Fr(".001")-ceil(Fr(packed*80, 41_524_201)))
    high = floor(after-ceil(Fr(packed*16, 41_524_201)))
    print("prices", degree, calls, parity, "bits, bytes, slots, remaining",
          calls*bits, packed, slots, low, high)
    assert low > 0
    return low, high


def support():
    k = H//2
    level = H-59
    column_bits = 110_731_001-4
    assert column_bits+10 < k
    assert Fr(49, 64) > Fr(8, 2**8)+Fr(3, 2**24)
    assert level+20 < H and 178_011_516-36+k > level
    assert (178_011_516-36+26+k)*Fr(".694")+1 < 2**28
    assert 2*(110-3) >= 22+23+2*84
    assert 110+26+1 == 137 and 207-137-4 >= 66
    assert 2*(k-24)-k-207 == k-255
    assert 320*10**9*8*365.25*86400 < 2**67
    assert 178_011_516-11_000_000-k > 900_000
    assert k-17-(835582+3) > 900_000
    upper = Fr(355, 113)/(2*Fr("1.73205"))/(1-Fr(835582, 2**24))
    assert Fr("1.73205")**2 < 3 and upper+Fr(1, 2**100) < Fr(".955")
    counts = positive(96*2047+31)
    for i in range(2048):
        label = 96*i+31
        signed = sum((0, 1, -1)[j % 3] for j in range(1, isqrt(label)+1) if label % j == 0)
        assert signed == counts[label]
    stats = Counter()
    for size in (64, 128, 256):
        low = 32
        # Two sets of distinct low keys, with both signs of the dilation.
        for values in ([u*(3*u-1)//2 for u in range(-4, 5)],
                       [8*t*t+3*t for t in range(-5, 6)]):
            assert len({v % low for v in values}) == len(values)
            for unit in range(1, size, 2):
                for shift in (0, 1, size//2, size-1):
                    occurrences = Counter((unit*j+shift) % size//low for j in values)
                    raw = sum(1 << ((unit*j+shift) % size) for j in values)
                    transformed = pascal(raw, size)
                    clipped = transformed % (1 << (size-13))
                    for block in occurrences:
                        assert transformed >> (block*low) & ((1 << low)-1)
                        if block < size//low-1:
                            assert clipped >> (block*low) & ((1 << low)-1)
                        stats["columns"] += 1
                    collisions = sum(m*m for m in occurrences.values())
                    assert len(occurrences)*collisions >= len(values)**2
                    stats["panels"] += 1
    print("support", dict(stats), "mean upper", float(upper), "occupied log2 above", k-256)


def capped(gain, extras, start_bits, slope_bits):
    assert 0 < gain-extras < gain < 1
    for calls in range(4, 9):
        base = (gain-extras)*(1-(1-gain)**calls)/gain-LOSS
        assert base+LOSS < Fr(".75")
        attempted = (1-(1-gain+extras)**calls)/(gain-extras)
        mean = Fr(".955")*1024*32767
        stop = mean*attempted
        first = None
        for cap in (800_000_000, 900_000_000, 1_000_000_000, 2**30):
            if base-stop/cap > Fr(".5") and first is None:
                first = cap
        low, high = affine_prices(25, calls, True, 110_731_001, start_bits, slope_bits, 32767)
        print("cap test", calls, float(base), float(attempted), "all vs stopped at 2^30",
              float(base-mean*calls/2**30), float(base-stop/2**30), low-ceil(Fr(2**30, 200)))
        if first:
            print("least tested", first, float(base-stop/first), low-first//200, high-first//200)
            assert low-first//200 > 10**7
        assert (first is not None) == (calls >= 6)


def affine():
    n = 32767
    d, start_bits, guard_count = 110_731_001, 178_011_516, 835582
    assert d-4+52*guard_count+start_bits+1 == H-59-3
    assert 96*(401408+n) < 2**26
    lo = 1+Fr(guard_count, 2**26)
    hi = 1/(1-Fr(guard_count, 2**24))
    ln_lo, _ = log_bounds(Fr(2))
    z = start_bits//2-110
    within = 18*(1+Fr(1, 2**190))*Fr("1.12")*hi**2/(z*ln_lo)**2
    small_primes = primes_through(6000)
    for degree in (22, 23, 24, 25):
        with patch.dict(MODULI, {25: 0x9}):
            field = Field(degree)
        beta = field.generator()
        period = field.order
        rows = 2**(degree-15)
        slope_bits = start_bits-(2*degree-14)
        assert slope_bits > H//2+400
        assert 2*period*rows < 2**(start_bits-slope_bits)
        assert 0 < n*rows <= period
        primes = {p for p in small_primes if period % p == 0}
        residual = period
        for p in primes:
            while residual % p == 0:
                residual //= p
        if residual > 1:
            assert elementary_prime(residual)
            primes.add(residual)
        assert all(p < 2**24 for p in primes)
        assert all(field.power(beta, period//p) != 1 for p in primes)
        step = pow(2, H-59, period)
        xi = field.power(beta, pow(step, -1, period))
        assert field.power(xi, step) == beta
        for p in (2**24+1, 2**24+7):
            # Representative unit products for the congruence, not guard lists.
            if gcd(p, period) != 1:
                continue
            offset = pow(2, d-4, period)*pow(p, 2*guard_count, period)
            initial = n*step*pow(offset, -1, period) % period
            if initial % 2 == 0:
                initial += period
            assert 0 < initial < 2*period
            for r, i in product((0, rows-1), (0, n-1)):
                assert field.power(xi, offset*initial*r+step*i) == field.power(beta, r*n+i)
        excess = Fr(0)
        for gap in range(1, rows):
            active = {p for p in primes if p > 3}
            active.update(p for p in small_primes if 3 < p <= gap and gap % p == 0)
            excess = max(excess, 2**len(active)*prod(Fr(p, p-1) for p in active))
        across = (HIGH*hi)**2*(1+excess/n)+Fr(1, 2**200)
        mu = rows*n*LOW*lo
        nu = rows*n*(n-1)*within+rows*(rows-1)*n*n*across
        extras = rows*n*hi*EXTRA
        gain = mu-nu
        print("affine", degree, sorted(primes), "excess", float(excess),
              "moments", float(mu), float(nu), float(extras))
        assert gain > extras
        if degree == 25:
            capped(gain, extras, start_bits, slope_bits)
        for parity in (True, False):
            # No parity bit means a pair can terminate the search unsuccessfully.
            penalty = 0 if parity else nu/2
            rate = gain+penalty
            for calls in range(1, 41):
                value = (gain-extras)*(1-(1-rate)**calls)/rate-LOSS
                if value > Fr(".5"):
                    break
            assert Fr(".5") < value < Fr(".74")
            print("passing", degree, parity, calls, float(value))
            affine_prices(degree, calls, parity, d, start_bits, slope_bits, n)
            if degree == 23:
                score = (gain-extras)*(1-(1-rate)**10)/rate-LOSS
                print("ten", parity, float(score))
                assert calls <= 10
        for t, count, extra in product((Fr(0), Fr(".5"), Fr(".75")), range(16), range(3)):
            utility = int(count == 1 and extra == 0) if count+extra else t
            bound = t+(1-t)*count*(2-count)-t*count*(count-1)/2-extra
            assert utility >= bound


if __name__ == "__main__":
    masked()
    dyadic()
    parameters()
    sieve_controls()
    checks()
    batch_grid()
    schedule()
    calendar(20, 127, 27)
    calendar(15, 2048, 26)
    guarded()
    field_masks()
    affine_masks()
    frozen()
    affine()
    support()
