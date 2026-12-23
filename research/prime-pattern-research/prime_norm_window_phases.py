"""Two completions and exact phase counts for a ternary sign trace."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd

from flint import arb, ctx

from prime_norm_half_lottery_carries import cyclic_product, rotate
from prime_norm_window_directions import valuation
from prime_norm_window_signs import normalized
from prime_norm_window_ternary import axis, square_root
from prime_norm_window_trace import reduce_word, theta


def energy(t):
    return 3*(16*t+3)**2


def word(indices, q):
    result = 0
    for j in indices:
        result ^= 1 << (j % q)
    return result


def reduced(value, q):
    return reduce_word(value, q//3)


def units(q):
    return [i for i in range(q) if i % 3]


def phase_count(deltas, depth):
    q = 3**depth
    label = (1+deltas[0]) % 3
    if label % 3 == 0:
        return 2*q//3
    if label % 3 == 2:
        return q//3
    half = depth//2
    orders = [depth if x % q == 0 else valuation(x % q, 3) for x in deltas]
    stop = max(min(v, depth-1-v) for v in orders)
    return 2*(sum(3**(depth-1-2*i) for i in range(1, stop+1)) + int(max(orders) >= half))


def panel(depth, target, sites, centers, stats):
    q = 3**depth
    n = 32*target+31
    energies = [energy(t) for t in sites]
    distinct = len({f % (q//3) for f in energies}) == len(sites)
    roots = [normalized(target, t, depth) for t in sites]
    expected = word((s*2*w for w in roots for s in (1, -1)), q)
    base = [(a, (-n*a-pow(16*a, -1, q)) % q, word((a*f for f in energies), q))
            for a in units(q)]
    for center in centers:
        groups = defaultdict(int)
        for a, phase, value in base:
            groups[(phase+a*center) % q] ^= rotate(value, -a*center, q)
        total = 0
        for p, coefficient in groups.items():
            total ^= rotate(coefficient, p, q)
        assert reduced(total ^ expected, q) == 0
        count = sum(bool(reduced(v, q)) for v in groups.values())
        prediction = phase_count([f-center for f in energies], depth)
        if distinct:
            assert count == prediction
            assert len(sites) == 1 or count >= 2*q//27
            stats["centers"] += 1
            stats["two phases"] += count == 2
        else:
            stats["noninjective miss"] += prediction != count
    if not distinct:
        return
    for p in range(1, depth):
        small = 3**p
        h = min(p, depth-p)
        fibers = defaultdict(int)
        for a, phase, value in base:
            fibers[a % small] ^= rotate(value, phase, q)
        predicted = 2*3**(p-h)*len({f % 3**h for f in energies})
        assert predicted == sum(bool(reduced(v, q)) for v in fibers.values())
        stats["frequency cuts"] += 1
        if 2*p <= depth:
            direct = defaultdict(int)
            for w in roots:
                for sign in (1, -1):
                    a = sign*pow(16*w, -1, small) % small
                    direct[a] ^= 1 << (-sign*2*w % q)
            assert all(reduced(v ^ direct[a], q) == 0 for a, v in fibers.items())
            stats["low folds"] += 1


def phase_tests():
    stats = Counter()
    for size in range(1, 5):
        for sites in combinations(axis(16, 8), size):
            panel(4, 9, sites, range(81), stats)
    for depth in (4, 6, 8):
        q = 3**depth
        for target in (0, 51, 210):
            sites = list(axis(16 if depth < 8 else 64, 8))
            centers = [0, 1, 2, energy(sites[0]), energy(sites[-1])+q//3]
            panel(depth, target, sites, centers, stats)
            panel(depth, target, sites[:1], centers, stats)
            panel(depth, target, [1, 1], centers, stats)
            panel(depth, target, [1, 1+q//9, 1+2*q//9], centers, stats)
    for n, size in ((4, 64), (6, 712), (8, 6448), (10, 57952)):
        c = 3**(n-1)
        squares = {(16*t+3)**2 % c for t in axis(size, 8)}
        assert size % 3 == 1 and 12*len(squares) == size+c+17
        stats["middle"] += 1
    assert stats["noninjective miss"] and stats["two phases"]
    print("phases", dict(stats))


def unary(size, q):
    return word((4*j*j for j in range(1, 2*size, 2) if j % 3), q)


def kernel_tests():
    stats = Counter()
    for depth in range(1, 7):
        q = 3**depth
        for size in (1, 2, 4, 8, 16, 32, 64, 128):
            oriented = flipped = 0
            for b in units(q):
                shift = -b*b*pow(16, -1, q)
                value = word((shift+j*b for j in range(1-2*size, 2*size, 2)), q)
                if b % 3 == 1:
                    oriented ^= value
                else:
                    flipped ^= value
            assert reduced(oriented ^ flipped, q) == 0
            reference = unary(size, q)
            if q == 3:
                assert reduced(oriented ^ reference, q)
                stats["exception"] += 1
            else:
                assert reduced(oriented ^ reference, q) == 0
                stats["kernels"] += 1
            folded = min(size % q, (-size) % q)
            assert unary(folded, q) == reference
            stats["full-unit loss"] += bool(reduced(oriented, q))
            stats["unfiltered"] += bool(reduced(
                reference ^ word((4*j*j for j in range(1, 2*size, 2)), q), q))
    for size, depth in ((8, 4), (16, 6), (64, 8)):
        modulus = 3**depth
        for t0 in range(0, 96, 3):
            n = 32*t0+31
            answer = 0
            for k in range(2, depth+1):
                q = 3**k
                S = word((energy(t) for t in axis(size, 8)), q)
                product = rotate(cyclic_product(S, unary(size, q), q), -n, q)
                bit = ((product >> (q//3)) ^ (product >> (2*q//3))) & 1
                roots = [normalized(t0, t, k) for t in axis(size, 8)]
                E = word((2*sign*w for w in roots for sign in (-1, 1)), q)
                clipped = word(range(1-2*size, 2*size, 2), q)
                operand = cyclic_product(E, clipped, q)
                assert bit == (operand ^ (operand >> (q//3))) & 1
                answer ^= bit
                stats["layers"] += 1
            true_count = sum(abs(2*normalized(t0, t, depth)-modulus) < 2*size
                             for t in axis(size, 8))
            assert answer == true_count % 2
            stats["addresses"] += 1
            stats["marks"] += answer
    print("kernels", dict(stats))


def dual_tests():
    stats = Counter()
    for depth, size in ((4, 8), (6, 24), (6, 48), (8, 64)):
        q = 3**depth
        period = q//3
        U = 3**(depth//2)
        width = U//3
        for target in (0, 27, 57):
            n = 32*target+31
            z = square_root(n, depth)
            free = axis(size, 8)
            forward = 0
            folded = defaultdict(int)
            for b in range(period):
                h = word((3*b*(16*t+3) for t in free), q)
                s = square_root(1+12*b*b, depth)
                phase = z*s*pow(2, -1, q) % q
                forward ^= rotate(h, phase, q)
                folded[b % U] ^= rotate(h, phase, q)
                if b:
                    reflected = word((-3*b*(16*t+3) for t in free), q)
                    canceled = not reduced(h ^ reflected, q)
                    assert canceled == (b*len(free) % period == 0)
                    stats["paired zeros"] += canceled
                    stats["reflected pairs"] += 1
            oracle = word((2*normalized(target, t, depth) for t in free), q)
            assert reduced(forward ^ oracle, q) == 0
            for a in range(U):
                s = square_root(1+12*a*a, depth)
                phase = z*s*pow(2, -1, q) % q
                chosen = [16*t+3 for t in free if ((16*t+3)*s+2*z*a) % width == 0]
                prediction = word((phase+3*a*y for y in chosen), q)
                assert reduced(folded[a] ^ prediction, q) == 0
                stats["blocks"] += 1
                stats["wide multiple"] += len(chosen) > 1
            if len(free) < width:
                assert sum(bool(reduced(v, q)) for v in folded.values()) == 3*len(free)
                stats["short axes"] += 1
    assert stats["wide multiple"] and stats["paired zeros"]
    print("dual", dict(stats))



def chart_tests():
    stats = Counter()
    for depth, size in ((4, 16), (5, 16), (6, 16)):
        Q = 3**depth
        q = Q//3
        active = {(16*t+3) % q for t in axis(size, 8)}
        length = len(active)
        for n in (31, 2143, 2527):
            W = [square_root(n-3*y*y, depth)*pow(2, -1, Q) % Q for y in range(q)]
            k = [(w+1)//3 for w in W]
            assert all((w+1) % 3 == 0 for w in W)
            shifts = range(1-2*size, 2*size, 2)
            common = word(((j-1)//3 for j in shifts if j % 3 == 1), q)
            for y, w in enumerate(W):
                raw = word(((j+s*w)//3 for s in (1, -1) for j in shifts
                            if (j+s*w) % 3 == 0), q)
                predicted = rotate(common, k[y], q) ^ rotate(common, -k[y], q)
                assert reduced(raw ^ predicted, q) == 0
                stats["relative"] += 1
            for p in range(depth):
                g = 3**p
                m = q//g
                choices = range(m) if m <= 27 else (0, 1, 2, 3, 17, 36)
                for c in choices:
                    if g != 1 and gcd(c, m) != 1:
                        continue
                    before = after = 0
                    for y0 in range(g):
                        ys = range(y0, q, g)
                        indices = [i for i, y in enumerate(ys) if y in active]
                        for j in range(m):
                            phase = [g*(c*i*i+j*i) % q for i in range(m)]
                            signal = word((phase[i] for i in indices), q)
                            original = projected = 0
                            for y, f in zip(ys, phase, strict=True):
                                original ^= rotate(theta(W[y], Q), 3*f, Q)
                                projected ^= rotate(theta(k[y], q), f, q)
                            assert reduced(original, Q)
                            if not reduced(projected, q):
                                if g > 1:
                                    assert (3*y0*y0-n+4) % (3*g) == 0
                                stats["projected zeros"] += 1
                            if reduced(signal, q):
                                before += 1
                                after += bool(reduced(projected, q))
                            stats["outputs"] += 1
                    assert before >= length
                    if depth == 6:
                        assert after >= length-1
                        assert m == 1 or after > length
                        stats["attained"] += after == length-1
                    stats["charts"] += 1
    assert stats["attained"]
    print("charts", dict(stats))


def split_tests():
    stats = Counter()
    for L in (2, 4, 8):
        for depth in range(2, 9):
            q = 3**depth
            determinants = {0: 1}
            for i in range(L):
                table = defaultdict(int)
                for mask, value in determinants.items():
                    for j in range(L):
                        if mask & (1 << j) or not (2*(i+L*j)+1) % 3:
                            continue
                        table[mask | (1 << j)] ^= rotate(value, 32*L*i*j, q)
                determinants = table
            full = bool(reduced(determinants.get((1 << L)-1, 0), q))
            if L % 3 == 2 and L**3 < 2*q:
                assert full
                stats["certified"] += 1
            stats["singular"] += not full
            stats["checked"] += 1
    assert stats["singular"]
    print("dyadic splits", dict(stats))


def witnesses():
    ctx.prec = 144
    m, K = 166096402, 209590324
    starts = ((31, 40630855, 3473), (223, 40628679, 5074),
              (223, 40632908, 1962), (31, 40635084, 361))
    additional = ((31, 40630802, 3512), (223, 40635547, 20), (223, 40635494, 59),
                  (223, 40632855, 2001), (31, 40635031, 400))
    panel = [(base, a-8458*i, b+6224*i) for base, a, b in starts for i in range(3)]
    log2, log17, log47 = [arb(x).log() for x in (2, 17, 47)]
    modulus = 25*121*288
    h = pow(3, K-2, 121)
    residues = set()
    for base, a, b in [*panel, *additional]:
        r = pow(17, a, modulus)*pow(47, b, modulus) % modulus
        v = base*r*r % modulus
        assert r % 16 in (1, 15)
        assert v % 96 == 31 and (v+96*h) % 11 == 0 and (v+96*h) % 121
        ratio = (a*log17+b*log47-m*log2).exp()
        tag = base*ratio**2/96
        assert arb(".07001") < tag < arb(".094")
        if (base, a, b) in panel:
            assert tag > arb(".0937")
            residues.add((v % 25, (v-31)//96 % 3))
        roots = [(x, y) for x in range(1, 9) for y in range(1, 10)
                 if 4*x*x+3*y*y == base]
        assert roots == [(1 if base == 31 else 7, 3)]
        assert max(roots[0])*ratio < arb("1.99")
    for u in range(25):
        if u % 5:
            for s in range(3):
                assert any(v % 5 == u % 5 and v != u and e != s for v, e in residues)
    assert len(residues) == 12
    print("witnesses", len(panel), "extras", len(additional), "covers", 60)



if __name__ == "__main__":
    phase_tests()
    kernel_tests()
    dual_tests()
    chart_tests()
    split_tests()
    witnesses()
