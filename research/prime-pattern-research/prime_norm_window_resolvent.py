"""Small exact orbit and decoding controls, finite moment bounds and annual costs."""

from collections import Counter
from decimal import Decimal as D, getcontext
from itertools import combinations, combinations_with_replacement
from math import comb, gcd, lcm
from random import Random

from flint import fmpz, fmpz_mat, fmpz_poly

from prime_norm_window_affine import (
    DIGIT_CAP, DIGIT_LOSS, EXPONENT, G, GRH_RATE, HEIGHT, LAMBDA, LN2,
    LOSS, RAW_RATE, SQUARES, YEAR, split_exists,
)


getcontext().prec = 64
FIELD = 15_564_440_312_192_434_177
ROOT = 5**27 % FIELD
ORDER = 2**59
ADDRESS = 134_217_779
LARGE = 2**26
UPPER = (1+D(2)**-80)*3/((HEIGHT-1)*LN2)
NUISANCE = D(170)/ORDER+1/D(FIELD)+D(2)**-1000
LOG_X = (HEIGHT-1)*LN2


def v2(value):
    return (value & -value).bit_length()-1


def weight(i):
    return 1+4*i+8*ADDRESS*(i*i % ADDRESS)


def decode(word, size):
    if word == 0:
        return ()
    count = word % 4
    second, first = divmod(word//4, 2*ADDRESS)
    if count == 1:
        chosen = (first,)
    elif count == 2:
        diff = (2*second-first**2) % ADDRESS
        delta = pow(diff, (ADDRESS+1)//4, ADDRESS)
        if not delta or delta**2 % ADDRESS != diff:
            return None
        half = (ADDRESS+1)//2
        chosen = tuple(sorted((first+sign*delta)*half % ADDRESS for sign in (-1, 1)))
    else:
        return None
    if max(chosen) >= size or sum(map(weight, chosen)) != word:
        return None
    return chosen


def fields():
    rejected = 0
    for exponent in range(63, 58, -1):
        for k in reversed(range(1, 2**(64-exponent), 2)):
            q = k*2**exponent+1
            if exponent == 59 and q <= FIELD:
                continue
            assert pow(2, q-1, q) != 1
            rejected += 1
    assert FIELD-1 == 27*ORDER and pow(ROOT, ORDER//2, FIELD) == FIELD-1
    assert rejected == 17
    assert fmpz(FIELD).is_prime()
    assert ADDRESS % 4 == 3 and fmpz(ADDRESS).is_prime()
    assert not any(fmpz(p).is_prime() for p in range(2**27+3, ADDRESS, 4))
    upper = 2*(1+4*(2**27-1)+8*ADDRESS*(ADDRESS-1))
    assert upper < FIELD
    rng = Random(249)
    ranks = sorted({0, 1, 2, 3, 2**26-1, 2**26, 2**27-2, 2**27-1,
                    *rng.sample(range(2**27), 68)})
    assert decode(0, 2**27) == ()
    for i in ranks:
        assert decode(weight(i), 2**27) == (i,)
    for i, j in combinations(ranks, 2):
        word = weight(i)+weight(j)
        assert decode(word, 2**27) == (i, j)
        assert decode(word, j) is None
    assert 0+3 == 1+2 and weight(0)+weight(3) != weight(1)+weight(2)
    assert decode((weight(0)+weight(3)) % 17, 2**27) != (0, 3)
    print("field, root, larger rejects, max word, pairs", FIELD, ROOT, rejected, upper, comb(len(ranks), 2))


def period(n):
    residue, length = 3 % n, 1
    while residue != 1:
        residue = residue*3 % n
        length += 1
    return length


def determinant(n, remove):
    states = [i for i in range(n) if not remove or i != 1]
    index = {v: j for j, v in enumerate(states)}
    matrix = fmpz_mat(len(states), len(states))
    for j, v in enumerate(states):
        if 3*v % n in index:
            matrix[index[3*v % n], j] = 1
    return fmpz_poly(list(reversed(matrix.charpoly().coeffs())))


def expansion(poly, root, q):
    # Translate from the polynomial itself, without using cycle data.
    return [int(a) % q for a in poly(fmpz_poly([root, 1])).coeffs()]


def valuation(values):
    return next(j for j, a in enumerate(values) if a)


def matrix_checks():
    stats = Counter()
    z = fmpz_poly([0, 1])
    orbit = {}
    for n in range(5, 78, 2):
        if n % 3 == 0:
            continue
        full, minor = determinant(n, False), determinant(n, True)
        length = period(n)
        orbit[n] = length
        odd_part = length >> v2(length)
        for shift in range(8):
            step = 2**shift
            for t in range(1, 13):
                returned = pow(3, step*t, n) == 1
                assert returned == (t % (length//gcd(length, step)) == 0)
                assert not returned or t >= odd_part
                stats["decimations"] += 1
        assert full == minor*(1-z**length)
        stats["matrices"] += 2
        for q in (5, 7, 17, 97):
            for s in range(1, v2(q-1)+1):
                omega = next(x for x in range(2, q) if pow(x, 2**(s-1), q) == q-1)
                a, b = expansion(full, omega, q), expansion(minor, omega, q)
                whole, removed = valuation(a), valuation(b)
                multiplicity = whole-removed
                hit = length % 2**s == 0
                assert (multiplicity > 0) == hit
                assert multiplicity % q == int(hit and length % q != 0)
                stats["inseparable"] += hit and multiplicity % q == 0
                stats["extra cycles"] += whole != multiplicity
                stats["lost raw jets"] += hit and removed >= 3
                stats["wrong order"] += (not hit) and length % 2**(s-1) == 0
                stats["wrong scalar"] += hit and length % q and (-omega*pow(length, -1, q)) % q != 1
                stats["orders"] += 1
    assert all(stats[k] for k in ("inseparable", "extra cycles", "lost raw jets", "wrong order", "wrong scalar"))
    print("determinant checks", dict(stats))
    return orbit


def jets(lengths, weights, omega, q):
    # Coefficients of F through degree two, and G through degree one.
    f0, f1, f2 = 1, 0, 0
    g0, g1 = 0, 0
    for length, w in zip(lengths, weights, strict=True):
        a = 1-pow(omega, length, q)
        b = -length*pow(omega, length-1, q)
        c = -comb(length, 2)*pow(omega, max(0, length-2), q)
        g0, g1 = (g0*a+w*f0*b) % q, (g1*a+g0*b+w*(f1*b+2*f0*c)) % q
        f0, f1, f2 = f0*a % q, (f0*b+f1*a) % q, (f0*c+f1*b+f2*a) % q
    return (f0, f1, f2), (g0, g1)


def read(pair, q):
    (f0, f1, f2), (g0, g1) = pair
    if f0:
        return 0
    if f1:
        return g0*pow(f1, -1, q) % q
    if f2:
        return g1*pow(f2, -1, q) % q
    return None


def jet_checks(orbit):
    rng = Random(249)
    z = fmpz_poly([0, 1])
    stats = Counter()
    for q, omega in ((5, 4), (17, 4), (97, 8)):
        order = next(k for k in range(1, q) if pow(omega, k, q) == 1)
        for _ in range(80):
            lookups = rng.choices(list(orbit), k=rng.randrange(1, 6))
            lengths = [orbit[n] for n in lookups]
            weights = [weight(i) for i in range(len(lengths))]
            pair = jets(lengths, weights, omega, q)
            f, g = fmpz_poly([1]), fmpz_poly([0])
            for length, w in zip(lengths, weights):
                divisor = 1-z**length
                g = divisor*g+w*divisor.derivative()*f
                f *= divisor
            ef = expansion(f, omega, q)+[0]*3
            eg = expansion(g, omega, q)+[0]*2
            assert pair == (tuple(ef[:3]), tuple(eg[:2]))
            if valuation(ef) <= 2:
                expected = sum(w for w, length in zip(weights, lengths) if length % order == 0) % q
                assert read(pair, q) == expected
                stats["readable"] += 1
            else:
                assert read(pair, q) is None
                stats["overloaded"] += 1
    for hits in ((), (0,), (3,), (0, 1), (2, 17), (1, 3, 5)):
        lengths = [ORDER*(2*i+1) if i in hits else 2**32+i for i in range(18)]
        word = read(jets(lengths, [weight(i) for i in range(18)], ROOT, FIELD), FIELD)
        assert (word is None) == (len(hits) > 2)
        if word is not None:
            assert decode(word, 18) == hits
    print("translated polynomial checks", dict(stats))


def binary_window(length, index, depth, size):
    # Numerator z^(index mod length), denominator 1+z^length at z=1+w.
    pole = 1 << v2(length)
    start = depth-pole
    assert start >= 0
    answer = [0]*size
    for k in range(size-start):
        value = comb(index % length, k)
        for j in range(1, k+1):
            value += comb(length, pole+j)*answer[start+k-j]
        answer[start+k] = value % 2
    return answer


def panels():
    stats = Counter()
    for d in (4, 5, 6):
        depth = 2**d
        size = depth//2
        labels = [2**(2*d+2)+depth*(3+6*x)+1 for x in range(size)]
        periods = [period(n) for n in labels]
        good = [bool(fmpz(n).is_prime()) for n in labels]
        valid = []
        for i, n in enumerate(labels):
            t, s = divmod((n-1)//depth, depth)
            keep = not split_exists(s, t)
            valid.append(keep)
            assert (keep and periods[i] % depth == 0) == good[i]
            stats["unmasked high"] += not keep and periods[i] % depth == 0
            stats["false low"] += not good[i] and periods[i] % 4 == 0
            stats["labels"] += 1
        for seed in range(size):
            indices = [(seed+(2*seed+1)*i) % size for i in range(size)]
            window = [0]*size
            for i, x in enumerate(indices):
                if valid[x]:
                    local = binary_window(periods[x], i, depth, size)
                    window = [a ^ b for a, b in zip(window, local)]
            recovered = window.copy()
            bit = 1
            while bit < size:
                for j in range(size):
                    if not j & bit:
                        recovered[j] ^= recovered[j+bit]
                bit *= 2
            assert recovered == [good[x] for x in indices]
            stats["binary words"] += size
            stats["missing inverse"] += recovered != window
            for start in range(0, size-3, 4):
                slots = indices[start:start+4]
                lengths = [periods[x] for x in slots]
                local_root = pow(ROOT, ORDER//depth, FIELD)
                # Give proven splits a nonvanishing factor at the test root.
                masked = [length if valid[x] else 1 for x, length in zip(slots, lengths)]
                word = read(jets(masked, [weight(i) for i in range(4)], local_root, FIELD), FIELD)
                actual = tuple(i for i, x in enumerate(slots) if good[x])
                if len(actual) <= 2:
                    assert decode(word, 4) == actual
                    stats[f"decoded {len(actual)}"] += 1
                    if actual:
                        winner = labels[slots[actual[0]]]
                        assert all(pow(base, (winner-1)//2, winner) == winner-1 for base in (3, 6))
                        stats["two proofs"] += 1
                else:
                    assert word is None
                    stats["overloaded"] += 1
                hit = [i for i in range(4) if lengths[i] % 4 == 0]
                word = read(jets(lengths, [weight(i) for i in range(4)], 4, 17), 17)
                if len(hit) <= 2 and all(lengths[i] % 17 for i in hit):
                    assert word == sum(weight(i) for i in hit) % 17
                    stats["small checks"] += 1
                    if hit and not good[slots[hit[0]]]:
                        n = labels[slots[hit[0]]]
                        assert pow(3, (n-1)//2, n) != n-1 or not valid[slots[hit[0]]]
                        stats["false to proof"] += 1
        positions = [i for i, ok in enumerate(valid) if ok]
        for i, j in combinations_with_replacement(positions, 2):
            merged = labels[i]*labels[j]
            length = lcm(periods[i], periods[j])
            # Overlapping factors can change the odd part only.
            assert (pow(3, length*gcd(labels[i], labels[j]), merged) == 1)
            assert (length % depth == 0) == (good[i] or good[j])
            stats["one product"] += 1
            stats["overlap"] += i != j and gcd(labels[i], labels[j]) != 1
    assert stats["missing inverse"] and stats["overlap"] and stats["false to proof"]
    assert all(stats[f"decoded {k}"] for k in (0, 1, 2))
    print("dense panels", dict(stats))


def nuisance_checks():
    log_u = (D(EXPONENT)+D(".5"))*LN2
    t = log_u-59*LN2
    u = (G-59)*LN2
    v = G*LN2-log_u
    small = D("1.5")+4*(t.ln()+1/t)+(-v).exp()
    large = 6*(1/u+(u/v).ln())
    assert small+large < 159 < 170
    assert G > 1000 and (G-(EXPONENT-LAMBDA)) == 347
    assert 4*(LOG_X+LN2) < 2**30
    assert D(2)**-142 < RAW_RATE*D(2)**-80
    assert 6/((G-351)*LN2) < 5*RAW_RATE
    print("small and large resonance constants", float(small), float(large))

    # Rankin at exponent 79/80 for the set of possible small-order primes.
    log_product = 160/LN2*D(2)**(D(653)/80)
    assert log_product < 70_000
    assert 1-G//160+70_000 < -960_000 and 654-G//2 < -960_000
    assert D(2)**-206+(1+(EXPONENT-LAMBDA+141)*LN2)/D(2)**256 < D(2)**-205
    assert D(2)**27*(D(2)**-205+D(2)**-959999) < D(2)**-177
    print("binary decimation product log2 ceiling", float(log_product))


def block_score(n, blocks):
    z = n*GRH_RATE
    upper = n*UPPER
    empty = 1-upper
    single = z-upper**2
    gross = blocks*single*empty**(blocks-1)+comb(blocks, 2)*single**2*empty**(blocks-2)
    return gross-LOSS-DIGIT_LOSS-n*blocks*NUISANCE


def block_checks():
    # Compare all eight-slot flag sets, fixing one common slope and varying starts.
    stats = Counter()
    for mask in range(1, 256):
        for n in (2, 3, 4):
            z = D(mask.bit_count())*n/8
            if z >= 1:
                continue
            empty, single = 1-z, z-z*z
            for blocks in (2, 3, 4):
                paid = D(0)
                for step in (1, 3, 5, 7):
                    counts = [sum((mask >> ((a+i*step) % 8)) & 1 for i in range(n))
                              for a in range(8)]
                    p0, p1 = D(counts.count(0))/8, D(counts.count(1))/8
                    paid += (blocks*p1*p0**(blocks-1)+comb(blocks, 2)*p1**2*p0**(blocks-2))/4
                lower = blocks*single*empty**(blocks-1)+comb(blocks, 2)*single**2*empty**(blocks-2)
                assert paid >= lower
                stats["shared slope"] += 1
                if blocks >= 3 and lower > 0:
                    # Three identical blocks always have zero, or at least three, flags.
                    stats["same seed failures"] += 1
    assert stats["same seed failures"]
    print("coupled checks", dict(stats))
    assert LARGE*UPPER < D(".875") and 1-GRH_RATE/UPPER < D("4e-9")
    assert NUISANCE/UPPER < D("2.3e-8")
    for blocks in (4, 8, 16, 32, 64, 128, 256):
        n = LARGE//blocks
        score = block_score(n, blocks)
        print("blocks, net at 2^26 and 2^27", blocks, float(score), float(block_score(2*n, blocks)))
        if score < D(".5"):
            continue
        first = crossing(lambda m: block_score(m, blocks), n//2, n)
        print("slots, total", first, first*blocks)


def crossing(score, low, high):
    assert score(low) < D(".5") <= score(high)
    while high-low > 1:
        mid = (low+high)//2
        if score(mid) < D(".5"):
            low = mid
        else:
            high = mid
    print("adjacent", float(score(low)), float(score(high)))
    return high


def coefficient(k):
    return (-1)**k*k*(k-3)//2


def moment_score(n, degree, averaged=True):
    # Odd truncations give a lower bound, even ones an upper bound.
    lower = degree % 2
    raw, errors = D(0), D(0)
    for k in range(1, degree+1):
        c = coefficient(k)
        if not c:
            continue
        count = comb(n, k)
        use_low = (c > 0) == lower
        rate = GRH_RATE if use_low else UPPER
        if averaged:
            error = 2*k*15**(k-1)*D(2)**-142*(5*RAW_RATE)**(k-1)
            errors += abs(c)*count*error
        else:
            assert degree <= 5
            worst = D(2)**(1+25*(k-1)-142)
            rate += -worst if use_low else worst
        raw += c*count*rate**k
    gross = raw-errors if lower else raw+errors
    return gross, errors


def polynomial_net(n, degree, averaged=True):
    assert degree % 2
    return moment_score(n, degree, averaged)[0]-LOSS-DIGIT_LOSS-n*NUISANCE


def polynomial_checks():
    for degree in range(3, 16):
        for m in range(256):
            score = sum(coefficient(k)*comb(m, k) for k in range(1, degree+1))
            if m <= degree:
                assert score == int(m in (1, 2))
            else:
                assert score == (-1)**degree*(comb(m, 2)*comb(m-3, degree-2)-m*comb(m-2, degree-1))
                assert (-1)**degree*score >= 0
    checks = 0
    for width in (8, 12, 16):
        for k in range(2, 6):
            for pivots in combinations(range(width), k):
                for i in pivots:
                    # Build the scaled cardinal polynomial in the monomial basis.
                    coeffs = [1]
                    denominator = 1
                    for j in pivots:
                        if j == i:
                            continue
                        denominator *= i-j
                        coeffs = [a-j*b for a, b in zip([0]+coeffs, coeffs+[0])]
                    modulus = 2**16
                    v = v2(denominator)
                    scale = 2*pow(denominator >> v, -1, modulus)
                    for j in pivots:
                        value = sum(c*j**l for l, c in enumerate(coeffs))*scale % modulus
                        assert value == ((2 << v) % modulus if j == i else 0)
                        checks += 1
    print("cardinal polynomial checks", checks)
    for degree in range(5, 16, 2):
        for k in range(4, degree, 2):
            pair = (D(abs(coefficient(k+1)))/coefficient(k))*LARGE*UPPER/k*(UPPER/GRH_RATE)**k
            assert pair < D(".548")
        assert GRH_RATE-LARGE*UPPER**2 > D(".124")*GRH_RATE
        floor, errors = moment_score(LARGE, degree)
        assert errors < D("8.24e-19")
        n = crossing(lambda m: polynomial_net(m, degree), LARGE//2, LARGE)
        upper, _ = moment_score(LARGE, degree-1)
        print("degree, minimum, full gross bracket, net, moment debit", degree, n,
              float(floor), float(upper), float(polynomial_net(LARGE, degree)), float(errors))
    n = crossing(lambda m: polynomial_net(m, 5, False), LARGE//2, LARGE)
    print("degree five worst lifts", n, float(polynomial_net(LARGE, 5, False)))


def clock():
    for n, blocks, degree in ((61_388_288, 256, 0), (61_090_546, 1, 13), (LARGE, 1, 15)):
        words = blocks+1 if not degree else degree
        random_bytes = words*G//8
        batches = (random_bytes+41_524_200)//41_524_201
        actions = 9+max(0, degree-1)
        fixed = 75*86400+3*3600+80*batches+60+1+2*(SQUARES+1)+D(".001")*n*actions
        for ms in (0, 1):
            remaining = YEAR-fixed-ms*5*D(DIGIT_CAP)/1000
            conservative = remaining-4660*blocks
            assert conservative > 0
            print("n, bytes, actions, ms, left, conservative, per slot", n, random_bytes, actions, ms,
                  int(remaining), int(conservative), float(conservative/n))


if __name__ == "__main__":
    fields()
    jet_checks(matrix_checks())
    panels()
    nuisance_checks()
    block_checks()
    polynomial_checks()
    clock()

