"""One additive primitive orbit, its tower traces and balanced support."""

from bisect import bisect_right
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod

import numpy as np
from flint import arb, ctx

from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from structure import primes_through


def first_power(bound):
    q = 1
    while q <= bound:
        q *= 3
    return q


def admitted(d, e, a):
    k = d.bit_length()-1
    j = e.bit_length()-1
    return (k+j < 2*a-1 or (k+j == 2*a-1
            and (16*d < 23*2**k or 16*e < 23*2**j)))


@cache
def product_counts(n, a):
    full = cut = split = 0
    for d in divisors(n):
        e = n//d
        if selected(d) and in_box(d, e, a):
            full += 1
            if admitted(d, e, a):
                cut += 1
                split += d % 8 == e % 8 and d % 8 in (1, 7)
    return full % 2, cut % 2, split % 2


def tables(a):
    """Literal dyadic products. Remove the two upper fractions directly."""
    x = 2**a
    full, cut, split = np.zeros((3, 2*x*x), dtype=np.uint8)
    for j in range(1, 2*a):
        cap = 2**(2*a-j)
        for d in range(2**j+1, 2**(j+1), 2):
            if d % 3 == 0 or not selected(d):
                continue
            full[d:d*cap:2*d] ^= 1
            end = cap if 16*d < 23*2**j else (23*cap+31)//32
            cut[d:d*end:2*d] ^= 1
            if d % 8 in (1, 7):
                split[d*(d % 8):d*end:8*d] ^= 1
    for table in (full, cut, split):
        table[::3] = 0
    assert np.bitwise_xor.reduce(full) == a % 2
    return full, cut, split


def literal_orbit(exponents, q, stats):
    """Sum actual conjugates in F₂[z]/(1+z^h+z^(2h)), h=q/3."""
    h = q//3
    root = 1
    orbit = []
    for _ in range(h):
        orbit.append(root)
        root = root*pow(2, 32, q) % q
    assert root == 1 and set(orbit) == set(range(1, q, 3))
    answers = []
    for sign in (1, 2):
        terms = sign*np.array(orbit)[:, None]*exponents % q
        parts = np.bincount(terms.ravel(), minlength=q).reshape(3, h) % 2
        parts[:2] ^= parts[2]
        assert not parts[:2, 1:].any()
        answers.append(int(parts[0, 0]+2*parts[1, 0]))
        stats["primitive phases"] += h
    assert answers[1] == (0, 1, 3, 2)[answers[0]]
    stats["conjugate pairs"] += 1
    return answers[0]


def conductor_checks(n, q, tables_at_height, answer, stats):
    full, cut, split = tables_at_height
    total = int(np.bitwise_xor.reduce(full))
    assert total == 1
    period = 1
    while period < q:
        h, period = period, 3*period
        contribution = 0
        for r in (1, 2):
            contribution ^= int(np.bitwise_xor.reduce(full[(n+r*h) % period::period]))
        if q <= 2187:
            exponents = np.flatnonzero(full)-n
            assert literal_orbit(exponents, period, stats) >> 1 == contribution
        total ^= contribution
        assert total == int(np.bitwise_xor.reduce(full[n % period::period]))
        stats["conductor checks"] += 1
        stats["zero contributions"] += not contribution
    assert total == answer
    if q <= 2187:
        selected_products = np.flatnonzero(full)
        same = selected_products[selected_products % 4 == 1]-n-q//3
        assert literal_orbit(same, q, stats) >> 1 == answer
        short = np.flatnonzero(cut)
        assert literal_orbit(short[short % 4 == 1]-n, q, stats) == answer
        assert literal_orbit(np.flatnonzero(split)-n, q, stats) == answer


def trace_answers(n, a, q, literal, stats):
    x = 2**a
    h = q//3
    answer = len(divisors(n))//2 % 2
    assert n % 8 == 1 and n % 3
    if literal is not None:
        conductor_checks(n, q, literal, answer, stats)
    raw = same = cut = eight = split = 0
    # Encode 1, omega and omega² as 1, 2, 3 in the binary basis of GF(4).
    for j in range(-((n-1)//h), (2*x*x-1-n)//h+1):
        value = n+j*h
        if value % 2 == 0:
            continue
        full_bit, cut_bit, split_bit = product_counts(value, a)
        if literal is not None:
            assert tuple(int(v[value]) for v in literal) == (full_bit, cut_bit, split_bit)
        phase = (1, 2, 3)[j % 3]
        raw ^= full_bit*phase
        if value % 4 == 1:
            same ^= full_bit*phase
            cut ^= cut_bit*phase
        if value % 8 == 1:
            eight ^= full_bit*phase
        split ^= split_bit*phase
    # Multiplication by omega² then binary trace extracts the first coordinate.
    correct = same & 1
    assert correct == answer == eight == split
    if 23*x*x <= 64*h:
        assert cut == answer
    else:
        stats["outside trim bound"] += 1
        stats["trim exceptions"] += cut != answer
    stats["wrong direction"] += (correct ^ (same >> 1)) != answer
    stats["missing same sign"] += (raw & 1) != answer
    stats["only one untrimmed orbit"] += same != answer
    shorter = 0
    step = 16*(h//3)
    for j in range(-((n-1)//step), (2*x*x-1-n)//step+1):
        value = n+j*step
        bit = product_counts(value, a)[1]
        shorter ^= bit*(1, 2, 3)[j % 3]
    if 23*x*x <= 16*step:
        assert shorter == answer
    else:
        stats["outside shorter bound"] += 1
        stats["shorter exceptions"] += shorter != answer
    return answer, same, cut, raw, shorter


def miniature():
    stats = Counter()
    decoder = Decoder(362)
    field = decoder.field
    omega = field.generator(3)
    for a in range(5, 20, 2):
        x = 2**a
        q = first_power(x*x)
        literal = tables(a) if a <= 9 else None
        for wheel, u in product((1, 7), range(1, 12, 2)):
            slopes = range(1, isqrt(x-2)//(wheel*u)+1, 2)
            if not slopes:
                continue
            word = first = other = cut_word = raw_word = short_word = 0
            for index, t in enumerate(slopes):
                n = (x-1)**2-x*(wheel*u*t)**2
                answer, same, cut, raw, short = trace_answers(n, a, q, literal, stats)
                tag = decoder.tags[index]
                word ^= tag*answer
                high = field.mul(omega, tag)
                low = tag ^ high
                # The two shifted conjugate traces carry the same unsquared tag.
                first ^= (0, low, tag, high)[same]
                other ^= (0, high, tag, low)[same]
                cut_word ^= (0, tag, high, low)[cut]
                raw_word ^= (0, tag, high, low)[raw]
                short_word ^= (0, tag, high, low)[short]
                if a >= 9:
                    stats["labels"] += 1
            assert first ^ other == word
            if 23*x*x <= 64*(q//3):
                assert cut_word == word
            if 23*x*x <= 256*(q//9):
                assert short_word == word
            if a >= 9:
                stats["batches"] += 1
                stats["cut word misses"] += cut_word != word
                stats["short word misses"] += short_word != word
                stats["missing conjugate"] += first != word
                stats["squaring all tags"] += first ^ field.mul(first, first) != word
                stats["raw word misses"] += raw_word != word
        product_counts.cache_clear()
    print("Ternary primitive traces", dict(stats))
    assert stats["labels"] == 1528 and stats["batches"] == 65
    for key in ("wrong direction", "missing same sign", "only one untrimmed orbit",
                "missing conjugate", "squaring all tags", "raw word misses"):
        assert stats[key], key


def balanced_support():
    stats = Counter()
    for a in (25, 27, 29):
        x = 2**a
        limit = x//2**13
        primes = [p for p in primes_through(limit) if p > limit//2]
        # Choose a miniature m just above X/2^25 and a positive radius.
        u = isqrt(x//2**25)+1
        u |= 1
        m = u*u
        n = (x-1)**2-x*m
        q = first_power(x*x)
        h = q//3
        assert 8*x*m > limit**2 and 39*x*x < 128*h
        for left, base, right, modulus in ((9, 128, 25, 128), (23, 32, 15, 64)):
            first = [p for p in primes if p % base == left]
            second = [p for p in primes if p % modulus == right]
            seen = set()
            for p, r in product(first, second):
                if gcd(p*r, (x-1)*u) != 1:
                    continue
                assert selected(p) != selected(r) and not selected(p*r)
                assert admitted(p, r, a) and p % 8 == r % 8
                assert p*r-8*x*m < 0
                coordinate = (p*r-n) % h
                assert coordinate not in seen
                seen.add(coordinate)
                delta = p*r-n
                valuation = 0
                while delta % 3 == 0:
                    valuation += 1
                    delta //= 3
                stats["level "+str(min(valuation, 4))] += 1
                stats["prime pairs"] += 1
    assert all(stats["level "+str(level)] for level in range(4))
    print("Nonzero coordinates", dict(stats))


def mixed_orders():
    return sorted(2**i*3**j for i in range(10) for j in range(7)
                  if 2**i*3**j < 729)


def sumset_checks():
    stats = Counter()
    # For a cyclic quotient of order d, the stabilizer has index d.
    # Small quotients also inherit surjectivity from any covered divisor.
    for d in mixed_orders():
        covered = max(i for i in divisors(d) if 96*i <= 10_000)
        least = max(covered, 2515*d//10_000+1)
        bound = min(2*least-1, d)
        assert 2_000*bound > 1_001*d, (d, covered, bound)
        stats["quotients"] += 1
        if d == 162:
            assert covered == 81 and 2*(2515*d//10_000+1)-1 == 81
    for g in (1, 3, 9, 27, 81, 243, 729, 8, 48, 162, 216, 432, 486):
        points = np.arange(g)
        length = 2515*g//10_000+1
        for step in (1, 2, 3, 5):
            # Order by the image under multiplication. Nonunits give periodic sets.
            a = np.flatnonzero((points*step % g) < length)
            b = np.flatnonzero((points*step-1) % g < length)
            if not len(b):
                b = a
            mask = np.zeros(g, dtype=bool)
            mask[(a[:, None]+b) % g] = True
            d = next(i for i in divisors(g) if np.array_equal(mask, np.roll(mask, i)))
            lower = (len(set(a % d))+len(set(b % d))-1)*(g//d)
            assert mask.sum() >= lower
            stats["Kneser subsets"] += 1
            stats["ignored stabilizer failures"] += int(mask.sum() < len(a)+len(b)-1)
            covered = [i for i in divisors(g) if 96*i <= 10_000]
            if all(10_000*len(s) > 2515*g and len(set(s % i)) == i
                   for i in covered for s in (a, b)):
                assert 2_000*mask.sum() > 1_001*g
                stats["projected subsets"] += 1
        if g % 2 == 0:
            continue
        # Near-maximal point mass, spread over consecutive or permuted classes.
        for step in (1, 2, 5):
            pmf = np.clip(1-(points*step % g)*2.41/g, 0, 2.41/g)
            assert abs(pmf.sum()-1) < 1e-12
            spectrum = np.fft.fft(pmf)
            energy = np.abs(spectrum[1:])**2
            assert energy.sum() <= 1.41+1e-10
            assert 2*energy.max(initial=0) <= energy.sum()+1e-10
            corr = np.fft.ifft(spectrum**3*np.fft.fft(np.roll(pmf, 1))).real
            assert np.min(g*corr) >= .00595-1e-10
            stats["Fourier targets"] += g
    assert stats["ignored stabilizer failures"] > 0
    print("Cyclic checks", dict(stats))


def chosen_four(primes, last, modulus, residue):
    pairs = {}
    for p, q in combinations(primes, 2):
        pairs.setdefault(p*q % modulus, []).append((p, q))
    for r, s in product(primes, last):
        if r == s:
            continue
        other = residue*pow(r*s, -1, modulus) % modulus
        for p, q in pairs.get(other, ()):
            if p != r and p != s and q != r and q != s:
                return p, q, r, s
    raise AssertionError((modulus, residue))


def four_support():
    stats = Counter()
    primes = [p for p in primes_through(2**18) if p > 2**17]
    x = 2**49
    for u in (2049, 2051):
        target = (x-1)**2-x*u*u
        assert 8*x*u*u > 2**72
        allowed = [p for p in primes if gcd(p, (x-1)*u) == 1]
        for r in range(5):
            ternary = 3**(r+1)
            wanted = target+3**r if r else -target
            for c, odd in [(0, 0), (5, 3), *product(range(6, 11), (1, 3))]:
                # The original construction has no additional 2-adic constraint.
                binary = 2**(c+2) if c else 1
                goal = 1+odd*2**c
                residue = wanted+ternary*((goal-wanted)*pow(ternary, -1, binary) % binary)
                left = [p for p in allowed if p % (32 if c else 64) == 9 and p % 3 == 1]
                right = [q for q in allowed if q % (32 if c else 256) == (9 if c else 65)
                         and q % 3 == wanted % 3]
                factors = chosen_four(left[:48], right[:64], binary*ternary, residue)
                n = prod(factors)
                assert (n-target) % ternary in (3**r, 2*3**r)
                assert n < 8*x*u*u and n % binary == goal % binary
                divs = [prod(s) for j in range(5) for s in combinations(factors, j)]
                assert len(set(divs)) == 16
                assert all(d % 8 == 1 and admitted(d, n//d, 49) for d in divs)
                if not c:
                    for j in range(1, 4):
                        for subset in combinations(factors[:3], j):
                            p = prod(subset)
                            assert selected(p) == selected(p*factors[3])
                            stats["toggles"] += 1
                if c >= 6:
                    for d in divs[1:-1]:
                        assert selected(d) != selected(n//d)
                        stats["proper divisors"] += 1
                bit = sum(map(selected, divs)) % 2
                reduced = sum(map(selected, divs[1:-1])) % 2
                assert reduced == (c != 5)
                assert bit == (c != 5 and odd != 1)
                stats["quadruples"] += 1
                stats["five-bit failures"] += c == 5
                stats["terminal failures"] += odd == 1
    print("Prime quadruples", dict(stats))


def trace_support():
    """Explicit reductions before and after summing all tags at toy widths."""
    stats = Counter()
    for a in (5, 7, 9):
        x = 2**a
        h = first_power(x*x)//3
        split = np.flatnonzero(tables(a)[2])
        decoder = Decoder(isqrt(x))
        field = decoder.field
        omega = field.generator(3)
        for u in (1, 3):
            labels = [(x-1)**2-x*(u*t)**2 for t in range(1, isqrt(x-2)//u+1, 2)]
            rows = []
            for i, n in enumerate(labels):
                tag = decoder.tags[i]
                values = np.asarray([tag, field.mul(omega, tag), tag ^ field.mul(omega, tag)],
                                    dtype=np.uint32)
                rows.append((split-n, values))
            if not rows:
                continue
            degree = h
            current = None
            while True:
                mask = np.zeros(degree, dtype=np.uint32)
                for deltas, values in rows:
                    live = deltas[deltas % (h//degree) == 0]
                    np.bitwise_xor.at(mask, live//(h//degree) % degree, values[live//h % 3])
                if current is not None:
                    assert np.array_equal(current[::3], mask)
                    stats["relative descents"] += 1
                if degree == 1:
                    expected = decoder.encode([i for i, n in enumerate(labels)
                                               if len(divisors(n))//2 % 2])
                    assert mask[0] == expected
                    stats["final words"] += 1
                    break
                stats["full degrees"] += bool(mask[1::3].any() or mask[2::3].any())
                current = mask
                degree //= 3
    print("Weighted projections", dict(stats))


def clipped_support():
    stats = Counter()
    for a, wheel, u in product(range(9, 20, 2), (1, 7), range(1, 12, 2)):
        x = 2**a
        labels = [(x-1)**2-x*(wheel*u*t)**2
                  for t in range(1, isqrt(x-2)//(wheel*u)+1, 2)]
        if len(labels) < 2:
            continue
        gap = labels[-2]-labels[-1]
        assert gap == 8*(len(labels)-1)*x*(wheel*u)**2
        for top in (labels[0], x*x):
            low = top*(2**15-1)**4//2**60+1
            assert labels[-1] < low and top-gap < low
            assert all(low+n-labels[-1] > top for n in labels[:-1])
            assert top-gap+labels[-2]-labels[-1] == top
            stats["tested strips"] += 1
            stats["other slopes"] += len(labels)-1
    # A larger miniature gives enough nearby primes for an inside-range test.
    x, u = 2**35, 11
    labels = [(x-1)**2-x*(u*t)**2 for t in range(1, isqrt(x-2)//u+1, 2)]
    gap = labels[-2]-labels[-1]
    center = isqrt(x)
    primes = [p for p in primes_through(center+4096)
              if p > center-4096 and p % 32 == 9 and gcd(p, (x-1)*u) == 1]
    for top in (labels[0], x*x):
        bottom = top*(2**15-1)**4//2**60
        examples = []
        for p, q, s in combinations(primes, 3):
            partial = p*q*s
            lo = bisect_right(primes, max(s, bottom//partial))
            hi = bisect_right(primes, top//partial)
            for t in primes[lo:hi]:
                n = partial*t
                if n % 256 != 193:
                    continue
                assert labels[-1] < top-gap < n <= top
                assert not selected(n)
                factors = (p, q, s, t)
                for size in range(1, 4):
                    for subset in combinations(factors, size):
                        d = prod(subset)
                        assert selected(d) != selected(n//d)
                        assert admitted(d, n//d, 35)
                examples.append(n)
        assert examples and len(set(examples)) == len(examples)
        assert all(min(examples)+n-labels[-1] > top for n in labels[:-1])
        stats["inside-range quadruples"] += len(examples)
        stats["large miniature slopes"] += len(labels)
    print("Clipped upper strips", dict(stats))


def target_bounds():
    with ctx.workprec(128):
        two, three = arb(2), arb(3)
        b = 209_590_343
        ratio = (b*three.log()-2*X_BITS*two.log()).exp()
        assert arb("1.12372") < ratio < arb("1.12373")
        assert 23*3 < 64*ratio and 39*3 < 128*ratio
        assert 16*ratio/9 > arb(23)/16 and 8*ratio/3 > 2
        assert 32*243 < 10000
        # Lower count in one fixed reduced prime class modulo at most 7776.
        log_bound = (X_BITS-13)*two.log()
        assert 2**26 < log_bound < 2**27
        lower = (1/arb(2*2592)-(1/log_bound+1/(2*(log_bound-two.log())))/160)/log_bound
        assert lower > two**-40+two**-50
        print("Power exponent, Q/X², log2 extension degree", b, ratio.str(13),
              ((b-1)*three.log()/two.log()).str(17))
        y = 83_048_200
        assert 4*(y+1) < 2*X_BITS-25
        log_y = y*two.log()
        log_upper = log_y+two.log()
        assert log_upper < 2**26
        error = (2/log_upper+1/log_y)/160
        assert 256*error+two**-50 < arb(".000001")
        assert 10_000*error+two**-50 < arb(".001")
        ternary = 26_000_000*three.log()/two.log()
        assert ternary < 41_209_026
        worst = 2*log_upper/(log_y-41_210_000*two.log()-arb(768).log())
        assert worst < arb("3.971")
        assert 2515*3971+1000 < 999*10_000
        assert 2*arb(".2515")-1/arb(729) > arb(".5005")
        assert 2**14 > 10_000
        assert y-48-41_210_000 > 5
        assert 4*(y-49)-13-3*41_209_026 == 208_565_513
        assert 4*(y-49)-15-3*41_210_000 == 208_562_589
        assert 8*320_000_000_000*365.25*86_400 < 2**67
        fine = 8_900_000*three.log()+arb(768).log()
        fourier = 2*log_upper/((log_y-fine)*arb(".999999"))
        assert fourier < arb("2.410")
        assert 1-arb("1.410")**2/2 > arb(".005949")
        assert (arb(".00594")*arb(".999999")**4/6) > two**-11
        print("log2 ternary order, Kneser and Fourier caps", ternary.str(15),
              worst.str(12), fourier.str(12))
        root_bits = (2*X_BITS-1)//4
        assert root_bits == 83_048_208 and 65528*2**13 > 2**28
        lower_log = (root_bits-1)*two.log()
        upper_log = (root_bits+1)*two.log()
        loss = (2**15)*32*2/(160*lower_log)
        assert loss+two**-50 < arb(".001")
        assert 104*loss+two**-50 < arb(".025")
        width_bits = root_bits-15
        clipped_cap = 2*upper_log/((width_bits-41_210_000)*two.log()-arb(96).log())
        assert clipped_cap < arb("3.971") and upper_log < 2**26
        assert 4*(width_bits-5-26-15)-15-3*41_210_000 == 208_562_573
        print("Clipped interval loss and fine cap", loss.str(12), clipped_cap.str(12))


if __name__ == "__main__":
    ctx.threads = 1
    miniature()
    balanced_support()
    sumset_checks()
    four_support()
    trace_support()
    clipped_support()
    target_bounds()
