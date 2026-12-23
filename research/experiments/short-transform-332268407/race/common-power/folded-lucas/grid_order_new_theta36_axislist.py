"""One projected XOR, one prime to locate, and a budget of L proofs."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from random import Random
from time import process_time

from flint import ctx, fmpq as Q, fmpq_poly, fmpz

from grid_order_new_theta36_axisfive import (
    MAXIMUM, WIDTH, address_word, budget, decode, prove, series, tag, unranker,
)


R = MAXIMUM
X = fmpq_poly([0, 1])
RATE = X / R
MAX_LIST = 512
LOSS = Q(5372, 1_000_000)
MOMENT = Q(702, 100_000)


def certify(poly, lo, hi, depth=0):
    """Exact positive Bernstein coefficients after bisection."""
    assert poly.degree() <= 5
    local = poly(lo + (hi-lo)*X)
    control = [sum(Q(comb(i, k), comb(5, k))*local[k] for k in range(i+1))
               for i in range(6)]
    if min(control) >= 0:
        return 1
    assert depth < 18, (lo, hi)
    mid = (lo+hi)/2
    return certify(poly, lo, mid, depth+1) + certify(poly, mid, hi, depth+1)


def alternation(k, degree):
    """Conditional expectation of the first degree+1 inclusion-exclusion terms."""
    return sum(comb(R-k, j)*(-RATE)**j for j in range(degree+1))


def bounds():
    """Use the moment and mark allowances of the 37# line."""
    previous = budget(R, 37)
    assert previous > Q(529007, 1_000_000)
    inner = Q(49, 50)
    prior_mean = Q(9798551, 10_000_000)
    assert prior_mean**2 * Q(72979, 10_000_000) + Q(146, 1_000_000)**2 < MOMENT

    # Below, k+1 discarded coordinates at list size L=2^k.
    # u marked positions have normalized payoff 1, 1-alpha, 0 for u=1,2,>=3.
    alpha = Q(126, 1000)
    for k in range(1, 10):
        cap = 1 << k
        space = (1 << 24)-1
        ambiguity = Q(1)
        for j in range(k+1):
            ambiguity *= Q((1 << 24)-(1 << j), (1 << 25)-(1 << j))
        loss = ambiguity * (Q(1, 2) + Q(1, 2*space))
        assert loss < alpha
        group_risk = (Q(cap-1, R) + Q(cap-1, 2*R)*(1+MOMENT))
        assert previous - group_risk > Q(52898, 100000)
    differences = (1, -1-alpha, 3*alpha, 2-6*alpha, -5+10*alpha)
    h = sum(d * comb(R, j) * RATE**j for j, d in enumerate(differences, 1))
    lower = h(inner)+h.derivative()(inner)*(X-inner)-Q(7, 10)*(X-inner)**2
    quotient, remainder = divmod(h-lower, (X-inner)**2)
    assert not remainder and lower(2) < 0 and lower.derivative()(2) < 0
    assert h.derivative()(inner) > 0
    parts = certify(quotient, Q(0), Q(2))
    sufficient = h(inner) - h.derivative()(inner)*Q(146, 1_000_000) - Q(7, 10)*MOMENT - LOSS
    assert sufficient > Q(5079, 10000)

    # Preserve all 25 low bits. Count successful subsets of each size.
    first = X * alternation(1, 4)
    pair_multiplier = alternation(2, 2) - comb(R-2, 3)*RATE**3/2
    parts += certify(pair_multiplier, Q(0), Q(2))
    upper = first + (1 << 48) * RATE**2 * pair_multiplier
    for k in range(3, 6):
        upper += (1 << 50) * MAX_LIST * comb(R, k-3) * RATE**k
    cap = Q(477, 1000) + Q(19, 100)*(X-inner) + Q(2, 5)*(X-inner)**2
    assert cap(2) > 1 and cap.derivative()(2) > 0
    parts += certify(cap-upper, Q(0), Q(2))
    necessary = Q(477, 1000) + Q(2, 5)*MOMENT + LOSS
    assert necessary < Q(486, 1000)

    # General tags. The conditional bound is quadratic in the support fraction.
    center = Q(979855, 1_000_000)
    cap = Q(4923, 10000) + Q(3, 8)*(X-center) + Q(3, 10)*(X-center)**2
    assert cap(2) > 1 and cap.derivative()(2) > 0
    upper = X - comb(R, 2)*RATE**2 + comb(R, 3)*RATE**3
    upper -= comb(R, 4)*RATE**4 - comb(R, 5)*RATE**5
    cut = Q(39, 25)
    parts += certify(cap-upper, cut, Q(2))
    for k, d in ((1, 3), (2, 3), (3, 2)):
        parts += certify(alternation(k, d), Q(0), cut)

    def gap(s, triples):
        supported = R*s
        failed_pairs = supported*(supported-1)/2 - (1 << 47)
        weighted_triples = failed_pairs*(R-2)/3
        weighted_triples -= (1 << 47)*(supported/2 + (R-supported)/3)
        margin = cap-upper + (R-supported)*RATE*alternation(1, 3)
        margin += failed_pairs * RATE**2 * alternation(2, 3)
        if triples:
            margin += Q(3, 4)*weighted_triples * RATE**3 * alternation(3, 2)
        return margin

    boundary = Q(7724, 10000)
    for left, right, triples in ((Q(0), boundary, False), (boundary, Q(1), True)):
        for i in range(32):
            a = left + (right-left)*i/32
            b = left + (right-left)*(i+1)/32
            u, v, w = (gap(s, triples) for s in (a, (a+b)/2, b))
            for control in (u, 2*v-(u+w)/2, w):
                parts += certify(control, Q(0), cut)
    any_tags = Q(4923, 10000) + Q(3, 8_000_000) + Q(3, 10)*MOMENT + LOSS
    assert any_tags < Q(4998, 10000)
    print("Exact Bernstein intervals and projected lower, projected upper, arbitrary upper",
          parts, *(float(v) for v in (sufficient, necessary, any_tags)))


def subspace(width, missing, rng):
    """A uniform omitted vector space, represented by its whole span."""
    kernel = [0]
    while len(kernel) < 1 << missing:
        v = rng.randrange(1 << width)
        if v not in kernel:
            kernel += [u ^ v for u in kernel]
    return kernel


def project(word, width, kernel):
    """The least representative encodes a coset of the omitted coordinates."""
    return min(word ^ (u << width) for u in kernel)


def proposals(word, width, kernel, limit, rng):
    """Select one slot from each of at most limit possible singletons or pairs."""
    sets = []
    for u in kernel:
        slots = decode(word ^ (u << width), (1 << width)-1, width)
        if slots:
            sets.append(slots)
    rng.shuffle(sets)
    sets.sort(key=len)
    return [slots[0] for slots in sets[:limit]]


def small_space():
    """Every two-dimensional subspace at four bits and every one- or two-mark input."""
    kernels = {tuple(sorted((0, a, b, a ^ b))) for a, b in combinations(range(1, 16), 2)}
    assert len(kernels) == 35
    tests = [tuple(c) for size in (1, 2) for c in combinations(range(1, 16), size)]
    total = Counter()
    count = 0
    for kernel in kernels:
        classes = defaultdict(list)
        for slots in tests:
            word = tag(slots[0], 4)
            if len(slots) == 2:
                word ^= tag(slots[1], 4)
            classes[project(word, 4, kernel)].append(slots)
        for word, possible in classes.items():
            assert len(possible) in (2, 4)
            recovered = [tuple(decode(word ^ (u << 4), 15, 4)) for u in kernel]
            assert sorted(s for s in recovered if s) == sorted(possible)
            singles = sum(len(s) == 1 for s in possible)
            for slots in possible:
                if len(slots) == 2:
                    total[slots] += min(Fraction(1), Fraction(2-singles, len(possible)-singles))
                count += 1
    assert len(total) == 105 and set(total.values()) == {Fraction(31)}
    print("Exhaustive projected inputs, pair success", count, "31/35")


def repeated_tags():
    """Check the failure weights on every subset under several unequal loads."""
    rng = Random(728)
    count = 0
    for labels in ([0]*9, [0, 1, 2]*3, [1]*5+[0, 2, 3, 2], list(range(9))):
        for limit in (1, 2, 3):
            size = len(labels)
            words = 1 << max(labels).bit_length()
            guesses = [set(rng.sample(range(size), limit)) for _ in range(words)]

            def wins(indices):
                word = 0
                for i in indices:
                    word ^= labels[i]
                return bool(guesses[word].intersection(indices))

            supported = {i for i in range(size) if wins((i,))}
            lost_pairs = {p for p in combinations(range(size), 2)
                          if supported.issuperset(p) and not wins(p)}
            assert len(lost_pairs) >= comb(len(supported), 2)-words*limit**2
            lost_triples = {t: sum(p in lost_pairs for p in combinations(t, 2))
                            for t in combinations(range(size), 3) if not wins(t)}
            assert 2*sum(lost_triples.values()) >= (
                2*len(lost_pairs)*(size-2)-words*limit**2*(2*size+len(supported)))
            for k in range(1, size+1):
                for indices in combinations(range(size), k):
                    first = sum(i not in supported for i in indices)
                    pairs = sum(p in lost_pairs for p in combinations(indices, 2))
                    triples = sum(lost_triples.get(t, 0) for t in combinations(indices, 3))
                    score = 4*(1+comb(k-1, 5))
                    for n, missed, degree in ((1, 4*first, 3), (2, 4*pairs, 3), (3, triples, 2)):
                        if k >= n:
                            score -= missed*sum((-1)**i*comb(k-n, i) for i in range(degree+1))
                    assert score >= 4*wins(indices)
                    count += 1
    print("Repeated-tag subset checks", count)


def grouped():
    """Check a full-width eight-slot group locator on singleton and double inputs."""
    rng = Random(479_865)
    last = R-7
    trials = [(1,), (last,), (1, last), (7, 8), (8, 9), (last, R)]
    trials.extend(rng.sample(range(1, last+1), 2) for _ in range(512))
    for positions in trials:
        groups = [(j-1)//8+1 for j in positions if j <= last]
        word = 0
        for g in groups:
            word ^= tag(g, 22)
        decoded = decode(word, last//8, 22)
        if len(groups) == 2 and groups[0] == groups[1]:
            assert not decoded
        elif groups:
            guesses = range(8*decoded[0]-7, 8*decoded[0]+1)
            assert set(positions).intersection(guesses)
    print("44-bit grouped word trials", len(trials))


def reduced():
    """Read 48-bit cosets of actual parity sums. Try at most two proofs."""
    rng = Random(809_441)
    q, target = 67, 1 << 16
    d = (target+q-1)//q
    totals = Counter()
    ids = (1, 2, 3, 513, 1 << 18, 1 << 24, R)
    codes = {j: tag(j, 25) for j in ids}
    for _ in range(256):
        stride = q*rng.randint(1, d >> 7)
        start = 1 + q*(d+rng.randrange(d))
        while gcd(start, stride, 30) != 1:
            start = 1 + q*(d+rng.randrange(d))
        _, unrank = unranker(start, stride, (2, 3, 5))
        common, _ = series(start, start+29*stride)
        seed = [rng.getrandbits(WIDTH) for _ in range(51)]
        kernel = subspace(25, 2, rng)
        labels = {j: start+stride*unrank(address_word(seed, c)) for j, c in codes.items()}
        marks = [j for j, n in labels.items() if common >> n & 1]
        word = 0
        for j in marks:
            word ^= project(codes[j], 25, kernel)
        answers = proposals(word, 25, kernel, 2, rng)
        assert len(answers) <= 2
        if len(marks) == 1:
            assert marks[0] in answers
            totals["singletons"] += 1
        if len(marks) == 2:
            totals["doubles"] += 1
            totals["doubles located"] += bool(set(marks).intersection(answers))
        for j in answers:
            if j in labels:
                n = labels[j]
                base = rng.randrange(1, n)
                totals["attempts"] += 1
                if prove(n, [q], 0, base):
                    assert fmpz(n).is_prime()
                    totals["certified"] += 1
                    break
    print("Reduced projected parity trials", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    bounds()
    small_space()
    repeated_tags()
    grouped()
    reduced()
    print("CPU seconds", round(process_time()-start, 3))
