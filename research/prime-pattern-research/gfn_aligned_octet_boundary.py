"""Exact export and interior redraw for the five-factor radix."""

from collections import Counter, defaultdict
from math import prod
from random import Random

from gfn_aligned_octet_carry import FIXED, FiveField, N, R, choose
from gfn_aligned_octet_quota import YEAR, population
from gfn_dither import TABLE, center, dot, nearest, shift, square, value
from structure import progression_primes


REPLAY = tuple(reversed(progression_primes(2*N, (1 << 30)-1)))[:12]
SCALE = 1 << 50
LIMB = 1 << 80
UNIT = 512*SCALE


class Boundary:
    def __init__(self, group):
        self.fields = group + FIXED
        self.s = prod(group)
        self.base = 512*self.s
        cofactors = [self.s//q for q in group]
        self.factors = [center(R**2*pow(m, -1, q), q)
                        for q, m in zip(group, cofactors, strict=True)]
        r = FIXED[0]
        self.correction = [center(-pow(q, -1, r), r) for q in group]
        self.correction.append(center(R**2*pow(self.s, -1, r), r))
        self.reduction = [[center(m, p) for m in [*cofactors, self.s]] for p in REPLAY]
        self.scale = [pow(R, -2, q) for q in self.fields]
        self.adjustment = {(h, v): [center((v-self.base*h)*z, q)
                                    for z, q in zip(self.scale, self.fields, strict=True)]
                           for h in (-1, 0, 1) for v in (-1, 0, 1)}
        self.projection = [nearest(SCALE, q) for q in group]
        self.error = (sum(q//2 for q in group)+1)//2
        self.low = [m % LIMB for m in [*cofactors, self.s]]
        self.high = [m // LIMB for m in [*cofactors, self.s]]
        self.reverse = []
        prefix = 1
        for i, p in enumerate(REPLAY):
            if p not in self.fields:
                self.reverse.append((i, p, prefix, pow(prefix, -1, p)))
                prefix *= p
                if len(self.reverse) == 6:
                    break
        assert len(self.reverse) == 6 and prefix > 2*self.base
        self.product = prefix

    def encode(self, digit, mask):
        words = []
        for i, (q, z) in enumerate(zip(self.fields, self.scale, strict=True)):
            word = digit*z % q
            words.append(word-q if word and mask >> i & 1 else word)
        return words

    def lift(self, words):
        if any(not -q < w < q for w, q in zip(words, self.fields, strict=True)):
            raise ValueError("invalid signed word")
        terms = [center(w*z, q) for w, z, q in
                 zip(words[:5], self.factors, self.fields[:5], strict=True)]
        k = center(dot([*terms, words[5]], self.correction), FIXED[0])
        if abs(k) > 514:
            raise ValueError("impossible correction")
        return [*terms, k]

    def stage(self, terms):
        return [dot(terms, row) % p for p, row in zip(REPLAY, self.reduction, strict=True)]

    def verify(self, words, output):
        """Ignore the forward weights. Reconstruct using disjoint ordinary fields."""
        digit = 0
        for i, p, prefix, inv in self.reverse:
            digit += prefix*((output[i]-digit)*inv % p)
        if digit > self.product//2:
            digit -= self.product
        if abs(digit) > self.base:
            raise ValueError("digit outside guard")
        if any(digit % p != w for p, w in zip(REPLAY, output, strict=True)):
            raise ValueError("output mismatch")
        for q, w in zip(self.fields, words, strict=True):
            if not -q < w < q or (w*R**2-digit) % q:
                raise ValueError("input mismatch")
        return digit

    def outgoing(self, terms, draw, counts):
        if not 4 <= draw <= TABLE-4 or draw % 8 != 4:
            raise ValueError("invalid midpoint")
        k = terms[-1]
        estimate = k*SCALE+dot(terms[:5], self.projection)+draw*(SCALE//128)
        threshold = nearest(estimate, UNIT)
        if abs(estimate-threshold*UNIT) > self.error:
            counts["fast"] += 1
            return estimate//UNIT

        # Compare exactly with the unique possible discontinuity.
        m = 32*(k-512*threshold)+draw//4
        assert abs(m) < 81 and m % 2
        coeff = [32*t for t in terms[:5]]+[m]
        upper = dot(coeff, self.high)+dot(coeff, self.low)//LIMB
        exact = threshold-int(upper < 0)
        counts["below" if upper < 0 else "above"] += 1
        counts["changed"] += int(exact != estimate//UNIT)
        return exact

    def refresh(self, words, h, incoming):
        updated = []
        offsets = self.adjustment[h, incoming]
        for w, q, offset in zip(words, self.fields, offsets, strict=True):
            w += offset
            if w >= q:
                w -= q
            if w <= -q:
                w += q
            updated.append(w)
        return updated


def ranges():
    maximum = FIXED[0]
    half = maximum//2
    assert maximum < (1 << 31) and maximum+half < 1 << 31
    assert maximum*half+5*half**2 < 1 << 62
    assert (5*half+514)*max(REPLAY)//2 < 1 << 62
    assert (514+512)*SCALE+5*(SCALE//2+half) < 1 << 61
    assert (5*half+1)//2 < SCALE//32
    assert (32*5*half+81)*(LIMB+1) < 1 << 118
    assert len(REPLAY) == 12 and min(FIXED) > max(REPLAY)
    assert prod(REPLAY) > 2*N*((1 << 159)+(1 << 24))**2
    print("Maximum field, checksum product bits, error bound in floor units",
          maximum, prod(REPLAY).bit_length(), ((5*half+1)//2)/UNIT)


def fixtures():
    left, right, live, low, high = population()
    chosen, _ = choose(lambda: (left, right))
    classes = defaultdict(int)
    for i, (_, group) in enumerate(left):
        classes[len(set(group).intersection(REPLAY))] |= 1 << i
    matches = []
    extremes = {}
    for j, ((y, pair), mask) in enumerate(zip(right, live, strict=True)):
        if not mask:
            continue
        for i in ((mask & -mask).bit_length()-1, mask.bit_length()-1):
            s = left[i][0]*y
            if s in (low, high):
                extremes[s] = i, j
        for count, row in classes.items():
            found = mask & row
            if found:
                i = (found & -found).bit_length()-1
                matches.append((-(count+len(set(pair).intersection(REPLAY))), j, i))
    overlap, j, i = min(matches)
    assert overlap < 0
    for a, b in dict.fromkeys((extremes[low], extremes[high], (i, j))):
        group = left[a][1]+right[b][1]
        assert 1 << 149 < prod(group) < 1 << 150
        print("Grid row, pair, S, overlap", a, b, prod(group), sorted(set(group) & set(REPLAY)))
        yield group, chosen[a]


def crossing_tests(plan, counts):
    for draw in range(4, TABLE, 8):
        for h in (0, 1):
            lower = (h*TABLE-draw)*plan.base//TABLE
            for digit, answer in ((lower, h-1), (lower+1, h)):
                words = plan.encode(digit, 2047 if digit < 0 else 0)
                assert plan.outgoing(plan.lift(words), draw, counts) == answer
                counts["crossings"] += 1


def corruption(plan, counts):
    def reject(words, output=None):
        try:
            if output is None:
                output = plan.stage(plan.lift(words))
            plan.verify(words, output)
        except ValueError:
            counts["rejected"] += 1
            return
        raise AssertionError("damaged checkpoint accepted")

    clean = plan.encode(-plan.base//2+7, 0x555)
    valid = plan.stage(plan.lift(clean))
    for i, q in enumerate(plan.fields):
        for bad in ((clean[i]+1) % q, q, -q, -(1 << 31), (1 << 31)-1):
            changed = clean.copy()
            changed[i] = bad
            reject(changed)
            reject(changed, valid)
    for i, p in enumerate(REPLAY):
        for bad in ((valid[i]+1) % p, p, -1, (1 << 32)-1):
            changed = valid.copy()
            changed[i] = bad
            reject(clean, changed)
    for bad in (plan.base+1, -plan.base-1, plan.s*FIXED[0], -plan.s*FIXED[0]):
        reject(plan.encode(bad, 0))
    unscaled = [(-plan.base//2+7) % q for q in plan.fields]
    reject(unscaled, valid)
    reject(clean, [w*pow(R, -2, p) % p for p, w in zip(REPLAY, valid, strict=True)])
    for draw in (0, 8, TABLE-1, TABLE+4):
        try:
            plan.outgoing(plan.lift(clean), draw, counts)
        except ValueError:
            counts["bad draws"] += 1
        else:
            raise AssertionError("malformed draw accepted")


def restart(plan, digits, draws, rng, counts, slots):
    words = [plan.encode(d, rng.getrandbits(11)) for d in digits]
    terms = [plan.lift(row) for row in words]
    for d, w, t in zip(digits, words, terms, strict=True):
        staged = plan.stage(t)
        assert staged == [d % p for p in REPLAY] and plan.verify(w, staged) == d
    outgoing = [plan.outgoing(t, u, counts) for t, u in zip(terms, draws, strict=True)]
    base = plan.base
    exact = [(d*TABLE+u*base)//(base*TABLE) for d, u in zip(digits, draws, strict=True)]
    assert outgoing == exact
    actual = []
    for d, w, h, v in zip(digits, words, outgoing, shift(outgoing), strict=True):
        changed = plan.refresh(w, h, v)
        result = plan.verify(changed, plan.stage(plan.lift(changed)))
        assert result == d-h*base+v and abs(result) <= base
        slots.add((h, v))
        actual.append(result)
    before = value(digits, base)
    assert value(actual, base) == before
    if outgoing[-1]:
        actual[0] += 2*outgoing[-1]
        assert value(actual, base) != before
        actual[0] -= 2*outgoing[-1]
        counts["restart wrap"] += 1
    counts["verified digits"] += 2*len(digits)
    return actual


def price():
    # Already rounded scenario totals from the fixed-depth screen sensitivity.
    for jobs, starts, historical, local, forward in (
            (1_600_015, 3_187_215, 112353.622917, 112278.736, 112016.263),
            (1_616_189, 3_219_357, 113470.930130, 113395.660, 113130.535)):
        spans = 318*jobs+1.05*starts
        draw = 683*spans/(1000*int(YEAR))
        export = 684*spans/(1000*int(YEAR))
        print("Jobs, years per added draw or export ms, boundary years, extra export ms caps",
              jobs, draw, export, 23.203218*draw+7.853344*export,
              (historical-local)/export, (historical-forward)/export)


def study():
    ranges()
    counts = Counter()
    for index, (group, denominator) in enumerate(fixtures()):
        rng = Random(20261222017)
        plan = Boundary(group)
        b = plan.base
        if index < 2:
            crossing_tests(plan, counts)
        corruption(plan, counts)
        slots = set()
        for digits in ([0]*256, [-1]+[0]*255, [-b, 0, b, b, 0, 0, -b, -b]*32,
                       [b]*256, [-b]*256, [rng.randint(-b, b) for _ in range(256)]):
            draws = [8*rng.randrange(8192)+4 for _ in digits]
            restart(plan, digits, draws, rng, counts, slots)
        draws = [4, TABLE-4]*128
        ties = [(-b*u)//TABLE+rng.randrange(2) for u in draws]
        restart(plan, ties, draws, rng, counts, slots)
        assert len(slots) == 9

        digits = [rng.randint(-b, b) for _ in range(32)]
        target = value(digits, b)
        for a in (1, 3, 3, 1):
            draws = [8*rng.randrange(8192)+4 for _ in digits]
            digits = restart(plan, digits, draws, rng, counts, slots)
            carry = FiveField(group, denominator, a)
            masks = [rng.getrandbits(11) for _ in digits]
            digits = carry.step(square(digits), masks, draws, counts)
            target = a*target**2 % (b**len(digits)+1)
            assert value(digits, b) == target
            counts["squares"] += 1
        digits = restart(plan, digits, [4, TABLE-4]*16, rng, counts, slots)
        assert value(digits, b) == target
    assert counts["crossings"] == 65536 and min(counts[k] for k in ("above", "below")) >= 32768
    assert counts["fast"] and counts["changed"] and counts["restart wrap"]
    print("Checks", dict(counts))
    price()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    study()
