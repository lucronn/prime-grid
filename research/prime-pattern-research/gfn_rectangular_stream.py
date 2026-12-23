"""Stream a full mixed-to-plain GFN interval and price the new check spacing."""

from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import gcd, lcm, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from gmpy2 import mpz, powmod

import gfn_rectangular_checks as old
import gfn_stream as stream
from gfn_bases import YEAR
from gfn_checks import SPAN, lengths
from gfn_coded_rows import RATES
from gfn_symmetric_carry import BASES, L, PRIMES, components, side_tree

# Integer nanoseconds. Keep the former ten seconds plus one for administration.
SQUARE, PRODUCT, CONVERT, COMPARE = (round(rate * 10**6) for rate in RATES)
SECOND = 10**9
FEES = {"archived": (19006243, 4154600), "peak": (23203218, 4154600),
        "rounded": (23203218, 7492969)}
MODULI = (1009, 10007)
START = 308 * SPAN
EXPECTED = ((904, 1770), (588, 4625), (404, 7404), (949, 3631), (573, 3299))


@dataclass(frozen=True)
class Layout:
    block: int
    radix: int = 8
    shifted: bool = True

    @property
    def n(self):
        return (SPAN - 1) * self.radix // (self.radix * self.block + self.shifted)

    @property
    def first(self):
        return SPAN - self.n * self.block - self.shifted * self.level(self.n)

    def level(self, distance):
        return (distance + self.shifted * (self.radix - 1)) // self.radix

    def column(self, distance):
        return 1 + 2 * (distance % self.radix), 1 << self.level(distance)

    def width(self, distance):
        if distance == self.n:
            return self.first
        return self.block + int(self.shifted and distance % self.radix == 0)

    def maxima(self):
        """All-one chunks. Separately sum the extra bit of each longer chunk."""
        n, b = self.n, self.radix
        cycles, remainder = divmod(n, b)
        odd = cycles * b**2 + remainder**2
        levels, partial = divmod(n - self.shifted, b)
        dyadic = b * ((1 << levels) - 1) + (partial << levels)
        extra = (0, 0)
        if self.shifted:
            dyadic = 1 + 2 * dyadic
            extra = self.level(n), (1 << self.level(n)) - 1
        return tuple(w * ((1 << self.first) - 1) + total * ((1 << self.block) - 1)
                     + (more << self.block) for w, total, more in
                     zip(self.column(n), (odd, dyadic), extra, strict=True))


@cache
def runs(bits):
    """Wider runs can only increase square and copy counts at either extreme."""
    best = bits + 100
    frontier = []
    for width in range(1, min(2047, bits) + 1):
        q, tail = divmod(bits, width)
        log = width.bit_length() - 1
        products = log + width.bit_count() - 1 + q + tail
        if products < best:
            frontier.append((width, products, log))
            best = products
    return frontier


@dataclass(frozen=True)
class Plan:
    layout: Layout
    caches: tuple
    squares: int
    products: int
    copies: int
    loaded: int

    def cost(self, fees):
        draw, export = fees
        return self.loaded + (self.layout.n + 1) * (draw + export) + export


def choose(layout, mixed, fixed=None):
    n, b, block = layout.n, layout.radix, layout.block
    assert 1 <= layout.first <= block + layout.shifted and n <= 682
    weights = layout.column(n)
    corrections = layout.maxima() if mixed else (0, 0)
    # Both variants use n+b-2 odd products and n-1 dyadic products.
    products = 2 * n + b - 3 + 1  # includes the spare
    products += weights[0].bit_count() + 1 + 3 + (2 * b).bit_count()
    squares = 1 + (n - 1) // b
    images = b + 1
    if not layout.shifted:
        squares += n // b - 1
        images += 1
    tops = (block, block + layout.shifted)
    lows = (2 - layout.shifted, 1)
    choices = []
    for row, (top, low) in enumerate(zip(tops, lows, strict=True)):
        seed = layout.first + weights[row].bit_length() - 1
        head = max(seed, (2 * b).bit_length() - 1 if row == 0 else 0)
        correction = corrections[row].bit_length() - 1
        if fixed:
            q, tail = divmod(top - low, fixed)
            log = fixed.bit_length() - 1
            options = [(fixed, log + fixed.bit_count() - 1 + q + tail, log)]
        else:
            options = runs(top - low)
        prices = []
        for width, count, log in options:
            # Use the same upper limit on both runs for each design.
            if width > block - 2:
                continue
            leading = max(head, top - width)
            s = width - 1 + max(leading, correction)
            p = count - int(correction < leading)
            prices.append((s * SQUARE + p * PRODUCT, width, s, p, log))
        if images == 9:
            prices = [min(prices)]
        else:
            # For the 18-image control the long runs can exceed the copy budget.
            best = min(prices)[0]
            prices = [x for x in prices if x[0] <= best + 8 * PRODUCT]
        choices.append(prices)

    def pair_cost(pair):
        x, y = pair
        copies = max(32, images + 2 + x[4] + y[4])
        return (x[0] + y[0] + copies * PRODUCT, x[1], y[1])

    x, y = min(product(*choices), key=pair_cost)
    copies = max(32, images + 2 + x[4] + y[4])
    squares += x[2] + y[2]
    products += x[3] + y[3]
    loaded = 11 * SECOND + squares * SQUARE + (products + copies) * PRODUCT
    loaded += (n + 2) * CONVERT + 3 * COMPARE
    return Plan(layout, (x[1], y[1]), squares, products, copies, loaded)


def optimize(b, shifted, tariffs):
    best = {}
    for block in range(1536, 2601):
        layout = Layout(block, b, shifted)
        for mixed in (True, False):
            plan = choose(layout, mixed)
            if plan.loaded > 58055970836:
                continue
            for name in tariffs:
                fees = FEES[name]
                key = b, name, mixed
                if key not in best or plan.cost(fees) < best[key].cost(fees):
                    best[key] = plan
    return best


def grid():
    reference = choose(Layout(1584, 16, False), True, 51)
    assert (reference.squares, reference.products, reference.loaded) == (3408, 1425, 51132563662)
    best = {}
    for b, shifted in ((8, True), (7, False), (16, False)):
        best.update(optimize(b, shifted, FEES))
    for (b, name, mixed), plan in best.items():
        x = plan.layout
        print(b, name, "mixed" if mixed else "pure", x.block, x.first, x.n, plan.caches,
              plan.squares, plan.products, plan.copies, plan.loaded / SECOND,
              plan.cost(FEES[name]) / SECOND)
    return best


def full_cost(pair, name):
    count = 310 if name == "archived" else 286
    high, low = (plan.cost(FEES[name]) for plan in pair)
    assert high >= low
    return D(count * high + (316 - count) * low) / SECOND


def larger_grid(best):
    """One fixed allocation for both phases. Compare each design at the same rate."""
    winners = []
    for shifted in (False, True):
        options = []
        for b in range(7 + shifted, 17 + shifted):
            known = (b, shifted) in ((8, True), (7, False), (16, False))
            plans = best if known else optimize(b, shifted, ("rounded",))
            pair = tuple(plans[b, "rounded", mode] for mode in (True, False))
            options.append((full_cost(pair, "rounded"), b, pair))
        cost, b, pair = min(options)
        print("Shifted, best radix, seconds, runner-up", shifted, b, cost, sorted(options)[1][:2])
        for plan in pair:
            print(plan, "loaded with boundary", plan.cost(FEES["rounded"]) / SECOND)
        winners.append(pair)
    return winners


def certificate(plans):
    """Test the support needed for g without constructing a gigantic lcm."""
    columns = set()
    for plan in plans:
        x = plan.layout
        span = range(x.n, -1, -1)
        assert sum(x.width(d) for d in span) == SPAN
        assert x.column(x.n)[0] != x.column(x.n)[1]
        assert x.column(0) == (1, 1)
        for d in range(1, x.n + 1):
            left, right = x.column(d), x.column(d - 1)
            assert all((b << x.width(d - 1)) - a > 333192839 for a, b in zip(left, right))
        columns.update(x.column(d) for d in span)
    determinants = 0
    biggest = 0
    for (u, v), (a, b) in combinations(columns, 2):
        delta = abs(u * b - a * v)
        assert delta
        determinants += 1
        biggest = max(biggest, delta)
    # Any odd part comes from 2^k a - b, with a,b odd and <=33.
    kmax = max(v.bit_length() - 1 for _, v in columns)
    assert max(u for u, _ in columns) <= 33 and kmax < 100
    for prime in PRIMES:
        modulus = support_power(prime) * prime
        for a in range(1, 34, 2):
            value = a
            for k in range(1, kmax + 1):
                value = (2 * value) % modulus
                assert value > 33 or value % 2 == 0, (prime, a, k, value)
    minimum = 332192807 - 2 - 372 - old.MAX_EXTRA
    assert 333192839 - L < 310 * SPAN and 333192839 - 4 * L < 286 * SPAN
    assert minimum - 316 * SPAN == 842003 > biggest.bit_length()
    for total in (minimum, 317 * SPAN, 317 * SPAN + 1, 317 * SPAN + old.PLAIN, 333192838):
        spans = list(lengths(total, old.PLAIN))
        assert spans[:316] == [SPAN] * 316 and 317 <= len(spans) <= 318
        assert sum(spans) == total and min(spans) > old.PLAIN
    print("Distinct columns, pairs, max bits, max level, primes", len(columns),
          determinants, biggest.bit_length(), kmax, len(PRIMES))


def support_power(prime):
    power = 1
    while power * prime < 1 << old.LIMIT_BITS:
        power *= prime
    return power


class Rows:
    """One persistent image per odd bucket, one dyadic image and two sums."""

    def __init__(self, plan, modulus):
        self.plan = plan
        self.layout = plan.layout
        assert self.layout.shifted and 8 <= self.layout.radix <= 17
        self.limits = self.layout.maxima()
        self.ops = (old.Arithmetic(modulus), old.Arithmetic(modulus))
        self.sums = [0, 0]
        self.buckets = [None] * self.layout.radix
        self.dyadic = None
        self.previous = None
        self.copies = 0

    def push(self, distance, chunk, value):
        odd, dyadic = self.ops
        for row, weight in enumerate(self.layout.column(distance)):
            self.sums[row] += weight * chunk
            assert 0 <= self.sums[row] <= self.limits[row]
        if not distance:
            return
        level, index = divmod(distance - 1, self.layout.radix)
        if self.buckets[index] is None:
            self.copies += 1
        self.buckets[index] = odd.multiply(self.buckets[index], value)
        if self.dyadic is None:
            self.copies += 1
        elif level != self.previous:
            assert self.previous == level + 1
            self.dyadic = dyadic.square(self.dyadic)
        self.dyadic = dyadic.multiply(self.dyadic, value)
        self.previous = level

    def collapse(self, factors):
        # First form every suffix in its lowest slot. Then fold into slot 2.
        slots, op = self.buckets, self.ops[0]
        b = len(slots)
        for j in range(b - 2, 0, -1):
            slots[j] = op.multiply(slots[j], slots[j + 1])
        for j in range(3, b):
            slots[2] = op.multiply(slots[2], slots[j])
        slots[3] = op.multiply(slots[1], slots[2])
        slots[3] = op.multiply(slots[3], slots[0])
        slots[3] = op.multiply(slots[1], op.square(slots[3]))
        factors[0].extend((slots[1], slots[0]))
        factors[1].append(slots[2])
        for bit in range((2 * b).bit_length()):
            if 2 * b >> bit & 1:
                factors[bit].append(slots[-1])
        return slots[3]

    def finish(self, seed):
        x = self.layout
        answers = []
        assert self.previous == 0 and self.copies == x.radix + 1
        for row, weight in enumerate(x.column(x.n)):
            factors = defaultdict(list)
            for j in range(weight.bit_length()):
                if weight >> j & 1:
                    factors[x.first + j].append(seed)
            joint = self.collapse(factors) if row == 0 else self.dyadic
            width = self.plan.caches[row]
            # Copy J once for the first double (the original is still live).
            # Each subsequent double saves the previous run. Reserve a scan head.
            self.copies += width.bit_length() - 1 + 1
            answers.append(self.ops[row].finish(joint, x.block + row, 1, width,
                                                factors, self.sums[row]))
        assert self.copies <= self.plan.copies
        return tuple(answers)

    def counts(self):
        return sum(op.squares for op in self.ops), 1 + sum(op.products for op in self.ops)


def direct(layout, modulus, seed, data):
    """Independent literal positive-exponent comparison on arbitrary samples."""
    answers = []
    for row in (0, 1):
        weight = layout.column(layout.n)[row]
        value = pow(seed, weight << layout.first, modulus)
        for d, (chunk, sample) in zip(range(layout.n, -1, -1), data, strict=True):
            value = value * pow(3, weight * chunk, modulus) % modulus
            if d:
                right = layout.column(d - 1)[row]
                exponent = (right << layout.width(d - 1)) - weight
                value = value * pow(sample, exponent, modulus) % modulus
                weight = right
        answers.append(value)
    return tuple(answers)


def arithmetic(best, larger):
    rng = Random(20261221512)
    cases = 0
    selected = [(p, mixed) for (b, _, mixed), p in best.items() if b == 8]
    selected.extend((choose(Layout(1931), mode, 52), mode) for mode in (True, False))
    selected.extend(zip(larger, (True, False), strict=True))
    for plan, mixed in selected:
        x = plan.layout
        for modulus, mode in ((1009, "maximum"), (25, "random"), (77, "zero")):
            values = []
            rows = Rows(plan, modulus)
            for d in range(x.n, -1, -1):
                width = x.width(d)
                chunk = ((1 << width) - 1) if mixed else 0
                if mode == "random" and mixed:
                    chunk = rng.getrandbits(width)
                sample = rng.randrange(modulus) if mode != "zero" else 0
                rows.push(d, chunk, sample)
                values.append((chunk, sample))
            seed = 5 if modulus == 25 else 3
            assert rows.finish(seed) == direct(x, modulus, seed, values)
            assert all(a <= b for a, b in zip(rows.counts(), (plan.squares, plan.products)))
            if mode == "maximum":
                assert tuple(rows.sums) == (x.maxima() if mixed else (0, 0))
                assert rows.counts() == (plan.squares, plan.products)
                print("Stream counts", x.block, rows.counts(), rows.copies,
                      tuple(v.bit_length() for v in rows.sums))
            cases += 1
    print("Direct two-row comparisons", cases)


def digest(value):
    return sha256(value.to_bytes((value.bit_length() + 7) // 8, "big")).hexdigest()


def physical():
    core = BASES[2] // 2
    parts = components(core)
    primes = [p for p in PRIMES if core % p == 0]
    assert prod(primes) == core == 416795486393
    w = prod(parts)
    g = prod(support_power(p) for p in primes)
    assert (w.bit_length(), g.bit_length()) == (240, 252)
    bits = int((L * D(core).ln() - D(w * g).ln()) / D(2).ln())
    count = bits - START
    assert count == 842972
    period = lcm(*(p - 1 for p in MODULI))
    # Recover just the relevant suffix and a residue of the prefix.
    remainder = powmod(core, L, (mpz(period * w * g) << count))
    quotient, residue = divmod(remainder, w * g)
    assert residue == 0
    low = quotient[:count]
    data = low.to_bytes((count + 7) // 8, "big")
    assert sha256(data).hexdigest() == "ceaff572764851661dc7365a3cd13be561e10392f5248b2ca471883b7329535b"
    for i, p in enumerate(MODULI):
        assert pow(3, int(quotient >> count), p) == EXPECTED[0][i]
        assert pow(3, int(quotient % (p - 1)), p) == EXPECTED[1][i]
        assert pow(EXPECTED[1][i], pow(2, SPAN - count, p - 1), p) == EXPECTED[2][i]
    odd = low + (mpz(1) << count)  # sentinel at the first ignored bit
    sums = [0, 0]
    location = 0
    for i, weights in enumerate(old.directions(old.TRANSITIONS, 16)):
        width = old.MIXED if i else old.FIRST
        chunk = stream.word(odd, location, width)
        for j, weight in enumerate(weights):
            sums[j] += weight * chunk
        location += width
    assert location == SPAN
    assert [digest(v) for v in sums] == [
        "ee64bc6b962f8c7c387cfa660c3c580ac988c8b117f4cb86a238553dc174752e",
        "38ec00e21e58dd0b7e1a3aeb1553f1dea6a4fd222f04b4ae13e6a391c20be659"]
    print("Power, crossing, old correction bits", bits, count, [v.bit_length() for v in sums])
    return core, parts, g, count, odd, data


def records(layout, seed, offset, data, pad, errors=None):
    """Generate exactly one immutable sample at a time with independent chunk reads."""
    state = seed
    location = offset
    for i in range(layout.n + 1):
        d = layout.n - i
        width = layout.width(d)
        chunk = stream.read_bytes(data, pad + location, width)
        state = tuple(pow(value, 1 << width, p) * pow(3, chunk, p) % p
                      for value, p in zip(state, MODULI, strict=True))
        if errors and d in errors:
            state = state[0] * errors[d] % MODULI[0], state[1]
        yield i, location, width, chunk, state
        location += width


def checked(samples, plan, seed, offset, odd, *, truncate=False, interrupt=None):
    x = plan.layout
    location = offset
    if not all(0 < value < p for value, p in zip(seed, MODULI, strict=True)):
        raise ValueError("invalid checkpoint input")
    rows = [Rows(plan, p) for p in MODULI]
    for i, record in zip(range(x.n + 1), samples, strict=True):
        index, pos, width, chunk, state = record
        d = x.n - i
        if (index, pos, width) != (i, location, x.width(d)):
            raise ValueError("sample discontinuity")
        if chunk != stream.word(odd, location, width):
            raise ValueError("wrong exponent word")
        for row, sample in zip(rows, state, strict=True):
            row.push(d, chunk, sample)
        location += width
        if i == interrupt:
            raise InterruptedError
    if location != offset + SPAN or not all(state):
        raise ValueError("bad endpoint")
    masks = []
    for row, start, terminal in zip(rows, seed, state, strict=True):
        if truncate:
            row.sums = [v & ((1 << 64) - 1) for v in row.sums]
        answers = row.finish(start)
        assert all(a <= b for a, b in zip(row.counts(), (plan.squares, plan.products)))
        masks.append(sum(1 << j for j, value in enumerate(answers) if terminal != value))
    return state, tuple(masks), tuple(rows[0].sums)


def passing_error(layout):
    """Two distinct sites whose determinant permits a wrong endpoint modulo 1009."""
    p = MODULI[0]
    for d in range(1, layout.n + 1):
        u, v = layout.column(d)
        order = gcd(abs(u - v), p - 1)
        if order <= 1:
            continue
        z = pow(11, (p - 1) // order, p)
        length = sum(layout.width(k) for k in range(d))
        ratio = pow(z, pow(2, length, p - 1) - v, p)
        if ratio != 1:
            assert pow(ratio, order, p) == 1
            return {d: z, 0: pow(z, -v, p)}, ratio, order
    raise AssertionError("missing accepted error control")


def replay(best, larger):
    core, parts, g, count, odd, data = physical()
    pad = -count % 8
    for name in (*FEES, "larger"):
        mixed, plain = larger if name == "larger" else (best[8, name, phase] for phase in (True, False))
        start = EXPECTED[0]

        def run(seed, plan, offset, **kwargs):
            items = records(plan.layout, seed, offset, data, pad)
            return checked(items, plan, seed, offset, odd, **kwargs)

        crossing, masks, sums = run(start, mixed, 0)
        assert crossing == EXPECTED[2] and masks == (0, 0)
        following, masks, zeros = run(crossing, plain, SPAN)
        assert following == EXPECTED[3] and masks == zeros == (0, 0)
        print(name, "crossing checksums", [v.bit_length() for v in sums], *(digest(v) for v in sums))
        if name != "rounded":
            continue
        x = mixed.layout
        index, location = 0, 0
        while location + x.width(x.n - index) <= count:
            location += x.width(x.n - index)
            index += 1
        print("Crossing ordinal, mixed and plain bits", index + 1, count - location,
              location + x.width(x.n - index) - count)
        assert run(start, mixed, 0, truncate=True)[1] == (3, 3)

        def score(items):
            return checked(items, mixed, start, 0, odd)

        def clean():
            return records(x, start, 0, data, pad)

        for site, issue in product((index, x.n), ("skip", "repeat", "short", "zero", "stale")):
            samples = stream.damaged_record(clean(), site, issue)
            if (site == x.n and issue == "zero") or issue in ("skip", "repeat", "short"):
                stream.reject(lambda: score(samples))
            else:
                assert score(samples)[1] == (3, 3)
        stream.reject(lambda: score(records(x, start, 0, data, pad + 1)))
        stream.reject(lambda: checked(clean(), mixed, (0, start[1]), 0, odd))
        for distance in (x.n - index, 0):
            masks = score(records(x, start, 0, data, pad, {distance: 11}))[1]
            assert masks == (3, 0)
            assert all(masks[0] & ~damaged for damaged in (1, 2))
        errors, ratio, order = passing_error(x)
        bad, masks, _ = score(records(x, start, 0, data, pad, errors))
        assert bad == (crossing[0] * ratio % MODULI[0], crossing[1]) and masks == (0, 0)
        print("Two-site accepted example, endpoint, divisor of error order", errors, bad, order)

        identity = f"GFN:{core}:{L}:{g}:{parts}:{mixed}:{plain}"
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            parent = stream.commit(folder, identity, START, start, "test-root")
            try:
                run(start, mixed, 0, interrupt=index)
            except InterruptedError:
                assert not (folder / str(START + SPAN)).exists()
                restored = stream.restore(folder, identity, START, "test-root", parent)
                assert restored == start
            else:
                raise AssertionError("missing crossover interruption")

            def retry(seed, interval):
                return run(seed, mixed, interval.start - START)[:2]

            previous = stream.Interval(START, SPAN, x.block, 2)
            recovered = stream.checkpoint_controls(folder, identity, START + SPAN, crossing,
                                                  (previous, restored), retry)
            assert run(recovered, plain, SPAN)[:2] == (following, (0, 0))
        print("Crossing data, masking, checkpoint and rollback controls passed")
    remaining = count + L - 1 - 2 * SPAN
    assert remaining > 0
    for value, p, expected in zip(following, MODULI, EXPECTED[4], strict=True):
        h = pow(value, pow(2, remaining, p - 1), p)
        assert h == expected
        full, sides, _ = side_tree(pow(h, g, p), p, parts)
        for result, divisor in zip([full, *sides], [1, *sorted(parts, reverse=True)], strict=True):
            # Independent division after reducing the unshortened M by 2w(p-1).
            residue = pow(2 * core, L, 2 * divisor * (p - 1))
            assert residue % (2 * divisor) == 0
            assert result == pow(3, residue // (2 * divisor), p)
        print("Modulus, H, sign power, sides", p, h, full, sides)


def bills(best, controls):
    # First three arms come from gfn_order_remainders. The last uses the newer
    # rounded rates, with its external export surcharge and retry floor in place.
    arms = (
        ("archived", 1653816, "99994.987", "99904.497"),
        ("archived", 1670546, "100986.460", "100895.053"),
        ("peak", 1653856, "114396.698", "114306.206"),
        ("peak", 1670641, "115537.094", "115445.681"),
        ("adverse", 1653856, "115810.690", "115720.198"),
        ("adverse", 1670641, "116965.235", "116873.822"),
        ("rounded", 1653856, "113223.428", None),
        ("rounded", 1670641, "114351.897", None),
    )
    terminal = D(str(old.seconds((old.MAX_EXTRA - 1, old.MAX_EXTRA - 1, 1, 1))))
    extra = 60 + 3 * terminal
    reserve = (12000 * D("1.05") + 205 * D("1.10")) * extra
    assert D("4172822559") / D("1847545") < 2300
    mixed = D(str(old.interval(old.MIXED, True)[0])).quantize(D(".000000001"))
    plain = D(str(old.interval(old.PLAIN, False)[0])).quantize(D(".000000001"))
    reference = [choose(Layout(1584, 16, False), phase, 51) for phase in (True, False)]
    for label, jobs, original, previous in arms:
        name = "peak" if label == "adverse" else label
        fees = FEES[name]
        boundary = D(683 * fees[0] + 684 * fees[1]) / SECOND
        before = 310 * mixed + 6 * plain + 316 * boundary
        costs = {b: full_cost((best[b, name, m] for m in (True, False)), name) for b in (7, 8, 16)}
        prior = full_cost(reference, name)
        assert costs[8] < costs[7] and costs[8] < prior
        delta = (before - costs[8] - extra - D(".000002")).to_integral_value(rounding=ROUND_FLOOR)
        saved = (jobs - 2300) * delta - reserve
        baseline = D(original)
        revised = (baseline + D(".0005") - saved / YEAR).quantize(D(".001"), rounding=ROUND_CEILING)
        assert revised < D(previous or original)
        gain = baseline - D(".0005") - revised
        attempts = 316 * jobs + D("1.05") * 3322566
        margin = gain * YEAR / attempts
        print(label, jobs, "delta, years, saved lower, %, speedup, margin seconds and us/step",
              delta, revised, gain, round(100 * gain / baseline, 7),
              round((baseline - D(".0005")) / revised, 8),
              round(margin, 6), round(margin * 10**6 / SPAN, 6))
        if jobs < 1660000:
            print("Full-job seconds for geometric, old 1584, equal 7, shifted 8, equal 16",
                  before, prior, costs[7], costs[8], costs[16])
            print("Years vs earlier allowance, matched 1584, equal 7 and equal 16",
                  D(previous or original) - revised,
                  *(round((value - costs[8]) * (jobs - 2300) / YEAR, 6)
                    for value in (prior, costs[7], costs[16])))
        if label == "rounded":
            equal, shifted = (full_cost(pair, name) for pair in controls)
            assert shifted < equal
            net = (before - shifted - extra - D(".000002")).to_integral_value(rounding=ROUND_FLOOR)
            cost = baseline + D(".0005") - ((jobs - 2300) * net - reserve) / YEAR
            ceiling = cost.quantize(D(".001"), rounding=ROUND_CEILING)
            gain = baseline - D(".0005") - ceiling
            print("Larger layout delta, ceiling, %, speedup, vs equal years and us/step",
                  net, ceiling, round(100 * gain / baseline, 7),
                  round((baseline - D(".0005")) / ceiling, 8),
                  round((equal - shifted) * (jobs - 2300) / YEAR, 6),
                  round((equal - shifted) * (jobs - 2300) * 10**6 / (attempts * SPAN), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the stream and cost checks")
    plans = grid()
    equal, shifted = larger_grid(plans)
    certificate([*plans.values(), *equal, *shifted])
    arithmetic(plans, shifted)
    replay(plans, shifted)
    bills(plans, (equal, shifted))
