"""Check grouped powers on signed prime-search inputs using shared color bins."""

from collections import defaultdict
from random import Random

import gmpy2 as mp
from flint import fmpz

from gfn_discovery_lift_blocks_price import (
    BITS, DIGIT, FIRST, LIMIT, MIXED, SPAN, Layout, quote, run_plan, shifts, winners,
)
from gfn_discovery_quarter_mask import N, first


SEED = 20261223041


class Arithmetic:
    """Count the actual square, tripled-square and product instructions."""

    def __init__(self, modulus):
        self.modulus = modulus
        self.squares = self.products = 0

    def mul(self, x, y):
        self.products += 1
        return x*y % self.modulus

    def square(self, x, triple=False):
        self.squares += 1
        return x*x*(3 if triple else 1) % self.modulus

    def power(self, x, e):
        if not e:
            return 1
        y = x
        for digit in bin(e)[3:]:
            y = self.square(y)
            if digit == "1":
                y = self.mul(y, x)
        return y

    def windows(self, terms, bits):
        """Four-bit simultaneous powering with at most fifteen buckets."""
        assert all(0 <= weight < 1 << bits for _, weight in terms)
        value = 1
        for i in reversed(range((bits+3)//4)):
            for _ in range(min(4, bits-4*i)):
                value = self.square(value)
            bins = [1]*16
            for x, e in terms:
                digit = (e >> (4*i)) & 15
                if digit:
                    bins[digit] = self.mul(bins[digit], x)
            prefix = 1
            for digit in range(15, 0, -1):
                prefix = self.mul(prefix, bins[digit])
                value = self.mul(value, prefix)
        return value

    def mask(self, factors, base, start, stop):
        """Add base^(2^stop-2^start) to a joint scan by caching a run of ones."""
        if start == stop:
            return
        width, _, _ = run_plan(stop-start)
        cached = base
        length = 1
        for bit in bin(width)[3:]:
            x = cached
            for _ in range(length):
                x = self.square(x)
            cached = self.mul(cached, x)
            length *= 2
            if bit == "1":
                cached = self.mul(self.square(cached), base)
                length += 1
        assert length == width
        copies, tail = divmod(stop-start, width)
        for j in range(copies):
            factors[stop-(j+1)*width].append(cached)
        for j in range(tail):
            factors[start+j].append(base)

    def scan(self, factors, correction):
        top = max(max(factors), correction.bit_length()-1)
        value = 3 if correction >> top else 1
        for bit in range(top, -1, -1):
            if bit < top:
                value = self.square(value, mp.bit_test(correction, bit))
            for x in factors.get(bit, ()):
                value = self.mul(value, x)
        return value


def weights(spec, rng):
    """Alternating reference coefficients keep one color implicit on odd shifts."""
    k = shifts(spec.colors)
    tape = [rng.randrange(spec.colors) for _ in range(spec.samples+k-1)]
    rows = [[DIGIT if not h % 2 else 0]+[rng.randrange(LIMIT) for _ in range(spec.colors-1)]
            for h in range(k)]
    r = [1+sum(row[tape[i+h]] for h, row in enumerate(rows))
         for i in range(spec.samples)]
    assert all(1 <= w <= 1 << spec.height for w in r)
    return tape, rows, r


def shared(spec, states, words, modulus, draws):
    """Accumulate only committed spans. Return the two residues and operation count."""
    tape, rows, r = draws
    k = len(rows)
    n = spec.inside
    h = spec.height
    a, b = spec.first, spec.width
    calc = Arithmetic(modulus)
    assert len(words) == spec.samples == len(states)-1
    bins = {(j, c): 1 for j in range(-1, k) for c in range(spec.colors) if c or not j % 2}
    assert len(bins) == spec.bins
    seeds = short_high = short_low = 1
    correction = 0
    for i, word in enumerate(words):
        x = states[i]
        correction += word*r[i]
        if i % (n+1) == 0:
            seeds = calc.mul(seeds, x)
            short_high = calc.mul(short_high, calc.power(x, r[i]-1))
            if i:
                short_low = calc.mul(short_low, calc.power(x, (1 << h)-r[i-1]))
        else:
            for j in range(-1, k):
                key = j, tape[i+j]
                if key in bins:
                    bins[key] = calc.mul(bins[key], x)
    # The full shift at j=0 partitions the inputs of the long blocks.
    whole = 1
    for color in range(spec.colors):
        whole = calc.mul(whole, bins[0, color])
    positives = [(x, rows[j][c]) for (j, c), x in bins.items() if j >= 0]
    negatives = [(x, DIGIT-rows[j+1][c]) for (j, c), x in bins.items() if j < k-1]
    negatives.append((whole, (1 << h)-1-k*DIGIT))
    long_high = calc.windows(positives, BITS)
    long_low = calc.windows(negatives, h)
    factors = defaultdict(list)
    factors[0].append(calc.mul(short_low, long_low))
    factors[h].append(states[0])
    factors[a].append(short_high)
    factors[b].append(long_high)
    calc.mask(factors, calc.mul(seeds, whole), h, a)
    calc.mask(factors, whole, a, b)
    right = calc.scan(factors, correction)
    left = calc.power(states[-1], r[-1])
    bill = quote(spec, "colors")
    assert calc.squares <= bill.squares and calc.products <= bill.products
    return left, right, calc


def check(spec, states, words, modulus, draws):
    """Compare the actual scan to individual positive powers, including nonunits."""
    left, right, calc = shared(spec, states, words, modulus, draws)
    r = draws[-1]
    direct = 1
    for i, word in enumerate(words):
        width = spec.first if i % (spec.inside+1) == 0 else spec.width
        assert 0 <= word < 1 << width
        exponent = (mp.mpz(r[i]) << width)-(r[i-1] if i else 0)
        assert exponent > 0
        direct *= mp.powmod(states[i], exponent, modulus)*mp.powmod(3, word*r[i], modulus)
        direct %= modulus
    assert right == direct and left == pow(states[-1], r[-1], modulus)
    return left == right and all(states), calc


def walk(spec, chunks, modulus, seed=1, errors=None):
    errors = errors or {}
    states = [seed]
    for i, chunk in enumerate(chunks):
        width = spec.first if i % (spec.inside+1) == 0 else spec.width
        x = mp.powmod(states[-1], mp.mpz(1) << width, modulus)
        y = mp.powmod(3, chunk, modulus)
        states.append(int(x*y*errors.get(i, 1) % modulus))
    return states


def head(bits):
    """Directed integer enclosure of the old-width padded 484 control."""
    plan = first()
    base = mp.mpz(plan.radix)
    assert plan.d == 484 and plan.radix == 4*121*plan.s
    # (121*S)^N/(S^3 * 11^21) = (121*S)^(N-3) / 11^15.
    low = high = mp.mpz(1)
    scale = 0
    for bit in bin(N-3)[2:]:
        factor = (base >> 2) if bit == "1" else 1
        low = low*low*factor
        high = high*high*factor
        trim = max(0, high.bit_length()-bits-96)
        low >>= trim
        high = -(-high >> trim)
        scale = 2*scale+trim
    cut = 328_310_587-bits-scale
    assert cut >= 0
    result = (low//11**15) >> cut
    assert result == (high//11**15) >> cut
    assert result.bit_length() == bits+1-184
    # Independently construct the first span with directed MPFR powers.
    w = mp.mpz(plan.s)**2*11**11
    z = (mp.mpz(plan.s)*11**10) << BITS
    for rounding in (mp.RoundUp, mp.RoundDown):
        with mp.context(precision=SPAN+192, round=rounding):
            ref = mp.mpfr(base)**N/(2*w*z)
            mantissa, shift = ref.as_mantissa_exp()
            count = 332_504_890-BITS-SPAN-shift
            assert mantissa >> count == result >> (bits-SPAN)
    return result


def chunks(spec, prefix):
    widths = [spec.first]+[spec.width]*spec.inside
    assert sum(widths) == SPAN
    assert spec.first % MIXED == FIRST and spec.width % MIXED == 0
    remaining = SPAN*spec.spans
    data = []
    for width in widths*spec.spans:
        remaining -= width
        data.append(prefix[remaining:remaining+width])
    assert not remaining and prefix >> (SPAN*spec.spans) == 0
    return data


def local_alias(spec, prefix, modulus, samples, draws):
    """Plant errors at the last three existing checkpoints in the grouped run."""
    width = MIXED
    last = samples[-2]
    acc = [1, 1]
    for i in range(spec.width//width):
        pos = (spec.width//width-1-i)*width
        word = prefix[pos:pos+width]
        error = {2: 2, 1: pow(8, -1, modulus), 0: 4}.get(pos//width, 1)
        last = int(mp.powmod(last, mp.mpz(1) << width, modulus)
                   *mp.powmod(3, word, modulus)*error % modulus)
        acc = [acc[0]*error % modulus, acc[1]**2*error % modulus]
    assert acc == [1, 1] and last != samples[-1]
    # The three errors have net ratio 2^(4^w - 3*2^w + 2).
    if modulus == (1 << 64)-59:
        q = 5_594_472_617_641
        assert q > LIMIT and fmpz(q).is_prime() and (modulus-1) % q == 0
        ratio = last*pow(samples[-1], -1, modulus) % modulus
        assert pow(ratio, (modulus-1)//q, modulus) != 1
        assert draws[-1][-1] % q != 0
    damaged = samples[:-1]+[last]
    left, right, _ = shared(spec, damaged, chunks(spec, prefix), modulus, draws)
    assert left != right
    return last


def controls():
    rng = Random(SEED+1)
    count = 0
    for colors in range(3, 9):
        spec = Layout(1, 32*MIXED, colors)
        draws = weights(spec, rng)
        for p in (1009, 785):
            for ones in (False, True):
                words = [mp.mpz(ones)*((mp.mpz(1) << width)-1)
                         for width in [spec.first]+[spec.width]*spec.inside]
                states = walk(spec, words, p, 3)
                assert check(spec, states, words, p, draws)[0]
                assert not check(spec, [0]*len(states), words, p, draws)[0]
                altered = states.copy()
                altered[2:4] = [5, 157] if p == 785 else [0, 1]
                assert not check(spec, altered, words, p, draws)[0]
                count += 3
    # The positive check must handle empty or fully saturated color sums.
    k = shifts(spec.colors)
    words = [mp.mpz(0)]*spec.samples
    states = walk(spec, words, 1009, 3)
    for endpoint in (0, DIGIT):
        tape = [1]*(spec.samples+k-1)
        rows = [[DIGIT if not j % 2 else 0]+[endpoint]*(spec.colors-1) for j in range(k)]
        extreme = tape, rows, [1+k*endpoint]*spec.samples
        assert check(spec, states, words, 1009, extreme)[0]
        count += 1
    print("All-color positive-power controls", count)


def grouped():
    bill = winners(32)["colors"]
    spec = bill.spec
    draws = weights(spec, Random(SEED))
    prefix = head(SPAN*spec.spans)
    data = chunks(spec, prefix)
    count = 0
    for p in (1_000_000_007, 1009*1013, (1 << 64)-59):
        if p > 1 << 63:
            assert fmpz(p).is_prime()
        states = walk(spec, data, p)
        assert states[-1] == mp.powmod(3, prefix, p)
        passed, actual = check(spec, states, data, p, draws)
        assert passed
        damaged = local_alias(spec, prefix, p, states, draws)
        print("Full group, modulus, endpoint, changed terminal, squares, products",
              p, states[-1], damaged, actual.squares, actual.products)
        for step in (1, 7, 29, 71):
            errors = {i: i+5 for i in range(0, spec.samples, step)}
            bad = walk(spec, data, p, errors=errors)
            assert bad[-1] != states[-1]
            left, right, _ = shared(spec, bad, data, p, draws)
            assert left != right
            count += 1
    print("Full steps, samples, clustered rejections", SPAN*spec.spans, spec.samples, count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    controls()
    grouped()
