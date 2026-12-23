"""One multiplicative norm-one character for a whole Proth interval."""
from math import comb, gcd, isqrt
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from proth_cm58wraplogroot import EXPONENT, WIDE, wide_mask

PRIZE_BITS = 27
MODULUS = 0x651A0B5D682C53


def binary(z):
    return sum(int(value) << i for i, value in enumerate(z.to_list()))


class Circle:
    def __init__(self, bits):
        self.bits = bits
        self.size = (1 << bits)+1
        self.prime = 2*self.size+1
        assert fmpz(self.prime).is_prime()
        primes = [int(q) for q, _ in fmpz(self.size).factor()]
        if bits == PRIZE_BITS:
            polynomial = fmpz_mod_poly_ctx(2)([(MODULUS >> j) & 1 for j in range(55)])
            assert polynomial.is_irreducible()
            self.field = fq_default_ctx(modulus=polynomial, var="z")
            self.gamma = self.field.gen()
        else:
            self.field = fq_default_ctx(2, 2*bits, "z")
            self.gamma = self.field.gen()**((1 << bits)-1)
        self.polys = fq_default_poly_ctx(self.field)
        assert self.gamma**self.size == 1
        assert all(self.gamma**(self.size//q) != 1 for q in primes)
        # Work modulo sign, so 2 only has to generate the quotient by ±1.
        self.step = isqrt(self.size)+1
        self.back = pow(2, -self.step, self.prime)
        self.inverse = self.gamma**(self.size-self.step)
        self.logs = {}
        self.exponents = {}
        for j in range(self.step):
            self.logs[self.fold(pow(2, j, self.prime))] = j
            self.exponents[self.gamma**j] = j
        assert all(self.fold(pow(2, self.size//q, self.prime)) != 1 for q in primes)

    def fold(self, x):
        x %= self.prime
        return min(x, self.prime-x)

    def character(self, x):
        x = self.fold(x)
        if not x:
            return self.field.zero()
        for j in range(0, self.size, self.step):
            if x in self.logs:
                return self.gamma**(j+self.logs[x])
            x = self.fold(x*self.back)
        raise AssertionError("missing discrete logarithm")

    def representative(self, z):
        for j in range(0, self.size, self.step):
            if z in self.exponents:
                return self.fold(pow(2, j+self.exponents[z], self.prime))
            z *= self.inverse
        raise AssertionError("not a circle element")

    def endpoint(self, m):
        delta = (2+pow(2, -m, self.prime))*pow(3, -1, self.prime) % self.prime
        return self.size+(self.prime-delta-self.size) % self.prime

    def decode(self, word, m):
        """Return singleton first, then the unique pair if it exists."""
        if word.is_zero():
            return []
        end = self.endpoint(m)
        conjugate = word**(1 << self.bits)
        options = []
        if word*conjugate == 1:
            options.append([end-self.representative(word)])
        constant = word/conjugate
        poly = self.polys([constant, word, 1])
        roots = [z for z, _ in poly.roots() if z**self.size == 1]
        if len(roots) == 2:
            options.append(sorted(end-self.representative(z) for z in roots))
        return options


def proof_queue(choices, live):
    """One representative per viable explanation, singleton first."""
    return [group[0] for group in choices if all(live(i) for i in group)]


def proper_splits(m, first, end, limit):
    """Enumerate proper unitary pairs up to an inclusive smaller-side limit."""
    for d in range(5, limit+1, 2):
        if d % 3 == 0:
            continue
        start = (-pow(2, -m, d)-2)*pow(3, -1, d) % d
        for i in range(first+(start-first) % d, end, d):
            n = 1+((2+3*i) << m)
            y = n//d
            if d < y and gcd(d, y) == 1:
                yield d, y


def direct_pairs(circle, m):
    end = circle.endpoint(m)
    limit = isqrt(1+((2+3*(end-1)) << m))
    total = circle.field.zero()
    pairs = 0
    for d, y in proper_splits(m, end-circle.size, end, limit):
        total += circle.character(d)*circle.character(y)
        pairs += 1
    normalizer = circle.character(3*pow(2, m, circle.prime))
    return total/normalizer, pairs


def verify_small():
    labels = primes = splits = decoded = squareful = 0
    pair_time = proof_time = 0
    for bits, exponents in ((2, range(5, 32, 2)), (3, range(7, 30, 2)),
                             (5, range(9, 22, 2)), (6, range(11, 20, 2)), (11, (15,))):
        circle = Circle(bits)
        for m in exponents:
            end = circle.endpoint(m)
            assert 3*end < 1 << m and m % 2
            start = process_time()
            observed, pairs = direct_pairs(circle, m)
            pair_time += process_time()-start
            splits += pairs
            start = process_time()
            ns = {i: 1+((2+3*i) << m) for i in range(end-circle.size, end)}
            hits = [i for i, n in ns.items() if pow(3, (n-1)//2, n) == n-1]
            proof_time += process_time()-start
            assert hits == [i for i, n in ns.items() if fmpz(n).is_prime()]
            expected = circle.field.zero()
            squarefree_word = circle.field.zero()
            for i, n in ns.items():
                if i in hits:
                    expected += circle.character(end-i)
                # Independent divisor expansion with the squarefree filter on just x.
                factors = fmpz(n).factor()
                squareful += any(e > 1 for _, e in factors)
                divisors = [1]
                for p, _ in factors:
                    divisors += [int(p)*x for x in divisors]
                for x in divisors:
                    if x > 1 and x % 6 == 1:
                        squarefree_word += circle.character(x)*circle.character(n//x)
            assert squarefree_word == observed*circle.character(3*pow(2, m, circle.prime))
            assert observed == expected
            labels += len(ns)
            primes += len(hits)
            if len(hits) <= 2:
                choices = circle.decode(observed, m)
                if hits:
                    assert hits in choices
                    queue = proof_queue(choices, lambda i: True)
                    assert len(queue) <= 2 and any(i in hits for i in queue)
                else:
                    assert not choices
                decoded += 1
    print("Small labels, primes, repeated-factor labels, proper unitary splits, short lists",
          labels, primes, squareful, splits, decoded)
    print("Direct pair scan / direct Proth ms", round(1000*pair_time, 3), round(1000*proof_time, 3))


def check_decoder(circle):
    end = circle.endpoint(EXPONENT)
    assert (end-circle.size, end) == (45_003_921, 179_221_650)
    rng = Random(20261217)
    tests = [[1], [circle.size], [1, circle.size]]
    tests += [rng.sample(range(1, circle.size+1), 2) for _ in range(24)]
    for positions in tests:
        word = circle.field.zero()
        for value in positions:
            word += circle.character(value)
        assert sorted(end-r for r in positions) in circle.decode(word, EXPONENT)
    triple = [45_003_961, 111_780_989, 112_444_541]
    a, b, c = [circle.character(end-i) for i in triple]
    assert a+b == c
    choices = circle.decode(a, EXPONENT)
    assert choices == [triple[:1], triple[1:]]
    for mask in range(8):
        live = {i for j, i in enumerate(triple) if (mask >> j) & 1}
        queue = proof_queue(choices, live.__contains__)
        expected = triple[:1] if mask & 1 else []
        if mask & 6 == 6:
            expected.append(triple[1])
        assert queue == expected
    print("Positive decoder cases, ambiguous example", len(tests), triple)


def exceptions(raw, first, end):
    bad = set()
    for a in range(30):
        for q, _ in fmpz(EXPONENT+a).factor():
            q = int(q)
            if q > 29:
                continue
            v = 1
            while (k := v**q << a) < 3*end:
                i, rem = divmod(k, 3)
                if first <= i and rem == 2 and raw[i//8] >> (i % 8) & 1:
                    bad.add(i)
                v += 2
    return len(bad)


def model(total, clean, ambiguous):
    lo, hi = arb(149)/10**9, arb(151)/10**9
    result = arb(0)
    two_tests = arb(0)
    for t in (1, 2):
        remaining = total-t
        loss = sum(comb(remaining, j)*hi**j*comb(t+j, 2)/(WIDE-t-j-1)
                   for j in range(0, 12, 2))
        bound = (1-hi)**remaining-comb(remaining, 12)*hi**12-loss
        events = comb(clean, t)-(3*ambiguous if t == 2 else 0)
        result += events*lo**t*bound
        two_tests += comb(clean, t)*lo**t*bound
    assert result > arb("0.55829")
    print("Conditional estimates, one and two tests", result.str(18), two_tests.str(18))


def archive(circle):
    raw = wide_mask(False)
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"circle"
        source = Path(__file__).with_suffix(".cpp")
        run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source), "-o", exe], check=True)
        text = run([exe], input=raw, capture_output=True, check=True).stdout
    word, index_sum, *counts = map(int, text.split())
    assert sum(counts) == circle.size//3
    assert counts[1:] == [9_714_629, 923_293, 29_224]
    assert word == 0x0D84DE181A526C and index_sum == 1_306_014_956_268_448
    total = sum(i*n for i, n in enumerate(counts))
    end = circle.endpoint(EXPONENT)
    bad = exceptions(raw, end-circle.size, end)
    assert (total, bad) == (11_648_887, 436)
    element = circle.field([(word >> i) & 1 for i in range(54)])
    scale = circle.character(3*pow(2, EXPONENT, circle.prime))
    assert binary(scale*element) == 0x1D0595D6734EEF
    print("Trial XOR, surviving indices, exceptions, cubic orbit counts", hex(word), total, bad, counts)
    model(total, total-bad, counts[-1])


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    verify_small()
    prize = Circle(PRIZE_BITS)
    check_decoder(prize)
    archive(prize)
