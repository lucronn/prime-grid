"""Two adaptive aggregate reads over pairwise independent cyclic grid positions."""
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd, isqrt
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_single import PHI, Q, RESIDUE, single_row
from grid_circle_tracks import accepts, weighted_row
from grid_record_pixels import viewer_rows
from proth_eta import GEN, FIELD, ORDER, generator, position

EXP = 332_192_831
GROUPS = 31
SIZE = 5 << 19
LENGTH = GROUPS*SIZE
PERIOD = 7*11*13
PREFIX = 96


def probability():
    assert all(EXP % d for d in range(2, isqrt(EXP)+1))
    assert 2*EXP+1 > LENGTH and 16*SIZE < ORDER
    assert gcd(Q, RESIDUE) == 1 and PHI == sum(gcd(r, Q) == 1 for r in range(Q))
    log2 = arb(2).log()
    ell = (EXP-1)*log2
    end = EXP*log2+arb(2*Q).log()
    w = ell-192*log2
    assert 100_000_008 < (ell+arb(Q).log())/arb(10).log() < end/arb(10).log() < 100_000_009
    assert w > arb(8*10**9).log()
    a = arb(Q)/PHI*(1-3*PHI/(840*ell))/end
    b = arb(Q)/PHI*(1+3*PHI/(840*w))/w
    series = arb.pi()**2/6
    for p in (2, 3, 5):
        series *= 1-arb(1)/(p*p)
    f = b*(series-1)+arb(2*Q)/(1 << 96)
    success = (3*LENGTH*a-LENGTH*((LENGTH-1)+2*(SIZE-1))*b*(b+f))/4
    print("One position, prime lower/upper, extra upper", a, b, f)
    print("Verified output lower bound, if exact aggregates are available", success)
    assert success > arb("0.50186485")


def masks(s, groups=GROUPS):
    # The zero sum uses the orthogonal half. All other sums use the odd half.
    return [u for u in range(1, groups+1) if s == 0 or (s & u).bit_count() % 2]


def buckets(s, u, groups=GROUPS):
    return [g for g in range(1, groups+1) if (u & g).bit_count() % 2 == int(s != 0)]


def isolation():
    tested = 0
    for h in (1, 2, 3):
        for groups in combinations_with_replacement(range(1, GROUPS+1), h):
            s = 0
            for g in groups:
                s ^= g
            choices = masks(s)
            isolated = Counter()
            for u in choices:
                picked = [g for g in groups if (u & g).bit_count() % 2 == int(s != 0)]
                if len(picked) == 1:
                    isolated[picked[0]] += 1
            for g in groups:
                bound = 4-h-2*(groups.count(g)-1)
                assert 4*isolated[g] >= bound*len(choices)
            tested += 1
    print("Checked all group multisets of one through three marks", tested)


class Words:
    """Acyclic concatenation of zero/one steps. Nodes 0 and 1 are the two letters."""

    def __init__(self):
        self.nodes = [None, None]
        self.index = {}

    def join(self, x, y):
        if x is None:
            return y
        if y is None:
            return x
        if (x, y) not in self.index:
            self.index[x, y] = len(self.nodes)
            self.nodes.append((x, y))
        return self.index[x, y]

    def repeat(self, x, n):
        result = None
        while n:
            if n & 1:
                result = self.join(result, x)
            n >>= 1
            if n:
                x = self.join(x, x)
        return result

    def steps(self, n, a, b, m, zero=0, one=1):
        """Offsets of floor((a*i+b)/m) for i=0,...,n, represented by n differences."""
        assert 0 <= a < m and 0 <= b < m and n >= 0
        k = (a*n+b)//m
        if not k:
            return self.repeat(zero, n)
        first = (m-b+a-1)//a
        last = (k*m-b+a-1)//a
        result = self.join(self.repeat(zero, first-1), one)
        if k > 1:
            q, r = divmod(m, a)
            short = self.join(self.repeat(zero, q-1), one)
            long = self.join(zero, short)
            gaps = self.steps(k-1, r, (m-b+a-1) % a, a, short, long)
            result = self.join(result, gaps)
        return self.join(result, self.repeat(zero, n-last))

    def expand(self, root):
        words = [bytes([0]), bytes([1])]
        for left, right in self.nodes[2:]:
            words.append(words[left]+words[right])
        return words[root] if root is not None else b""


def word_checks():
    total = 0
    for m in range(1, 19):
        for a in range(m):
            for b in range(m):
                words = Words()
                for n in (0, 1, 2, 7, 17, 33, 64):
                    root = words.steps(n, a, b, m)
                    expected = bytes(((i+1)*a+b)//m-(i*a+b)//m for i in range(n))
                    assert words.expand(root) == expected
                    total += 1
    print("Independent literal comparisons of floor differences", total)


def packed(value):
    return sum(int(bit) << j for j, bit in enumerate(value.to_list()))


def scale(values, exponent):
    """Multiply an array of binary-field tags by a fixed power of the field generator."""
    modulus = int(sum(int(bit) << j for j, bit in enumerate(FIELD.modulus())))
    factor = packed(GEN**exponent)
    answer = np.zeros_like(values)
    for j in range(26):
        answer ^= ((values >> j) & 1)*factor
        factor <<= 1
        if factor >= 1 << 26:
            factor ^= modulus
    return answer


def evaluate(words, allowed, increments):
    """Run the same block on all possible initial offsets in a small cyclic table."""
    tags = allowed.astype(np.uint32)
    counts = allowed.astype(np.int64)
    blocks = [(1, inc % len(tags), counts, tags) for inc in increments]
    for l, r in words.nodes[2:]:
        length, step, left_count, left_tag = blocks[l]
        more, change, right_count, right_tag = blocks[r]
        count = left_count+np.roll(right_count, -step)
        tag = left_tag ^ scale(np.roll(right_tag, -step), length)
        blocks.append((length+more, (step+change) % len(tags), count, tag))
    return blocks


def read(counts, tags, size, rng):
    """First project onto five bits. Only the chosen groups enter the second result."""
    s = 0
    for g, count in enumerate(counts, 1):
        if int(count) % 2:
            s ^= g
    u = rng.choice(masks(s))
    chosen = buckets(s, u)
    tag = FIELD.zero()
    for r, g in enumerate(chosen):
        value = int(tags[g-1])
        tag += FIELD([(value >> i) & 1 for i in range(26)])*GEN**(r*size+1)
    label = None
    if not tag.is_zero():
        rank, j = divmod(position(tag)-1, size)
        if rank < len(chosen):
            label = (chosen[rank]-1)*size+j
    return s, u, packed(tag), label


def controls():
    # Use the unwrapped polynomial U_1 W in a 4M cyclic table.
    m = (1 << 9)-1
    left = np.zeros(4*m, np.uint8)
    right = np.zeros(4*m, np.uint8)
    for x in range(1, isqrt(2*Q*m)+1, 2):
        if x*x % Q == 1:
            left[(x*x-1)//Q] = 1
    for y in range(4, isqrt(2*Q*m)+1, 4):
        if y*y % Q == 16:
            right[(y*y-16)//Q] = 1
    row = np.zeros_like(left)
    for shift in np.flatnonzero(left):
        row ^= np.roll(right, int(shift))
    reference = single_row(2*m-1)
    assert np.packbits(row[:2*m], bitorder="little").tobytes() == reference.to_bytes((2*m+7)//8, "little")
    sums, _ = weighted_row(2*m-1)
    raw = viewer_rows(f"process.stdout.write(primeProgression({RESIDUE+Q*(2*m-1)},{m},{Q}).reverse());")
    for i, prime in enumerate(raw):
        n = RESIDUE+Q*(m+i)
        assert accepts(n, int(sums[m+i])) == bool(prime) == bool(fmpz(n).is_prime())
    rng = Random(2141)
    totals = Counter()
    # Include low-density examples chosen explicitly to exercise isolation.
    trials = [(start, 7, 1) for start in (130, 4, 60, 256)]
    trials.append((337, 23, 1))
    for _ in range(48):
        size = rng.choice((1, 3, 5, 11))
        trials.append((rng.randrange(m), rng.randrange(m), size))
    for a, b, size in trials:
        starts = [(a+g*b*size) % m for g in range(GROUPS)]
        words = Words()
        roots = [words.steps(size, b, start, m) for start in starts]
        blocks = evaluate(words, row, (b, b-m))
        counts, tags = [], []
        for start, root in zip(starts, roots, strict=True):
            length, step, count, tag = blocks[root]
            hits = [j for j in range(size) if sums[m+(start+j*b) % m] & 1]
            expected = sum((GEN**j for j in hits), FIELD.zero())
            assert length == size and (start+step) % (4*m) == (start+size*b) % m
            assert count[m+start] == len(hits) and tag[m+start] == packed(expected)
            counts.append(len(hits))
            tags.append(packed(expected))
        s, u, code, label = read(counts, tags, size, rng)
        picked = buckets(s, u)
        hits = [i for i in range(GROUPS*size)
                if 1+i//size in picked and sums[m+(a+i*b) % m] & 1]
        explicit = sum((GEN**(picked.index(i//size+1)*size+i % size+1) for i in hits), FIELD.zero())
        assert packed(explicit) == code
        if len(hits) == 1:
            assert hits[0] == label
            totals["isolated"] += 1
        if label is not None:
            idx = (a+label*b) % m
            n = RESIDUE+Q*(m+idx)
            decision = accepts(n, int(sums[m+idx]))
            assert decision == bool(raw[idx])
            totals["verified" if decision else "rejected"] += 1
    assert totals["isolated"] and totals["verified"]
    print("Small cyclic products, group summaries, viewer checks, returns",
          len(trials), len(trials)*GROUPS, len(raw), totals)


def floor_sum(n, a, b, m):
    total = 0
    while True:
        q, a = divmod(a, m)
        total += q*n*(n-1)//2
        q, b = divmod(b, m)
        total += q*n
        levels, b = divmod(a*n+b, m)
        if not levels:
            return total
        n, a, m = levels, m, a


def prefixes():
    digest = sha256(b"Prime Grid 9699690 + 2141").digest()
    a, b = (int.from_bytes(digest[i:i+12], "big") for i in (0, 12))
    base = 1 << PREFIX
    lower = floor_sum(LENGTH+1, b, a, base)
    upper = floor_sum(LENGTH+1, b+1, a+1, base)
    assert lower == upper
    print("High prefixes, exact sum of wrap counts", a, b, lower)
    return a, b


def full_width():
    """Actual prime-size affine labels. The bounded periodic screen tests 7, 11 and 13."""
    a, b = prefixes()
    base = 1 << PREFIX
    m = (pow(2, EXP, PERIOD)-1) % PERIOD
    unit = pow(2, EXP-PREFIX, PERIOD)
    allowed = np.array([gcd(r, PERIOD) == 1 for r in range(PERIOD)], np.uint8)
    start_time = perf_counter()
    words = Words()
    starts = []
    roots = []
    for i in range(0, LENGTH, SIZE):
        wraps, offset = divmod(a+i*b, base)
        starts.append((RESIDUE+Q*(m+(a+i*b)*unit-m*wraps)) % PERIOD)
        roots.append(words.steps(SIZE, b, offset, base))
    increments = Q*b*unit, Q*(b*unit-m)
    blocks = evaluate(words, allowed, increments)
    counts, tags = [], []
    for j, (start, root) in enumerate(zip(starts, roots, strict=True)):
        size, step, count, tag = blocks[root]
        assert size == SIZE
        if j+1 < GROUPS:
            assert (start+step) % PERIOD == starts[j+1]
        counts.append(int(count[start]))
        tags.append(int(tag[start]))
    elapsed = perf_counter()-start_time
    print("Positions, concatenations, survivors, excluded, block seconds",
          LENGTH, len(words.nodes)-2, sum(counts), LENGTH-sum(counts), elapsed)
    print("First and last group", (counts[0], tags[0]), (counts[-1], tags[-1]))
    print("Periodic control: first read, mask, second read, decoded position",
          read(counts, tags, SIZE, Random(2141)))
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"compare"
        source = Path(__file__).with_name("grid_circle_cyclic_check.cpp")
        run(["rtk", "proxy", "c++", "-std=c++17", "-O3", str(source), "-o", str(exe)], check=True)
        start_time = perf_counter()
        data = run(["rtk", "proxy", str(exe), str(a), str(b)], capture_output=True, check=True)
        elapsed = perf_counter()-start_time
        direct = [tuple(map(int, line.split())) for line in data.stdout.splitlines()]
        assert direct == list(zip(counts, tags))
        print("Direct count and tag pairs, seconds", len(direct), elapsed)
    return counts, tags


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    generator()
    probability()
    isolation()
    word_checks()
    controls()
    full_width()
