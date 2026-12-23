"""Read up to four grid locations from five residues of the prime product."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations_with_replacement, product
from math import exp, factorial, gcd, lcm, log, log1p, prod
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import mpz, powmod

import grid_affine_word_shifts as grid


PERIODS = (3, 37, 47, 53)
SPAN = prod(PERIODS)
WEIGHTS = tuple((SPAN//w)*pow(SPAN//w, -1, w) for w in PERIODS)
PAIR_PRIME = 2_212_009
CHECK = PAIR_PRIME*((1 << 31)-1)


def cell_value(base, j, size, modulus):
    return (1+pow(base, size, modulus)*pow(2, 32*j, modulus)) % modulus


def assignments(rows, target, size, period, modulus):
    """All ordered column residues with this product, keeping any collisions."""
    cut = len(rows)//2
    choices = [[(j, cell_value(b, j, size, modulus)) for j in range(period)] for b in rows]
    table = defaultdict(list)
    for half in product(*choices[:cut]):
        value = prod(v for _, v in half) % modulus
        table[value].append(tuple(j for j, _ in half))
    for half in product(*choices[cut:]):
        value = prod(v for _, v in half) % modulus
        need = target*pow(value, -1, modulus) % modulus
        for left in table.get(need, ()):
            yield left + tuple(j for j, _ in half)


class Decoder:
    """Locations use the shift grid's (base, even k) coordinates."""

    def __init__(self, bases, size=grid.SIZE, columns=grid.COUNT, counter=65537):
        self.rows = tuple(sorted(bases))
        self.size = size
        self.columns = columns
        self.counter = counter
        first = ((1 << 48)+1)//65537*counter*97*673
        self.moduli = (first, (1 << 37)-1, (1 << 47)-1, (1 << 53)-1, CHECK)
        assert columns//2 < SPAN
        assert all(pow(2, 32*w, m) == 1 for w, m in zip(PERIODS, self.moduli[:4], strict=True))
        assert all(pow(b, size, counter) == 1 for b in self.rows)
        values = {(b, j): cell_value(b, j, size, first) for b in self.rows for j in range(3)}
        assert all(gcd(v, first) == 1 for v in values.values())
        singles = {v: (cell,) for cell, v in values.items()}
        pairs = {values[a]*values[b] % first: (a, b)
                 for a, b in combinations_with_replacement(values, 2)}
        assert len(singles) == len(values)
        assert len(pairs) == len(values)*(len(values)+1)//2
        self.tables = ({1: ()}, singles, pairs)

    def anchors(self, count, target):
        """Unordered projected hits in the first window, with repetitions."""
        cut = max(0, count-2)
        right = self.tables[count-cut]
        for value, left in self.tables[cut].items():
            need = target*pow(value, -1, self.moduli[0]) % self.moduli[0]
            tail = right.get(need)
            if tail is not None and (not left or left[-1] <= tail[0]):
                yield left+tail

    def decode(self, words):
        """Return every compatible set in the even grid, assuming at most four hits."""
        if len(words) != 5 or any(not 0 <= v < m for v, m in zip(words, self.moduli)):
            raise ValueError("Expected five canonical residues")
        power = words[0] % self.counter
        if power not in (1, 2, 4, 8, 16):
            raise ValueError("Count residue outside the zero-to-four decoder")
        count = power.bit_length()-1
        if count == 0:
            return {()} if all(v == 1 for v in words) else set()
        matches = set()
        for first in self.anchors(count, words[0]):
            rows = tuple(b for b, _ in first)
            start = tuple(j for _, j in first)
            options = [tuple(assignments(rows, words[i], self.size, PERIODS[i],
                                         self.moduli[i])) for i in range(1, 4)]
            for rest in product(*options):
                columns = [sum(a*w for a, w in zip(parts, WEIGHTS, strict=True)) % SPAN
                           for parts in zip(start, *rest, strict=True)]
                if any(j == 0 or 2*j > self.columns for j in columns):
                    continue
                hits = tuple(sorted((b, 2*j) for b, j in zip(rows, columns, strict=True)))
                if len(set(hits)) != count:
                    continue
                check = prod(cell_value(b, k//2, self.size, CHECK) for b, k in hits) % CHECK
                if check == words[4]:
                    matches.add(hits)
        return matches


def verify_pair_uniqueness(decoder):
    """Certify all projected pairs without enumerating pairs of grid cells."""
    assert fmpz(PAIR_PRIME).is_prime() and fmpz((1 << 31)-1).is_prime()
    assert PAIR_PRIME % 64 != 1 and ((1 << 31)-1) % 64 != 1
    assert max(decoder.rows) < PAIR_PRIME
    assert pow(2, 32*SPAN, PAIR_PRIME) == 1
    assert all(pow(2, 32*(SPAN//w), PAIR_PRIME) != 1 for w in PERIODS)
    print("Widths, total bits", [m.bit_length() for m in decoder.moduli],
          sum(m.bit_length() for m in decoder.moduli))
    print("First window singles and pairs", *(len(t) for t in decoder.tables[1:]))
    for w, m in zip(PERIODS[1:], decoder.moduli[1:4], strict=True):
        seen = set()
        for b in decoder.rows:
            values = [cell_value(b, j, decoder.size, m) for j in range(w)]
            inverses = [pow(v, -1, m) for v in values]
            seen.update(a*c % m for j, a in enumerate(values)
                        for k, c in enumerate(inverses) if j != k)
        assert 1 not in seen and len(seen) == len(decoder.rows)*w*(w-1)
        print("Window and distinct ordered nontrivial ratios", w, len(seen))


def reduced():
    """Construct the actual gcds on small grids and cross-check by exact primality."""
    for count, extras in enumerate(((), (61,), (35,), (35, 61), (35, 61, 79))):
        odd = (11, 43, *extras)
        rows = tuple(u << 8 for u in odd)
        decoder = Decoder(rows, 16, 12, 17)
        labels = {(b, 2*j): 1+(b**16 << (32*j)) for b in rows for j in range(1, 7)}
        hits = tuple(sorted(cell for cell, n in labels.items() if fmpz(n).is_prime()))
        assert len(hits) == count
        modulus = mpz(lcm(*labels.values()))
        low = lcm(*odd)**16 << 159
        high = low << 161
        denominator = gcd(modulus, powmod(3, low, modulus)-1)
        numerator = gcd(modulus, powmod(3, high, modulus)-1)
        expected = prod(labels[cell] for cell in hits)
        assert numerator == expected*denominator
        words = tuple(numerator*pow(denominator, -1, m) % m for m in decoder.moduli)
        assert decoder.decode(words) == {hits}
        print("Reduced labels, prime hits, product bits", len(labels), count, expected.bit_length())


def model_odds(rows, flags, primes, adjustment):
    """Independent Bernoulli probabilities via Newton sums of the individual odds."""
    multiplier = exp(-sum(log1p(-1/p) for p in primes))
    mean = log_empty = 0.
    sums = [0.]*5
    for b, active in zip(rows, flags, strict=True):
        indices = np.flatnonzero(active)
        logs = grid.SIZE*log(b)+(indices+1)*grid.STEP*log(2)
        rate = multiplier*adjustment[indices]/logs
        mean += float(rate.sum())
        log_empty += float(np.log1p(-rate).sum())
        odds = rate/(1-rate)
        power = odds
        for k in range(1, 5):
            sums[k] += float(power.sum())
            power = power*odds
    probabilities = [exp(log_empty)]
    for k in range(1, 5):
        probabilities.append(sum((-1)**(j-1)*sums[j]*probabilities[k-j]
                                 for j in range(1, k+1))/k)
    print("Mean, probabilities 0 to 4, tail", mean, probabilities, 1-sum(probabilities))
    print("One or two, one to four, bound for 32+", sum(probabilities[1:3]),
          sum(probabilities[1:]), mean**32/factorial(32))


def synthetic_words(hits, moduli):
    """Build planted products by independent GMP powers on the original coordinates."""
    return tuple(int(prod(1+powmod(b, grid.SIZE, m)*powmod(2, grid.STEP*k, m)
                          for b, k in hits) % m) for m in moduli)


def planted(decoder, flags):
    """Exercise actual sieve survivors, including an intentional CRT ambiguity."""
    rows = decoder.rows
    rng = Random(2310)
    a, c = 37, 3*47*53
    first = flags[0, 1::2]
    index = np.flatnonzero(first[:-a-c] & first[a:-c] & first[c:-a] & first[a+c:])[0]
    j = int(index)+1
    twins = [tuple((rows[0], 2*(j+d)) for d in pair) for pair in ((0, a+c), (a, c))]
    words = [synthetic_words(t, decoder.moduli) for t in twins]
    assert words[0][:4] == words[1][:4] and words[0][4] != words[1][4]
    print("Swapped pairs, check words", twins, [w[4] for w in words])
    last = int(np.flatnonzero(flags[-1])[-1])+1
    cases = [(), *twins, ((rows[-1], last),)]
    for count in range(1, 5):
        for distinct in range(1, count+1):
            chosen = rng.sample(range(len(rows)), distinct)
            cells = set()
            while len(cells) < count:
                r = chosen[len(cells) % distinct]
                k = 2*rng.randint(1, decoder.columns//2)
                if flags[r, k-1]:
                    cells.add((rows[r], k))
            cases.append(tuple(sorted(cells)))
    for hits in cases:
        words = synthetic_words(hits, decoder.moduli)
        start = process_time()
        matches = decoder.decode(words)
        elapsed = process_time()-start
        assert matches == {hits}
        print("Planted count, distinct rows, matches, CPU ms", len(hits),
              len({b for b, _ in hits}), len(matches), round(1000*elapsed, 3))


def replay(decoder):
    verify_pair_uniqueness(decoder)
    reduced()
    with TemporaryDirectory() as directory, redirect_stdout(StringIO()):
        control = grid.screen(decoder.rows)
        lib = grid.compile_square(directory)
        flags, primes = grid.batch_screen(lib, decoder.rows, control)
        del control
        adjustment = grid.extra_depth(decoder.rows, flags)
    print("Grid survivors", int(flags.sum()))
    model_odds(decoder.rows, flags, primes, adjustment)
    planted(decoder, flags)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--decode", nargs=5, type=int, metavar="WORD",
                        help="return all compatible (base, even k) sets for at most four hits")
    args = parser.parse_args()
    reader = Decoder(grid.bases())
    if args.decode is None:
        replay(reader)
    else:
        print(sorted(reader.decode(args.decode)))
