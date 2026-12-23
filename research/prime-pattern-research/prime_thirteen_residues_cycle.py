"""Identify the exact criterion for reconstruction from either end of a prime line."""
from collections import Counter
from itertools import product
from math import isqrt

from flint import fmpz

from prime_thirteen_residues import ORIGINAL, code, from_line, grid, groups, scanner
from prime_thirteen_residues_check import READS, read_bits, square_table
from prime_thirteen_residues_rows_check import tables_from_powers, triples


def criterion(params):
    _, t, _, _, two, three, five, seven, eleven = params
    return t == five == 1 and seven == two and three == eleven != two


def four_tests(start, step):
    # Euler's criterion, applied only when the start is already known prime.
    squares = [n for n in (5, 6, 14, 22) if pow(n, start//2, start) == 1]
    return step % 4 == 2 and squares == [14]


def shift(params):
    a, t, b, c, two, three, five, seven, eleven = params
    return (a ^ t, t, b ^ t, c ^ (t & (a ^ 1)), two ^ b,
            three ^ t, five, seven ^ t, eleven ^ t)


def cycle(params):
    word = ''
    current = params
    for _ in range(4):
        word += str(int(criterion(current)))
        current = shift(current)
    assert current == params
    return word


def check():
    tables, original = tables_from_powers()
    passing = triples(tables, original)
    counts = Counter()
    for params in product((0, 1), repeat=9):
        assert (code(params) in passing) == criterion(params)
        counts[cycle(params)] += 1
    assert counts == {'0000': 480, '0011': 8, '0110': 8, '1001': 8, '1100': 8}
    print('Four phases over 512 tables', counts)
    windows = set(grid())
    hits = []
    for a, d in sorted(windows):
        params = from_line(a, d)
        assert (code(params) in passing) == four_tests(a, d)
        if (a+d, d) in windows:
            assert shift(params) == from_line(a+d, d)
        if (a+3*d, d) in windows:
            assert cycle(params) == '0000'
        if four_tests(a, d):
            hits.append((a, d))
    assert len(hits) == 16 and ORIGINAL in hits
    print('Both endpoints in grid', hits)
    return passing


def verify(a, d, passing):
    primes = [a+i*d for i in range(16)]
    for n in primes:
        assert n % 2 and all(n % p for p in range(3, isqrt(n)+1, 2))
    print('Sixteen by trial division', primes)
    params = from_line(a, d)
    predicted = cycle(params)
    assert predicted != '0000'
    for i in range(4):
        first = a+i*d
        current = read_bits(square_table(first, d), READS)
        assert current == code(params)
        assert (current in passing) == four_tests(first, d) == bool(int(predicted[i]))
        terms = primes[i:i+13]
        for anchors in ((0, 1, 2), (10, 11, 12)):
            labels = {}
            for j in range(13):
                if j in anchors:
                    continue
                label = tuple(pow(terms[y], terms[x]//2, terms[x]) == 1
                              for k in anchors for x, y in ((j,k), (k,j)))
                labels.setdefault(label, []).append(i+j+1)
            repeats = [group for group in labels.values() if len(group) > 1]
            print('Anchors, repeated positions in the run', anchors, repeats)
            assert (not repeats) == (current in passing)
        print('Window, first, last, code, recovery from either end',
              i+1, first, first+12*d, current, current in passing)
        params = shift(params)
    print('Neighbors, primality', [(n, bool(n > 1 and fmpz(n).is_prime()))
                                  for n in (a-d, a+16*d)])


def witness():
    # Use odd steps at every row residue. The two relevant odd-sign groups
    # are invariant as a pair under a one-row shift.
    eligible = [group for (three, five, seven, eleven), group in groups().items()
                if five and three == eleven != seven]
    assert len(eligible) == 2
    with scanner() as scan:
        for size in (16384, 32768, 65536):
            batches = survivors = 0
            for offset in range(0, 5760, 64):
                for group in eligible:
                    batches += 1
                    batch = list(scan(size, 0xAAAA, group[offset:offset+64], terms=16))
                    survivors += len(batch)
                    for a, d in batch:
                        if all(fmpz(a+i*d).is_prime() for i in range(16)):
                            print('Rows, batches, survivors, start, step', size, batches, survivors, a, d)
                            return a, d
            print('No witness at rows, batches, survivors', size, batches, survivors)
    return None


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable checks')
    passing = check()
    result = witness()
    if result:
        verify(*result, passing)
