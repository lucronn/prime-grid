"""Find both fourteen-prime extensions and a pair of shifts on one longer line."""

from math import isqrt

from flint import ctx, fmpz

from prime_thirteen_residues import ORIGINAL, code, from_line, groups, nonsquare, scanner, slots
from prime_thirteen_residues_check import READS, records


def matching_columns(target):
    # Each group and slot fixes every input bit except the sign of the step.
    [(columns, slot)] = [(group, index) for group in groups().values()
                          for index, codes in enumerate(slots(group[0])) if target in codes]
    return columns, slot


def extensions():
    target = code(from_line(*ORIGINAL))
    assert target == 19
    columns, slot = matching_columns(target)
    found = {}
    with scanner() as scan:
        for size in (16384, 32768, 65536):
            count = 0
            for offset in range(0, len(columns), 64):
                # The packed sieve handles 13 terms. Check the extra term first.
                batch = list(scan(size, 1 << slot, columns[offset:offset+64]))
                count += len(batch)
                for a, d in batch:
                    tag = nonsquare(13, a)
                    if tag in found or not fmpz(a + 13*d).is_prime():
                        continue
                    if all(fmpz(a + i*d).is_prime() for i in range(13)) and code(from_line(a, d)) == target:
                        found[tag] = a, d
                        print('Rows, batch, survivors, sign, start, step', size,
                              offset//64 + 1, count, tag, a, d)
                        if len(found) == 2:
                            return found
            print('Completed rows, survivors', size, count)
    raise RuntimeError('Missing witness at the scan limit')


def both_sides():
    # Begin one position before the saved pattern, in the preceding phase.
    columns, slot = matching_columns(408)
    count = 0
    with scanner() as scan:
        for offset in range(0, len(columns), 64):
            batch = list(scan(262144, 1 << slot, columns[offset:offset+64], terms=15))
            count += len(batch)
            for a, d in batch:
                if all(fmpz(a+i*d).is_prime() for i in range(15)) and code(from_line(a+d, d)) == 19:
                    print('Centered witness, batch, survivors', a+d, d, offset//64 + 1, count)
                    return a+d, d
    raise RuntimeError(f'No centered witness in {count} survivors')


def direct(first, step, length):
    primes = [first + i*step for i in range(length)]
    for p in primes:
        assert p > 2 and p % 2 and all(p % f for f in range(3, isqrt(p)+1, 2))
    answers = {}
    for i, p in enumerate(primes):
        for j, q in enumerate(primes):
            if i != j:
                sign = pow(q, p//2, p)
                assert sign in (1, p-1)
                answers[i, j] = int(sign != 1)
    return answers


def check_shifts(original, a, d):
    table = direct(a-d, d, 15)
    assert all(table[i+1, j+1] == bit for (i, j), bit in original.items())
    lines = {c: (start, step) for c, start, step in
             records('prime_thirteen_residues.csv', 'code,first,step')}
    for start, expected in ((0, 408), (1, 19), (2, 293)):
        current = sum(table[i+start, j+start] << k for k, (i, j) in enumerate(READS))
        assert current == expected
        reference = direct(*lines[expected], 13)
        assert all(table[i+start, j+start] == bit for (i, j), bit in reference.items())
        # Keep the names of the twelve common primes, reusing the old
        # endpoint's name for the new prime across the window.
        image = [(i + 1 - start) % 13 for i in range(13)]
        changes = {(i, j) for (i, j), bit in original.items()
                   if reference[image[i], image[j]] != bit}
        assert len(changes) == (0 if start == 1 else 10)
        assert all((12 if start == 0 else 0) in cell for cell in changes)
        print('Start, code, changed cells', a+(start-1)*d, current,
              sorted((i+1, j+1) for i, j in changes))
    print('Outer terms and step', a-d, a+13*d, d)


def main():
    ctx.threads = 1
    original = direct(*ORIGINAL, 13)
    found = extensions()
    tables = []
    for tag in (0, 1):
        first, step = found[tag]
        table = direct(first, step, 14)
        assert pow(13, first//2, first) == (first-1 if tag else 1)
        assert original.items() <= table.items()
        assert table[0, 13] == table[13, 0] == 1 - tag
        tables.append(table)
        print('First, last, endpoint answer', first, first + 13*step, table[0, 13])
    changed = {ij for ij in tables[0] if tables[0][ij] != tables[1][ij]}
    assert changed == {(0, 13), (13, 0)}
    print('Directed answers checked, unchanged', len(tables[0]), len(tables[0])-len(changed))
    check_shifts(original, *both_sides())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable the comparison checks')
    main()
