"""Construct squarefree products of known composites spanning every projected input."""

from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne import FIELD, MODULUS, word
from principal_mersenne_sieve import powers_field, solve

# At a split field, the earlier low digits of each block's log have already vanished.
# Coordinates are (modulus, earlier digit product, number of new digits' values).
LAYERS = [
    [(4, 1, 2), (5, 1, 4), (23, 1, 22), (89, 1, 88)],
    [(59, 1, 58), (1103, 1, 1102)],
    [(8191, 1, 8190)],
    [(73, 1, 72), (127, 1, 126)],
    [(2298041, 1, 2920)],
    [(2298041, 2920, 787), (31, 1, 30)],
    [(FIELD, 1, 4096)],
    [(FIELD, 4096, 4096)],
    [(FIELD, 4096**2, 45)],
]


def logarithms(q):
    """A tiny table indexed by exponent modulo the order of two."""
    period = next(r for r in range(1, 74) if pow(2, r, q) == 1)
    primes = [int(p) for p, _ in fmpz(q-1).factor()]
    generator = next(g for g in range(2, q)
                     if all(pow(g, (q-1)//p, q) != 1 for p in primes))
    step = 1+isqrt(q-1)
    baby = {pow(generator, j, q): j for j in range(step)}
    stride = pow(generator, -step, q)
    result = np.zeros(period, dtype=np.int64)
    for r in range(period):
        if gcd(r, period) > 1:
            continue
        original = target = (pow(2, r, q)-1) % q
        for j in range(step+1):
            if target in baby:
                value = step*j+baby[target]
                assert pow(generator, value, q) == original
                result[r] = value
                break
            target = target*stride % q
        else:
            raise ArithmeticError("Discrete log missing")
    return result


def field_logs(values):
    """Logs to base 11 in the prime field of order 45*2^24+1."""
    q, g = FIELD, 11
    radix = 4096
    assert all(pow(g, (q-1)//p, q) != 1 for p in (2, 3, 5))
    generator = pow(g, (q-1)//radix, q)
    table = {pow(generator, j, q): j for j in range(radix)}
    last = {pow(g, j*radix**2, q): j for j in range(45)}
    out = []
    for original in values:
        target = int(original)
        low = table[pow(target, 45*radix, q)]
        target = target*pow(g, -low, q) % q
        mid = table[pow(target, 45, q)]
        target = target*pow(g, -radix*mid, q) % q
        value = low+radix*mid+radix**2*last[target]
        assert pow(g, value, q) == original
        out.append(value)
    return np.array(out, dtype=np.int64)


def first_field_column(blocks):
    q = FIELD
    terms = powers_field(blocks)
    # A paired block means the quotient of its left and right predecessors.
    # Accumulate both sides without separately inverting every entry.
    numerator = terms
    denominator = np.ones_like(terms)
    while numerator.shape[1] > 1:
        n = numerator[:, ::2]*denominator[:, 1::2] % q
        d = denominator[:, ::2]*numerator[:, 1::2] % q
        numerator, denominator = n, d
    ratios = [int(a)*pow(int(b), -1, q) % q
              for a, b in zip(numerator[:, 0], denominator[:, 0])]
    return field_logs(ratios)


def coordinate(blocks, q):
    if q == 4:
        assert blocks.shape[1] == 1
        return np.ones(len(blocks), dtype=np.int64)
    table = logarithms(q)
    values = table[blocks % len(table)]
    while values.shape[1] > 1:
        values = values[:, ::2]-values[:, 1::2]
    return values[:, 0] % (q-1)


def spanning_prefix(columns, shape):
    possible = np.zeros(shape, dtype=bool)
    choices = np.zeros(shape, dtype=np.uint64)
    zero = (0,)*len(shape)
    possible[zero] = True
    for count, vector in enumerate(zip(*columns), 1):
        assert count <= 63
        axes = tuple(range(len(shape)))
        new = np.roll(possible, vector, axis=axes) & ~possible
        choices[new] = np.roll(choices, vector, axis=axes)[new] | (1 << (count-1))
        possible |= new
        if possible.all():
            return count, choices
    raise ArithmeticError("Not enough blocks to span the layer")


def span(exponents):
    start = process_time()
    blocks = np.array(exponents, dtype=np.uint32).reshape(-1, 1)
    assert np.all(blocks[1:] > blocks[:-1])
    np.random.default_rng(14729).shuffle(blocks)
    retained, group_size = 0, 1
    field = None
    rules = []
    for layer in LAYERS:
        shape = tuple(width for _, _, width in layer)
        columns = []
        for q, prior, width in layer:
            if q == FIELD:
                if field is None:
                    field = first_field_column(blocks)
                values = field
            else:
                values = coordinate(blocks, q)
            assert np.all(values % prior == 0)
            columns.append(values//prior % width)
        count, choices = spanning_prefix(columns, shape)
        print("Width, available, prefix, covered", blocks.shape[1], len(blocks), count,
              prod(shape), flush=True)
        check_layer(blocks[:count], layer, choices)
        rules.append((blocks[:count].copy(), layer, choices))
        retained += count*blocks.shape[1]
        group_size *= prod(shape)
        if layer == LAYERS[-1]:
            break
        keys = np.ravel_multi_index(columns, shape)[count:]
        order = np.argsort(keys, kind="stable")
        sorted_keys = keys[order]
        idx = np.arange(len(keys))
        first = np.maximum.accumulate(np.where(np.diff(sorted_keys, prepend=-1), idx, 0))
        right = idx[(idx-first) % 2 == 1]
        pairs = count+np.column_stack((order[right-1], order[right]))
        assert np.all(sorted_keys[right-1] == sorted_keys[right])
        blocks = blocks[pairs].reshape(len(pairs), -1)
        if field is not None:
            field = (field[pairs[:, 0]]-field[pairs[:, 1]]) % (FIELD-1)
    print("Reserved labels, group size, CPU s", retained, group_size,
          round(process_time()-start, 4))
    assert group_size == fmpz(MODULUS).euler_phi()
    assert len(np.unique(np.concatenate([rows.ravel() for rows, _, _ in rules]))) == retained
    return rules


def parts(row):
    positive, negative = [], []
    for i, exponent in enumerate(row):
        side = negative if i.bit_count() % 2 else positive
        side.append(int(exponent))
    return positive, negative


def product(exponents):
    result = 1
    for p in exponents:
        result = result*(pow(2, int(p), MODULUS)-1) % MODULUS
    return result


def size(q):
    return 2 if q == 4 else q-1


def projection(layer):
    """Read one quotient group directly from full residues."""
    tables = []
    for q, prior, width in layer:
        if q == 4:
            generator = 3
        elif q == FIELD:
            generator = 11
        else:
            primes = [int(p) for p, _ in fmpz(q-1).factor()]
            generator = next(g for g in range(2, q)
                             if all(pow(g, (q-1)//p, q) != 1 for p in primes))
        base = pow(generator, size(q)//width, q)
        table = {pow(base, i, q): i for i in range(width)}
        assert len(table) == width
        tables.append((q, size(q)//(prior*width), table))

    def read(value):
        return tuple(table[pow(value, e, q)] for q, e, table in tables)

    return read


def check_layer(rows, layer, choices):
    """Check each subset table entry via direct products against the full modulus."""
    read = projection(layer)
    totals = [np.zeros(choices.shape, dtype=np.int64) for _ in layer]
    for i, row in enumerate(rows):
        plus, minus = parts(row)
        ratio = product(plus)*pow(product(minus), -1, MODULUS) % MODULUS
        for earlier in LAYERS:
            if earlier == layer:
                break
            for q, prior, width in earlier:
                assert pow(ratio, size(q)//(prior*width), q) == 1
        active = ((choices >> i) & 1).astype(np.int64)
        for accum, residue in zip(totals, read(ratio)):
            accum += active*residue
    for j, grid in enumerate(np.indices(choices.shape)):
        assert np.array_equal(grid, totals[j] % choices.shape[j])


def realize(rules, target):
    """Select a squarefree product of the real composite labels giving target."""
    remaining = []
    for rows, _, _ in rules:
        for row in rows:
            remaining.extend(parts(row)[1])
    error = target*pow(product(remaining), -1, MODULUS) % MODULUS
    selected = []
    for rows, layer, choices in rules:
        mask = int(choices[projection(layer)(error)])
        for i, row in enumerate(rows):
            plus, minus = parts(row)
            if mask & (1 << i):
                selected.extend(plus)
                error = error*product(minus)*pow(product(plus), -1, MODULUS) % MODULUS
            else:
                selected.extend(minus)
    assert error == 1 and len(set(selected)) == len(selected)
    assert product(selected) == target
    return sorted(selected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    factored, projected = solve()
    rules = span(factored)
    for target in (1, MODULUS-1, word((107, 127)), projected, pow(projected, -1, MODULUS)):
        selected = realize(rules, target)
        assert np.all(np.isin(selected, factored))
        print("Target, number used", target, len(selected))
