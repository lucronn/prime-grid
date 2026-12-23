"""Rebuild the reduced-power panels, using whole-number sieves and Pocklington."""

from argparse import ArgumentParser
from hashlib import sha256
from math import comb, prod
from time import process_time

from flint import fmpz
from gmpy2 import gcd, mpz, powmod
import numpy as np

from gfn_discovery_parity_grid import SIZE, VARIABLE, axis, select


# SHA-256 over sorted little-endian uint32 IDs, captured before the label pass.
SCREENS = {
    (2, "raw"): "70365bc7d90f7659135d9bb6490b0434283d8fa11bf8500be00253f954dc7954",
    (2, 11): "c8c1bb6a6836752dc418073f6e74d8e73ec00d79e8e4421a16c2554cb7c61bcb",
    (2, 12): "7c2a20927491ede9b4ce191c1c91d715addf811a8185e0096e56e55262cef461",
    (2, 14): "2c8e2cd847109cb7a2fa61370d8ce349b591df1753f02f3e36d797c5938c618a",
    (4, "raw"): "9df577144fa0a9473468147491643ae507b9ec61eb55d7d07ec1d25a4c678415",
    (4, 11): "29436b69b1436401af5073083206321b3d3091faf51f209bb897c24ec825ed34",
    (4, 12): "c62ecdb5bc53fa30a98227a21aa25d9fe1252f6d3a0684844f46d7e8e2589d3e",
    (4, 14): "e0dfac670402d57dc903d500f6d970bd81be23c5d791826c1e450faddaba37b8",
}


def split(columns, rows):
    """Insert each pair into each sorted triple by counting smaller elements."""
    count = comb(len(VARIABLE), 5)
    random = np.random.Generator(np.random.PCG64(202612220421))
    tags = random.integers(0, 16, count, dtype=np.uint8)
    choose = np.array([[comb(v, k) for k in range(6)] for v in range(len(VARIABLE))],
                      dtype=np.int32)
    triples = np.asarray([group for _, group in columns], dtype=np.int32)
    assert np.all(np.diff(triples, axis=1) > 0)
    selected = {2: [], 4: []}
    total = 0
    for i, row in enumerate(rows):
        bits = np.frombuffer(row.unique.to_bytes((SIZE+7)//8, "little"), dtype=np.uint8)
        indexes = np.flatnonzero(np.unpackbits(bits, bitorder="little")).astype(np.int32)
        total += len(indexes)
        a, b = row.pair
        values = triples[indexes]
        assert a < b and not ((values == a) | (values == b)).any()
        ranks = choose[a, 1+(values < a).sum(axis=1)] + choose[b, 2+(values < b).sum(axis=1)]
        for j, col in enumerate(values.T, 1):
            ranks += choose[col, j+(a < col)+(b < col)]
        assignment = tags[ranks]
        selected[2].append(i*SIZE+indexes[assignment < 2])
        selected[4].append(i*SIZE+indexes[assignment == 2])
    assert total == 5_801_814
    return {power: np.concatenate(parts) for power, parts in selected.items()}


def report(power, stage, cells):
    assert np.all(cells[1:] > cells[:-1])
    checksum = sha256(cells.astype("<u4", copy=False)).hexdigest()
    if stage != "primes":
        assert checksum == SCREENS[power, stage]
    print(power, stage, len(cells), checksum, flush=True)


def screen(columns, rows, power, cells):
    """Take a GCD with the product of all eligible primes in each new band."""
    report(power, "raw", cells)
    start = 2
    for bits in (11, 12, 14):
        # A prime divisor gives the base exact multiplicative order 2*power.
        moduli = (q for q in range(start, 1 << bits)
                  if q % (2*power) == 1 and fmpz(q).is_prime())
        product = mpz(prod(moduli))
        live = np.empty(len(cells), dtype=bool)
        for pos, cell in enumerate(cells.tolist()):
            i, j = divmod(cell, SIZE)
            base = rows[i].key*columns[j][0]
            live[pos] = gcd(base**power+1, product) == 1
        cells = cells[live]
        report(power, bits, cells)
        start = 1 << bits
    return cells


def prove(base, power, factors):
    """Check Euler at two, then the three prime powers from the column."""
    m = mpz(base)**power
    n = m+1
    # Euler's criterion for 2 requires a negative sign exactly at 5 modulo 8.
    if powmod(2, m//2, n) != (m if n % 8 == 5 else 1):
        return False
    column = prod(factors)
    assert base % column == 0 and column**(2*power) > n
    needed = set(factors)
    for witness in range(3, 65):
        root = powmod(witness, m//column, n)
        if powmod(root, column, n) != 1:
            return False
        needed = {q for q in needed if gcd(powmod(root, column//q, n)-1, n) != 1}
        if not needed:
            return True
    raise ArithmeticError(f"Unresolved reduced candidate for {base} to power {power}")


def check(columns, rows, power, cells):
    positives = []
    for cell in cells.tolist():
        i, j = divmod(cell, SIZE)
        key, triple = columns[j]
        if prove(rows[i].key*key, power, [VARIABLE[k] for k in triple]):
            positives.append(cell)
    report(power, "primes", np.asarray(positives, dtype="<u4"))


def main():
    if not __debug__:
        raise RuntimeError("Enable geometry and proof assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--labels", action="store_true")
    args = cli.parse_args()
    start = process_time()
    columns = axis()
    rows = select(columns)
    assert len(set(VARIABLE)) == 58 and all(fmpz(p).is_prime() for p in VARIABLE)
    for key, triple in columns:
        assert key == prod(VARIABLE[k] for k in triple) > (1 << 14)
    for row in rows:
        assert row.key == row.d*prod(VARIABLE[k] for k in row.pair) and row.key % 2 == 0
    panels = split(columns, rows)
    survivors = {p: screen(columns, rows, p, ids) for p, ids in panels.items()}
    print("Preparation CPU seconds", round(process_time()-start, 4), flush=True)
    if args.labels:
        for power, cells in survivors.items():
            start = process_time()
            check(columns, rows, power, cells)
            print("Labeling CPU seconds", power, round(process_time()-start, 4))


if __name__ == "__main__":
    main()
