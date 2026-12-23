"""Align every survivor of the revised 62-row grid with one four-square series."""
from hashlib import sha256
from math import gcd, isqrt

from flint import ctx, fmpz, fmpz_mat
import numpy as np

from grid_radial_common import scales, WHEEL
from grid_radial_screen import choose_rows
from grid_radial_theta import ODD, PERIOD, row_seeds
from grid_radial_walk import saved_step
from grid_radial_walk_extend import PACKED
from grid_radial_eisenstein import MASK_DIGEST


FACTORS = [(int(p), int(e)) for p, e in fmpz(ODD).factor()]


def constants():
    """CRT of the lexicographically first local pair at each prime power."""
    u = v = 0
    for p, e in FACTORS:
        m = p**e
        x, y = next((x, y) for x in range(m) for y in range(m)
                    if (x*x+y*y+1) % m == 0)
        part = ODD//m
        flag = part*pow(part, -1, m)
        u += x*flag
        v += y*flag
    u %= ODD
    v %= ODD
    assert (u*u+v*v+1) % ODD == 0
    print("Odd wheel and fixed pair", ODD, u, v)
    return u, v


def check_lattices(u, v):
    """Verify exact changes of basis at the full wheel and complementary divisors."""
    records = {1, ODD}
    for p, e in FACTORS:
        for j in range(1, e+1):
            records.update((p**j, ODD//p**j))
    identity = fmpz_mat([[int(i == j) for j in range(4)] for i in range(4)])
    for d in records:
        lattice = fmpz_mat([[d, 0, 0, 0], [0, d, 0, 0],
                            [u % d, (-v) % d, 1, 0], [v % d, u % d, 0, 1]])
        reduced, change = lattice.lll(transform=True)
        assert abs(change.det()) == 1 and change*lattice == reduced
        assert reduced*reduced.transpose() == d*identity
    print("Verified orthogonal bases", len(records))


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


def literal(u, v):
    """Enumerate signed ordered tuples for small arguments of the actual fixed mask."""
    multipliers = [1, 2, 4, 8, 16, 32, 64, 6, 12, 18, 28, 45, 63]
    for p, e in FACTORS:
        multipliers.extend(p**j for j in range(1, e+1))
    examples = [(m, 101) for m in multipliers]+[(1, 71*83), (5, 109), (9, 157)]
    limit = max(b*n for b, n in examples)
    pairs = [[] for _ in range(limit+1)]
    for x in range(-isqrt(limit), isqrt(limit)+1):
        edge = isqrt(limit-x*x)
        for y in range(-edge, edge+1):
            pairs[x*x+y*y].append((x, y))
    total = matched = 0
    for b, n in examples:
        m = b*n
        d = gcd(m, ODD)
        assert n % 8 == 5 and gcd(n, ODD) == 1 and d == b//(b & -b)
        raw = filtered = 0
        for t in range(m+1):
            left, right = pairs[m-t], pairs[t]
            if not left or not right:
                continue
            raw += len(left)*len(right)
            for z, w in right:
                c = (u*z+v*w) % d
                h = (-v*z+u*w) % d
                for x, y in left:
                    filtered += (x % d == c and y % d == h)
        sigma = sum(divisors(n))
        factor = 3 if b % 2 == 0 else 1
        odd_sigma = sum(divisors(d))
        assert filtered == 8*factor*sigma and raw == filtered*odd_sigma
        bit = 4+(odd_sigma & -odd_sigma).bit_length()-1
        parity = len(divisors(n))//2 % 2
        assert (filtered >> 4) & 1 == (raw >> bit) & 1 == parity
        total += raw
        matched += filtered
    print("Examples, tuples, retained tuples", len(examples), total, matched)


def screen(values, words):
    """Check coprimality and tabulate the required unfiltered bit at each survivor."""
    rows = choose_rows()
    bits = np.array([1 << j for j in range(len(rows))], dtype=np.uint64)
    shifts = np.zeros(len(values), dtype=np.uint8)
    for p, e in FACTORS:
        # At p dividing a the new residue is a unit by the checked row seed.
        # The old residue there is one, so the old test covers all other cases.
        before = np.array([int(x % p) for x in rows])
        invalid = (1+np.arange(p)[:, None]*before) % p == 0
        conflict = invalid.astype(np.uint64) @ bits
        assert not (words & conflict[values % p]).any()
        exponent = np.zeros(len(values), dtype=np.uint8)
        for j in range(1, e+1):
            exponent += (values % (p**j) != 0)
        table = []
        for j in range(e+1):
            sigma = (p**(j+1)-1)//(p-1)
            table.append((sigma & -sigma).bit_length()-1)
        shifts += np.array(table, dtype=np.uint8)[exponent]
    histogram = np.bincount(4+shifts, weights=np.bitwise_count(words)).astype(np.int64)
    assert int(histogram.sum()) == 9_975_704
    assert np.flatnonzero(histogram).tolist() == list(range(14, 41))
    print("Survivor counts at bits 14 through 40", histogram[14:].tolist())


def spacing(q, seeds, values, words):
    """Bound all surviving row spans using the leading 192 bits of q and P."""
    drop_q = q.bit_length()-192
    drop_p = PERIOD.bit_length()-192
    top_q = int(q >> drop_q)
    top_p = int(PERIOD >> drop_p)
    lower = 8*WHEEL*top_q*top_p
    upper = 8*WHEEL*(top_q+1)*(top_p+1)
    drop = drop_q+drop_p
    assert lower.bit_length()+drop == upper.bit_length()+drop == 111_230_177
    smallest = min(z for _, z in seeds)
    gap = (lower*(smallest-2)).bit_length()+drop-1
    assert gap == 111_230_235
    widths = []
    for i, (_, z) in enumerate(seeds):
        hits = np.flatnonzero(words & (1 << i))
        span = int(values[hits[-1]]-values[hits[0]])
        low = (lower*(z*span-2)).bit_length()+drop
        high = (upper*(z*span+1)).bit_length()+drop
        assert low == high
        widths.append(low)
    print("Smallest displacement and minimum gap exponent", smallest, gap)
    print("Row span bit counts, minimum and maximum", min(widths), max(widths))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    u, v = constants()
    check_lattices(u, v)
    literal(u, v)
    q = saved_step()
    seeds = row_seeds(q)
    values = np.array(scales(), dtype=np.uint64)
    data = PACKED.read_bytes()
    assert sha256(data).hexdigest() == MASK_DIGEST
    words = np.frombuffer(data, dtype="<u8")
    assert len(values) == len(words)
    screen(values, words)
    spacing(q, seeds, values, words)
