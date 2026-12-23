"""Exact low-word sharing tests for the two central K transform layers."""

from argparse import ArgumentParser
from itertools import product
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_direct_short import nonsquare
from gfn_discovery_parity_grid import PRIMES
from gfn_half_fold_check import LIMIT, R


FIELDS = PRIMES[:6]
BASES = (2, 32, 512, 8192)
MASK = R - 1
SAMPLES = 64


def smith(rows, bits=32):
    """Valuations of nonzero Smith factors in the binary word ring."""
    mask = (1 << bits)-1
    a = np.asarray(rows, dtype=np.int64) & mask
    powers = []
    while a.size and a.any():
        # Pivot on the least valuation, normalize the odd part, then
        # clear its column. Clearing the pivot row leaves the tail intact.
        low = a & -a
        pivot = int(low[low != 0].min())
        i, j = divmod(int((low == pivot).argmax()), a.shape[1])
        powers.append(pivot.bit_length()-1)
        a[[0, i]] = a[[i, 0]]
        a[:, [0, j]] = a[:, [j, 0]]
        scale = pow(int(a[0, 0])//pivot, -1, 1 << bits)
        row = (a[0, 1:]*scale) & mask
        a = (a[1:, 1:] - (a[1:, :1]//pivot)*row) & mask
    return tuple(powers)


def controls():
    """Compare the pivots with the actual generated subgroups over Z/4."""
    count = 0
    scalars = list(product(range(4), repeat=2))
    for x, y in product(scalars, repeat=2):
        values = {tuple((a*u+b*v) % 4 for u, v in zip(x, y)) for a, b in scalars}
        killed = sum(all(2*c % 4 == 0 for c in row) for row in values)
        pivots = smith([x, y], 2)
        assert killed == 2**len(pivots)
        assert len(values) == prod(4 >> v for v in pivots)
        count += 1
    # A determinant can vanish even though the two vectors do not fit
    # inside one cyclic subgroup. Check all scalar multiples directly.
    cases = 0
    for a, b, c, d in product(range(4), repeat=4):
        if (a*d-b*c) % 2:
            for scale in (1, 2, 3):
                left = (scale*a % 4, scale*b % 4)
                right = (scale*c % 4, scale*d % 4)
                for t in range(4):
                    assert tuple(t*x % 4 for x in left) != right
                    assert tuple(t*x % 4 for x in right) != left
                cases += 1
    print("Small-ring matrices and direction tests", count, cases)


def weights(base, group, q, inverse):
    """Bit-reversed natural child z, followed by the three physical roots."""
    n = 4*base
    root = pow(nonsquare(q), (q-1)//(4*n), q)
    fourth = pow(root, n, q)
    assert fourth*fourth % q == q-1
    width = n.bit_length()-1
    slots = np.arange(base, dtype=np.int64)
    z = np.array([pow(root, 1+2*int(f"{4*j+2*group:0{width}b}"[::-1], 2), q)
                  for j in range(base)], dtype=np.int64)
    iz = z*fourth % q
    parent = z*z % q
    reciprocal = np.array([pow(int(v), -1, q) for v in z])
    if inverse:
        w = parent if group else reciprocal*reciprocal % q
        even, odd = -reciprocal, iz
    else:
        w = np.where(slots & 1, reciprocal*reciprocal % q, parent)
        even, odd = (-reciprocal, fourth*reciprocal % q) if group else (z, iz)

    def centered(x):
        return (x+q//2) % q-q//2

    return z, fourth, tuple(centered(x) for x in (w, even, odd))


def basis(rows):
    """Test each slot separately. Pack 64 evaluations of a source in one word."""
    used = []
    full = np.ones(len(rows[0]), dtype=bool)
    for x in rows:
        bits = np.packbits((x & 1).astype(np.uint8), axis=1, bitorder="little")
        column = bits.view("<u8").ravel()
        for pivot, previous in used:
            column ^= np.where((column & pivot) != 0, previous, np.uint64(0))
        full &= column != 0
        used.append((column & -column, column))
    return full


def matrix(q, roots, inverse, depth=1, group=0):
    """Constant-free map from data and six quotient words to observable words."""
    a, b, c, d, h0, h1, f0, f1, k0, k1 = np.eye(10, dtype=np.int64)[:, None, :]
    w, even, odd = (x[:, None] for x in roots)
    if inverse:
        u, v = a+b, c+d
        left = even*((b-a) if depth else (a-b))-q*h0
        right = odd*(c-d)-q*h1
        if depth != 1:
            u, v = u-q*f0, v-q*f1
        s, t, y, z = u+right, v+left, u-right, left-v
        if depth == 2 and not (group & 1):
            y, z = -y, -z
        p, r = (s-q*f0, t-q*f1) if depth == 1 else (s, t)
        end = (p, r, w*y-q*k0, w*z-q*k1)
    else:
        if depth != 1:
            a, b = a-q*f0, b-q*f1
        left, right = w*c-q*h0, w*d-q*h1
        s, t, y, z = a+left, a-left, b+right, b-right
        p, r = (s-q*f0, t-q*f1) if depth == 1 else (s, t)
        v0, v1 = even*y-q*k0, odd*z-q*k1
        end = (p+v0, p-v0, r+v1, r-v1)
    return np.stack((s, t, y, z, *end), axis=1) & MASK


def replay(q, group, inverse, slots, rng):
    """Check K words, field identity, and affine independence in a batch."""
    z, fourth, roots, start = slots
    n = len(z)
    w, even, odd = (x[:, None] for x in roots)
    lo = 0 if inverse else -(q//2)
    x = rng.integers(lo, lo+q, size=(4, n, SAMPLES), dtype=np.int64)
    x[:, :, :16] = np.array(list(product((lo, lo+q-1), repeat=4))).T[:, None, :]
    x[:, :, 16:21] = np.vstack([np.zeros(4, dtype=np.int64), np.eye(4, dtype=np.int64)]).T[:, None, :]
    # Force a physical half tie on the first rounded product when possible.
    coeff = even if inverse else w
    quotient = (R*coeff+q//2)//q
    tie = LIMIT//(quotient & -quotient)
    valid = (tie < lo+q).ravel()
    x[:, :, 21] = 0
    x[1 if inverse else 2, valid, 21] = tie[valid, 0]

    def high(y, root, rounding):
        t = (R*root+q//2)//q
        return (y*t+rounding) >> 32

    a, b, c, d = x
    if inverse:
        h0, h1 = high(b-a, even, LIMIT), high(c-d, odd, LIMIT)
        u, v = a+b-q, c+d-q
        s = u+odd*(c-d)-q*h1
        t = v+even*(b-a)-q*h0
        y, r = 2*u-s, t-2*v
        f0, f1 = s >> 30, t >> 30
        k0, k1 = high(y, w, 0), high(r, w, 0)
        end = (s-q*f0, t-q*f1, w*y-q*k0, w*r-q*k1)
        # Direct evaluation uses the unmirrored root and a-b.
        inv = np.array([pow(int(i), -1, q) for i in z])[:, None]
        par = z[:, None] if group else inv
        par = par*par % q
        first = inv*(a-b) % q
        second = (fourth*z[:, None] % q)*(c-d) % q
        expected = (a+b+second, c+d+first, par*((a+b-second) % q),
                    par*((first-c-d) % q))
        damaged = s-2*odd*(c-d)
    else:
        h0, h1 = high(c, w, LIMIT), high(d, w, LIMIT)
        s, y = a+c*w-q*h0, b+d*w-q*h1
        t, r = 2*a-s, 2*b-y
        f0, f1 = s >> 30, t >> 30
        k0, k1 = high(y, even, 0), high(r, odd, 0)
        p, v = s-q*f0, t-q*f1
        if group:
            # Normalized order is (negative second, first) for each child.
            m, l = q*k0-even*y, q*k1-odd*r
            end = (-(q-p+m), p+m, -(q-v+l), v+l)
        else:
            m, l = even*y-q*k0, odd*r-q*k1
            end = ((p-q)+m, p-m, (v-q)+l, v-l)
        direct = z[:, None]
        inv = np.array([pow(int(i), -1, q) for i in z])[:, None]
        parent = np.where((start+np.arange(n)[:, None]) & 1, inv, direct)
        parent = parent*parent % q
        child = -inv if group else direct
        other = (-fourth if group else fourth)*child % q
        plus = child*((b+parent*d) % q) % q
        minus = other*((b-parent*d) % q) % q
        expected = (a+parent*c+plus, a+parent*c-plus, a-parent*c+minus, a-parent*c-minus)
        damaged = end[0]-2*even*y
    assert all(np.all((v-ref) % q == 0) for v, ref in zip(end, expected, strict=True))
    assert np.all(np.any((damaged-expected[0]) % q != 0, axis=1))
    uncorrected = (end[0]+q*f0) & MASK
    assert np.all(np.any(uncorrected != (end[0] & MASK), axis=1))
    if valid.any():
        arg = b-a if inverse else c
        assert np.all((arg[valid, 21]*quotient[valid, 0] & MASK) == LIMIT)
    observed = np.stack([s, t, y, r, *end], axis=1)
    assert observed.min() >= -LIMIT and observed.max() < LIMIT
    sources = [a, b, c, d, h0, h1, f0, f1, k0, k1]
    # Differences from the all-zero data sample remove the affine offset.
    schematic = matrix(q, roots, inverse)
    projected = schematic @ np.stack(sources, axis=1)
    residual = (observed-projected) & MASK
    assert np.all(residual == residual[:, :, 16:17])
    full = basis([np.ones_like(a), *sources])
    biased = [np.broadcast_to(col[:, :1], col.shape) for col in sources]
    assert not basis([np.ones_like(a), *biased]).any()
    return full, int(valid.sum()), int(np.abs(observed).max())


def difference_rows(maps):
    return ((maps[1:]-maps[0]) & MASK).reshape(-1, 10)


def study(base, group, inverse, rng):
    witnesses = []
    ties = failures = peak = visits = 0
    parities = set()
    for q in FIELDS:
        z, fourth, roots = weights(base, group, q, inverse)
        assert len(set(map(int, z*z % q))) == base
        maps = matrix(q, roots, inverse)
        if not inverse:
            # With q fixed only the b coefficient can vary on the suffix.
            directions = (maps[:, [4, 6], 1]-maps[0, [4, 6], 1]) & 1
            parity = set(map(tuple, directions.tolist()))
            if len(parity) >= 3:
                parities.add(q)
        checked = np.zeros(base, dtype=bool)
        for start in range(0, base, 256):
            stop = min(start+256, base)
            data = (z[start:stop], fourth, tuple(x[start:stop] for x in roots), start)
            for trial in range(3):
                good, count, largest = replay(q, group, inverse, data, rng)
                visits += (stop-start)*SAMPLES
                ties += count if trial == 0 else 0
                peak = max(peak, largest)
                checked[start:stop] |= good
                if checked[start:stop].all():
                    break
        failures += base-int(checked.sum())
        # The first 32 certified positions of each field suffice for small
        # matrices. Keep the full slot census separate from the rank test.
        witnesses.extend(maps[checked][:32])
    assert failures == 0
    changes = difference_rows(np.array(witnesses))
    whole = smith(changes)
    assert len(whole) == (10 if inverse else 9)
    print("Inverse" if inverse else "Forward", base, group, "rows, ties, peak, Smith",
          visits, ties, peak, whole, end=" ")
    if not inverse:
        prefix = smith(changes.reshape(-1, 8, 10)[:, :4, :].reshape(-1, 10))
        suffix = smith(changes[:, [1, 6, 7, 8, 9]])
        assert prefix == (0, 0, 19, 19) and suffix == (0, 19, 19, 20, 20)
        print("prefix, suffix, parity fields", prefix, suffix, len(parities))
    else:
        print()
    return visits, ties


def recover(samples):
    """Solve for the affine map using odd pivots in each physical sample."""
    matrix_rows = np.ones((*samples.shape[:2], 19), dtype=np.int64)
    matrix_rows[:, :, 1:] = samples
    a = matrix_rows.copy()
    slots = np.arange(len(a))
    for j in range(11):
        pivot = j+(a[:, j:, j] & 1).argmax(axis=1)
        a[slots, j], a[slots, pivot] = a[slots, pivot], a[slots, j]
        odd = a[:, j, j]
        assert np.all(odd & 1)
        scale = np.array([pow(int(x), -1, R) for x in odd])
        row = (a[:, j, :]*scale[:, None]) & MASK
        a -= a[:, :, j:j+1]*row[:, None, :]
        a &= MASK
        a[:, j, :] = row
    result = a[:, :11, 11:]
    assert np.array_equal((matrix_rows[:, :, :11] @ result) & MASK, matrix_rows[:, :, 11:] & MASK)
    return result[:, 1:, :].transpose(0, 2, 1)


def host_samples():
    from gfn_discovery_centered_pair import COMPILER, rounded, sources, variant

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        src = variant(sources(), "skipped")
        for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
            (folder/name).write_text(src[name])
        binary = folder/"quartets"
        run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
            check=True, timeout=60)
        raw = run([binary], stdout=-1, check=True, timeout=60)
    return np.frombuffer(raw.stdout, dtype=np.int32).reshape(-1, 4+18*SAMPLES)


def field_examples(q, tags):
    """Test the diagonal three-variable-product control with a fixed i."""
    w, u, v = (int(x) % q for x in tags)
    i = v*pow(u, -1, q) % q
    assert i*i % q == q-1
    assert w in (u*u % q, pow(u, -2, q))
    a, b, c, d = 91, 81, -423, 75
    # With a free fixed i, compute ub, wc and (uw)d separately.
    x, y, z = u*b, w*c, (u*w % q)*d
    direct = (a+y+u*(b+w*d), a+y-u*(b+w*d), a-y+v*(b-w*d), a-y-v*(b-w*d))
    control = (a+y+x+z, a+y-x-z, a-y+i*(x-z), a-y-i*(x-z))
    assert all((s-t) % q == 0 for s, t in zip(direct, control))
    return (w == u*u % q, i)


def host():
    data = host_samples()
    expected = len(FIELDS)*2*7*sum(min(b,16) for b in BASES)
    assert len(data) == expected
    offset = 0
    evidence = {}
    for q, base, depth in product(FIELDS, BASES, range(3)):
        n = min(base, 16)
        for group in range(1 << depth):
            for inverse in (False, True):
                records = data[offset+int(inverse):offset+2*n:2]
                assert np.all(records[:, 0] == q)
                tags = records[:, 1:4].astype(np.int64)
                w, u, v = tags.T
                if depth == 1:
                    expected_roots = weights(base, group, q, inverse)[2]
                    assert np.array_equal(np.stack(expected_roots, axis=1)[:n], tags)
                samples = records[:, 4:].reshape(n, SAMPLES, 18)
                observed = recover(samples)
                assert np.array_equal(observed, matrix(q, tags.T, inverse, depth, group))
                if inverse:
                    # The two plain/difference basis changes have determinant ±2.
                    assert np.all((tags[1]-tags[0]) % q != 0)
                else:
                    orientations = [field_examples(q, t) for t in tags]
                    if base >= 32:
                        chosen = [j for j, item in enumerate(orientations) if item == orientations[0]]
                        assert len(set(int(u[j]) for j in chosen)) >= 4
                feature = np.stack([w, u, v, w*u, w*v], axis=1)
                batches = evidence.setdefault((base, depth, group, inverse), [])
                batches.append((observed, feature))
            offset += 2*n
    assert offset == len(data)
    print("Host positions and sampled quartets", len(data), len(data)*SAMPLES)
    counts = {}
    exceptions = []
    for key, batches in evidence.items():
        maps, features = zip(*batches)
        all_maps = np.concatenate(maps)
        # At a skipped child in the forward direction only the weighted
        # inputs must be produced. The two plain intermediates may be fused.
        if not key[-1] and key[1] != 1:
            all_maps = all_maps[:, 2:, :]
        pivots = smith(difference_rows(all_maps))
        assert len(pivots) == (10 if key[-1] else 9)
        detail = (key[-1], pivots)
        counts[detail] = counts.get(detail, 0)+1
        if key[-1]:
            continue
        within = np.concatenate([row[1:]-row[0] for row in features])
        rank = len(smith(within, 1))
        if rank != 5:
            exceptions.append(key)
            all_rows = np.concatenate(features)
            full = smith(all_rows-all_rows[0], 19)
            print("Within-field exception, rank and pooled exponents", key, rank, full)
            assert full == (0, 0, 0, 0, 1)
        assert np.all(np.any(within[:, 1:3] & 1, axis=0))
    assert exceptions == [(2, 0, 0, False)]
    assert any((q-FIELDS[0]) % (1 << 20) == 1 << 19 for q in FIELDS)
    for item, count in counts.items():
        print("Schedules, inverse and pivots", count, *item)
    for copies in (1, 2, 4, 8):
        bound = max(k for k in range(100) if 9**copies*4**k < prod(FIELDS))
        print("Copies, binary addition limit", copies, bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--host", action="store_true")
    if cli.parse_args().host:
        host()
    else:
        controls()
        rng = np.random.default_rng(20261222872)
        results = [study(b, g, inv, rng) for b, g, inv in product(BASES, range(2), (False, True))]
        print("Total rows, physical ties", *map(sum, zip(*results)))
