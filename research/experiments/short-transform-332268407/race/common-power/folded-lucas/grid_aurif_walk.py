"""Count binary squarings on the signed mask and check the walk at full index size."""
from functools import cache
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_aurif_lcm import N_LOW, T_LOW, box_costs, lcm_bits, survivor_mask
from grid_aurif_tower import M, ROWS, WIDTH, first_columns

YEAR_BYTES = 320_000_000_000*365*86400


def square_counts(starts, masks):
    log5 = arb(5).log()/arb(2).log()

    @cache
    def five_bits(b):
        return int((log5*b).floor().unique_fmpz())

    occupied = masks != 0
    assert np.all(np.any(occupied, axis=1))
    first = starts + occupied.argmax(axis=1)
    last = starts + WIDTH-1 - occupied[:, ::-1].argmax(axis=1)
    # Compare with independent binary powers of (N-1)/10 per selected sign.
    total = 0
    error = arb(0, arb(2)**-80)
    columns = np.arange(WIDTH, dtype=np.int64)
    for b, start, row in zip(ROWS, starts, masks):
        shift = int((log5*(4*M*b+1249) - 1 + error).floor().unique_fmpz())
        total += int(np.bitwise_count(row) @ (4*M*(start + columns)+shift))

    @cache
    def relative_cost(db):
        return sum(five_bits(j*M*db) for j in range(1, 5))

    def visit(low, high):
        if high-low == 1:
            return int(first[low]), 0
        mid = (low+high)//2
        left, lcost = visit(low, mid)
        right, rcost = visit(mid, high)
        # The two children have respective b offsets 0 and mid-low.
        cost = 10*M*abs(left-right) + relative_cost(mid-low)
        return min(left, right), cost+lcost+rcost

    a0, tree = visit(0, len(ROWS))
    b0 = ROWS.start
    seed = 4*(M*a0 + five_bits(M*b0+312))-1+5
    horizontal = 10*M*int((last-first).sum())
    shared = seed+tree+horizontal
    print("Occupied cells, first corner", int(occupied.sum()), a0, b0)
    print("Separate squarings, seed, tree, rows, shared", total, seed, tree, horizontal, shared)
    print("Formal squaring count ratio", total/shared)
    return shared


def batch_bounds(count, shared):
    covers = box_costs()
    lcm_width = lcm_bits(covers, count, N_LOW, roots=1, multiplier=5, keep=3)
    assert lcm_width == 466_979_011_303_067
    # Summing the four binary-power costs along any path gives at
    # least 4 floor(log2 X_leaf) - 1, even ignoring the coefficients.
    path = 4*T_LOW-1
    for name, cost in (("Single batch", shared), ("Arbitrary partitions", path)):
        years = [cost*((bits+7)//8)/YEAR_BYTES for bits in (count*N_LOW, lcm_width)]
        print(name, "years of full-width writes, product and LCM floors", *years)

    width = 8*YEAR_BYTES//path
    print("One-year total bit budget and coprime limit", width, width//N_LOW)
    # For any subset its jth layer weight is at most both the width
    # budget and 5 times the box charge for every cover with < j boxes.
    limit = count
    while True:
        end = limit
        upper = 0
        for boxes, charge in reversed(covers):
            if boxes < end:
                upper += (end-boxes)*min(width, 5*charge)
                end = boxes
        upper += end*width
        next_limit = upper//N_LOW
        if next_limit >= limit:
            break
        limit = next_limit
    assert limit == 296_788
    print("One-year upper limit allowing any shared factors", limit)


def field_check(starts, masks, q):
    """Compare two power formulas on every signed input modulo the small prime q."""
    assert 5 < q < 100_000 and fmpz(q).is_prime()
    # A single table of 3-powers in the small test field.
    powers = np.empty(q-1, dtype=np.int64)
    inverses = np.zeros(q, dtype=np.int64)
    powers[0] = inverses[1] = 1
    for i in range(1, q-1):
        powers[i] = 3*powers[i-1] % q
    for i in range(2, q):
        inverses[i] = -(q//i)*inverses[q%i] % q

    # Work with X/2. H(±X) is evaluated separately below by Horner's rule.
    mod = q-1
    def magnitudes(ring):
        initial = np.array([pow(2, M*a-1, ring)*pow(5, M*b+312, ring) % ring
                            for a, b in zip(starts.tolist(), ROWS)], dtype=np.int64)
        steps = np.array([pow(2, M*i, ring) for i in range(WIDTH)], dtype=np.int64)
        return initial, steps

    starts_e, steps_e = magnitudes(mod)
    starts_n, steps_n = magnitudes(q)
    product = 1
    weighted = 0
    checked = 0
    for lo in range(0, len(masks), 128):
        batch = masks[lo:lo+128]
        row, column = np.nonzero(batch)
        signs = batch[row, column]
        y = starts_e[lo+row]*steps_e[column] % mod
        x = 2*y % mod
        x2 = x*x % mod
        # The four shared axes. Along a row their exponents move by
        # 2^(625*j) per column and their values multiply to the test residue.
        even = powers[3*y*x % mod]*powers[5*y*x % mod*x2 % mod] % q
        odd = powers[y]*powers[5*y*x2 % mod] % q
        w = 2*starts_n[lo+row]*steps_n[column] % q
        term = weight = np.ones(len(y), dtype=np.int64)
        for bit, sign in ((1, 1), (2, -1)):
            enabled = signs & bit != 0
            t = sign*x
            h = (((5*t+5)*t % mod+3)*t+1) % mod
            direct = powers[sign*y*h % mod]
            candidate = even*(odd if sign == 1 else inverses[odd]) % q
            assert np.array_equal(direct, candidate)
            checked += int(enabled.sum())
            r2 = candidate*candidate % q
            phi = (r2*(r2-candidate+1)-candidate+1) % q
            t = sign*w
            n = ((((25*t+25)*t % q+15)*t % q+5)*t+1) % q
            term = term*np.where(enabled, phi, 1) % q
            weight = weight*np.where(enabled, n, 1) % q
        assert np.all(term)
        # The logarithmic derivative at 1, only in this small field.
        weighted = (weighted+int((weight*inverses[term] % q).sum())) % q
        # Four values below q can overflow int64, so use binary reduction.
        while term.size > 1:
            if term.size % 2:
                product = product*int(term[-1]) % q
                term = term[:-1]
            term = term[::2]*term[1::2] % q
        if term.size:
            product = product*int(term[0]) % q
    assert checked == 6_902_298
    print("Auxiliary prime, value, derivative, checked", q, product, product*weighted % q, checked)
    return product, product*weighted % q


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start_time = process_time()
    starts = np.fromiter(first_columns(), dtype=np.int64)
    masks = survivor_mask()
    shared = square_counts(starts, masks)
    batch_bounds(int(np.bitwise_count(masks).sum()), shared)
    assert field_check(starts, masks, 65521) == (65094, 61836)
    assert field_check(starts, masks, 99989) == (1226, 78603)
    print("CPU seconds", process_time()-start_time)
