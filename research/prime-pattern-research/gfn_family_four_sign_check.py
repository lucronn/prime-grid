"""Signed low-product representatives and a local obstruction for cross_inverse."""

from random import Random

from gfn_discovery_rotated_carry import FIXED, VARIABLE
from gfn_half_fold_check import K, LIMIT, R, encode, signed
from gfn_skip_compact_sets import dictionary, labels


BASE = 32
MASK = R-1


def row(bank, start, inverse):
    """Match the current joint table, including the depth-zero orientation."""
    slots = labels(BASE, start, inverse)
    if not inverse:
        # make_roots uses j&2 throughout. The older compact table also
        # flipped this slot for starts in the upper half of Base 32.
        slots[1] = -(2*BASE-1-start) if start & 2 else BASE+start
    return [bank[slot] for slot in slots]


def fold(x, q):
    x = signed(x)
    return signed(x-(x >> 30)*q)


def arguments(q, t, rng):
    yield from (-LIMIT, -LIMIT+1, -q, -K, -1, 0, 1, K, q, LIMIT-1)
    # After removing the power of two, the remaining factor is odd.
    # These centers therefore force the half and zero low-word cases.
    unit = t & -t
    for center in (LIMIT//unit, R//unit):
        for sign in (-1, 1):
            for delta in (-1, 0, 1):
                yield signed(sign*center+delta)
    for _ in range(16):
        yield rng.randrange(-LIMIT, LIMIT)


def products(q, roots, rng):
    samples = ties = integral = 0
    nq = -q & MASK
    for w, t in sorted(roots):
        assert (w, t) == encode(w, q) and t
        for x in arguments(q, t, rng):
            product = x*t
            assert -(1 << 63) <= product+LIMIT < 1 << 63
            floor = signed(x*w-q*(product//R))
            rounded = signed(x*w-q*((product+LIMIT)//R))

            # mad.lo sees only the low word. The rounded high word is
            # extracted from the exact signed wide multiply-add.
            low = (x & MASK)*(w & MASK) & MASK
            high = (product >> 32) & MASK
            nearest = ((product+LIMIT) % (R*R)) >> 32
            y = signed(low+high*nq)
            assert y == floor and signed(low+nearest*nq) == rounded

            # Preserve the original reversed corrected split word for word.
            plain = fold(x, q)
            z = signed(q*(product//R)-x*w)
            before = signed(plain+z), signed(q-plain+z)
            after = signed(plain-y), signed(q-plain-y)
            assert before == after
            samples += 1

            # Negating INT_MIN would itself be unrepresentable in int32.
            if x != -LIMIT and product % R == LIMIT:
                wrong = signed(-x*w-q*((-product+LIMIT)//R))
                assert wrong != signed(-rounded)
                ties += 1
            if x != -LIMIT and product % R == 0:
                wrong = signed(-x*w-q*((-product)//R))
                assert wrong != signed(q-floor)
                integral += 1
    return samples, ties, integral


def obstruction(q, inverse_rows):
    """Local input witnesses for fixed shifts preserving the weighted argument."""
    witnesses = controls = peak = 0
    for roots in inverse_rows:
        for slot in (9, 13):
            # The first pair sums to -1. Its swapped sibling (group 1
            # or 5) can supply either 0 or 1 through its floor product.
            w, t = roots[slot]
            error = R*w-q*t
            delta = pow(w, -1, q)
            if error > 0:
                delta -= q
            # delta*w = 1 mod q and 0 < 1-delta*error/R < q, so
            # floor(delta*t/R) = (delta*w-1)/q exactly.
            assert abs(delta) < q and 0 < R-delta*error < q*R
            sums = []
            for difference in (0, delta):
                x = difference//2
                y = x-difference
                peak = max(peak, abs(x), abs(y))
                assert max(abs(x), abs(y)) < K
                a = fold(-1, q)
                b = (x-y)*w-q*(((x-y)*t)//R)
                # The other two pairs are zero, so add_weighted adds zero.
                sums.append(a+b-q)
                witnesses += 1
            assert sums == [-1, 0]

            # Keeping a-b fixes the two input translations to the same A
            # modulo R. Dropping -q shifts both sums by f=q-2A, always
            # odd. No odd f crosses a K boundary from f-1 to f, even at
            # signed wrap. Thus the fold jump changes from 1-q to 1.
            # A constant output offset cannot repair both representatives.
            before = [fold(s, q) for s in sums]
            assert before[1]-before[0] == 1-q
            for shift in (0, q//2, (q+1)//2, q, -100_000_000, 1_234_567_890):
                f = signed(q-2*shift)
                after = [fold(s+f, q) for s in sums]
                assert f & 1 and signed(after[1]-after[0]) == 1
                controls += 1
    return witnesses, controls, peak


def main():
    rng = Random(733215)
    samples = ties = integral = witnesses = controls = peak = 0
    fields = VARIABLE+FIXED
    assert len(set(fields)) == len(fields) == 11
    for q in fields:
        bank = dictionary(q)
        forward = [row(bank, i, False) for i in range(BASE)]
        inverse = [row(bank, i, True) for i in range(BASE)]
        roots = {root for values in forward+inverse for root in values[1:]}
        assert len(roots) == 432
        roots.update((encode(1, q), encode(-1, q)))
        count, halves, zeros = products(q, roots, rng)
        assert halves and zeros
        samples += count
        ties += halves
        integral += zeros
        cases, offsets, maximum = obstruction(q, inverse)
        witnesses += cases
        controls += offsets
        peak = max(peak, maximum)
    print("Samples, matching words, damaged half and integral cases",
          samples, 4*samples, ties, integral)
    print("Inverse witnesses, offset controls, largest input", witnesses, controls, peak)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the signed representative checks")
    main()
