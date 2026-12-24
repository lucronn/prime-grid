"""Exact folded-check bounds for repeated strips of signed half-lift errors."""

from itertools import product
from random import Random

from gfn_discovery_lift_folded import fold, sibling_root
from gfn_discovery_lift_quarters import N, TARGETS, coefficients
from gfn_discovery_parity_check import center


SEED = 20261223641
LIMIT = 600_000


def sums(weights, alphabet):
    """Enumerate in increasing mixed-radix order, low digit first."""
    if not weights:
        yield 0
        return
    offsets = [digit*weights[0] for digit in alphabet]
    for tail in sums(weights[1:], alphabet):
        for add in offsets:
            yield tail+add


def decode(code, alphabet, length):
    values = []
    for _ in range(length):
        code, digit = divmod(code, len(alphabet))
        values.append(alphabet[digit])
    assert not code
    return values


def relation(q, t, positions, alphabet):
    """Find a nonzero modular relation, or exhaust the two halves."""
    middle = len(positions)//2
    weights = [pow(t, j, q) for j in positions[:middle]]
    other = [pow(t, j, q) for j in positions[middle:]]
    count = len(alphabet)**middle
    assert count <= LIMIT and len(other) == middle
    assert alphabet[0] < 0 and list(alphabet) == [-x for x in reversed(alphabet)]
    # Negating a complete relation lets us keep one sign per first half.
    # A zero first half is included if the alphabet has a zero symbol.
    left = {}
    for code, total in enumerate(sums(weights, alphabet)):
        if code < count//2:
            continue
        if count % 2 and code != count//2 and total % q == 0:
            return decode(code, alphabet, middle)+[0]*middle
        left[total % q] = code
    for code, total in enumerate(sums(other, alphabet)):
        if count % 2 and code == count//2:
            continue
        match = left.get((-total) % q)
        if match is not None:
            return decode(match, alphabet, middle)+decode(code, alphabet, middle)
    return None


def small_checks():
    cases = 0
    for q in (5, 17, 97):
        for t in (1, 2, 3, 4):
            for positions in ((0, 1, 2, 3), (0, 4, 5, 6), (0, 1, 3, 4, 6, 7)):
                for alphabet in ((-1, 1), (-1, 0, 1), range(-2, 3)):
                    def valid(row):
                        return any(row) and sum(x*t**j for x, j in zip(row, positions, strict=True)) % q == 0

                    rows = product(alphabet, repeat=len(positions))
                    brute = any(valid(row) for row in rows)
                    hit = relation(q, t, positions, alphabet)
                    assert bool(hit) == brute and (not hit or valid(hit))
                    cases += 1
    print("Direct controls", cases)


def subset_collision(q, t, positions, rng):
    """A pair of distinct binary masks yields a ternary relation."""
    assert len(positions) == 32
    tables = []
    for i in range(0, len(positions), 8):
        weights = [pow(t, j, q) for j in positions[i:i+8]]
        tables.append(list(sums(weights, (0, 1))))
    seen = {}
    for attempt in range(1, 250_001):
        mask = rng.getrandbits(32)
        key = sum(table[(mask >> (8*i)) & 255] for i, table in enumerate(tables)) % q
        previous = seen.get(key)
        if previous is not None and previous != mask:
            return attempt, [((mask >> j) & 1)-((previous >> j) & 1) for j in range(32)]
        seen[key] = mask
    raise AssertionError("no sampled collision")


def support(w, repeats, neighbors=1):
    assert w % repeats == 0 and neighbors <= w//repeats
    return [i*(w//repeats)+j for i in range(repeats) for j in range(neighbors)]


def verify(q, t, w, positions, witness):
    """Check the witness with independent arithmetic and the original fold."""
    assert any(witness) and len(positions) == len(witness)
    length = N//w
    powers = [center(pow(t, j, q), q) for j in range(w)]
    word = dict(zip(positions, witness, strict=True))
    residue = 0
    for j in reversed(range(w)):
        residue = (residue*t+word.get(j, 0)) % q
    assert not residue
    # Place the same vector at the edges of a strip crossing index zero.
    physical = {}
    for start in (N-length//2, N+length//2-1):
        for j, x in word.items():
            wraps, i = divmod(start+j*length, N)
            physical[i] = -x if wraps % 2 else x
    assert not fold(physical, length, powers, q)
    physical[N-length//2] += 1
    assert fold(physical, length, powers, q) == {length//2: pow(t, w-1, q)}


def minimum(q, t, w, positions, start=1):
    radius = start
    while (2*radius+1)**(len(positions)//2) <= LIMIT:
        hit = relation(q, t, positions, range(-radius, radius+1))
        if hit is not None:
            verify(q, t, w, positions, hit)
            assert max(map(abs, hit)) == radius
            return radius, hit
        radius += 1
    return radius, None


def aligned(q, rho, widths, rng):
    for repeats in (4, 8, 16, 32):
        roots = [pow(sibling_root(q, rho, w), w//repeats, q) for w in widths]
        assert len(set(roots)) == 1 and pow(roots[0], repeats, q) == q-1
        w = widths[0]
        t = sibling_root(q, rho, w)
        positions = support(w, repeats)
        if repeats == 32:
            attempts, witness = subset_collision(q, t, positions, rng)
            radius = 1
            print("Subset attempts", q, attempts)
        else:
            start = {1_102_053_377: 180, 1_092_616_193: 167}[q] if repeats == 4 else 1
            radius, witness = minimum(q, t, w, positions, start)
            assert witness is not None
            if repeats == 4:
                assert radius == start+1
            else:
                assert radius > 1
        dense = relation(q, t, positions, (-1, 1))
        for width in widths:
            root = sibling_root(q, rho, width)
            indices = support(width, repeats)
            verify(q, root, width, indices, witness)
            if dense is not None:
                verify(q, root, width, indices, dense)
        print("Aligned q, d, minimum, witness, dense alias", q, repeats, radius, witness, dense)


def neighboring(q, rho, w):
    t = sibling_root(q, rho, w)
    assert pow(t, w//4, q) == q-rho and pow(t, w, q) == q-1
    for k in (2, 3, 4, 5, 6):
        indices = support(w, 4, k)
        if k <= 4:
            radius, witness = minimum(q, t, w, indices)
        else:
            witness = relation(q, t, indices, (-1, 0, 1))
            radius = 1 if witness else 2
            if witness:
                verify(q, t, w, indices, witness)
        print("Neighbors q, w, k, first possible radius, witness", q, w, k, radius, witness)
        if radius == 1:
            if k == 5:
                try_siblings(q, rho, w, t)
            break


def try_siblings(q, rho, w, t):
    for exponent in range(9, 66, 8):
        root = pow(t, exponent, q)
        assert pow(root, w//4, q) == q-rho
        assert len({j*exponent % w for j in range(w)}) == w
        if relation(q, root, support(w, 4, 5), (-1, 0, 1)) is None:
            for repeats, radius in ((8, 10), (16, 2)):
                hit, witness = minimum(q, root, w, support(w, repeats), radius-1)
                assert hit == radius and witness
            six = support(w, 4, 6)
            alias = relation(q, root, six, (-1, 0, 1))
            if alias:
                verify(q, root, w, six, alias)
            print("Improved q, w, exponent, root, six-strip alias", q, w, exponent, root, alias)
            return
    print("No improved root", q, w)


def main():
    small_checks()
    rng = Random(SEED)
    for q, current in TARGETS:
        rho, _, _ = coefficients(q)
        widths = (64, 128, current)
        aligned(q, rho, widths, rng)
        for w in widths:
            neighboring(q, rho, w)
            cost = 51/32+(157.375+128)/w
            spare = 115.435318-105.765625-cost
            print("Price q, w, L, check, spare", q, w, N//w, cost, round(spare, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
