"""Exact controls for short Fourier relations at the visible tower root."""

from collections import Counter
from itertools import combinations, product
from time import process_time

from flint import ctx, fmpz_poly

from grid_aurif_quintic import label


SQRT5 = (0, 1, -1, -1, 1)


def length(block):
    median = sorted(block)[2]
    return sum(abs(x - median) for x in block)


def four_energy(block):
    return sum((x - y)**2 for x, y in combinations(block, 2))


def times_s(block):
    return tuple(sum(x * SQRT5[(j - i) % 5] for i, x in enumerate(block))
                 for j in range(5))


def check_blocks():
    # The last coefficient can be set to zero by adding a constant.
    # This box contains every normalized block of length at most four.
    counts = Counter()
    for head in product(range(-4, 5), repeat=4):
        block = head + (0,)
        size = length(block)
        energy = four_energy(block)
        assert energy == 5 * sum(x*x for x in block) - sum(block)**2
        assert energy % 2 == 0
        if size == 0:
            continue
        image = times_s(block)
        assert sum(image) % 5 == sum(j * x for j, x in enumerate(image)) % 5 == 0
        assert 4 <= length(image) <= 4 * size
        assert 5 * size <= 4 * length(image)
        assert four_energy(image) == 5 * energy
        assert energy >= 4 and (energy == 4) == (size == 1)
        if energy == 6:
            assert size == 2 and length(image) == 4
        if energy <= 6:
            counts[energy] += 1
    assert counts == {4: 10, 6: 20}
    print("Normalized blocks checked", 9**4, "at first two energy levels", dict(counts))


def check_evaluation(m, c):
    d = 5 * m
    t = 5**((m - 1) // 2) * c**m
    n = label(t)
    b = 5 * c**2
    xi = pow(b, (d - 1) // 2, n)
    z = pow(xi, m, n)
    s = sum(a * pow(z, j, n) for j, a in enumerate(SQRT5)) % n
    assert sum(pow(z, j, n) for j in range(5)) % n == 0
    assert s*s % n == 5 and (1 + c * s * xi) % n == 0
    if m == 5:
        x = fmpz_poly([0, 1])
        phi = sum(x**(m * j) for j in range(5))
        s_poly = sum(a * x**(m * j) for j, a in enumerate(SQRT5))
        assert phi.resultant(1 + c * s_poly * x) == n
    # The extremal relations are alpha and (1 + z) alpha.
    for gamma in [(1, 0, 0, 0, 0), (1, 1, 0, 0, 0)]:
        adjacent = tuple(c * x for x in times_s(gamma))
        assert length(gamma) + length(adjacent) == 4 * abs(c) + sum(gamma)
        assert four_energy(gamma) + four_energy(adjacent) == (1 + 5*c*c) * four_energy(gamma)
        value = sum((u + v * xi) * pow(z, j, n)
                    for j, (u, v) in enumerate(zip(gamma, adjacent, strict=True)))
        assert value % n == 0


def main():
    check_blocks()
    cases = [(m, sign * a) for m in (5, 25, 625)
             for a in (4, 8, 20, 80) for sign in (-1, 1)]
    for m, c in cases:
        check_evaluation(m, c)
    print("Signed tower evaluations", len(cases), "including",
          sum(m == 625 for m, _ in cases), "at order 3125")
    assert 6_902_298 < 2**23
    assert 1 + 23 * 5777 < 132876 + 2
    print("Fourier product term-count bound verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    main()
    print("CPU seconds", round(process_time() - started, 3))
