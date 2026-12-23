"""The first exact-order patterns in a tower of odd prime degrees."""
from hashlib import sha256
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_level7_order import lower_bound
from grid_record_level7_sphere import ROWS, build, exact, fold, tables
from mersenne_grid_selection import LAST


def two_rows(source, power):
    """Rows 3 and 4 at width P from a degree-r source at width P/2."""
    assert source.shape[1] >= power//2
    bits = fold(source[[3, 4]], power//2)
    roots = [i for i in range(power//2)
             if ((1+4*i)**2 + (1+4*i) + 2) % (2*power) == 0]
    assert len(roots) == 1
    bits[1, roots[0]] ^= 1
    result = np.tile(bits, (1, 2))
    assert np.all(result.sum(axis=1) % 4 == 2)
    return result


def three_rows(source, power):
    """Rows 0, 2 and 5 at width 2P from a degree-r source at width P."""
    assert source.shape[1] >= power
    bits = fold(source[[0, 2, 5]], power)
    bits[:, 1::2] = 0
    return np.tile(bits, (1, 2))


def compare(read):
    # Use two primes per valuation in addition to the production degrees.
    patterns = {}
    comparisons = 0
    for h in range(3, 12):
        power = 1 << h
        cases = []
        r = 5*power + 1
        while len(cases) < 2:
            if fmpz(r).is_prime():
                cases.append(r)
            r += 2*power
        for prime in cases:
            source = read(prime//2)
            predicted = [two_rows(source, power)]
            if power <= 1024:
                predicted.append(three_rows(source, power))
            packed = b"".join(group.tobytes() for group in predicted)
            assert patterns.setdefault(h, packed) == packed
            for exponent in (2, 3, 4):
                # Existing sphere iteration and general Möbius inversion, without
                # using the special duplication or zero rules in this file.
                reference = exact(read, prime**exponent)
                width = min(power//2, 1024)
                assert not fold(reference[ROWS], width).any()
                if power <= 1024:
                    assert np.array_equal(fold(reference[[3, 4]], power), predicted[0])
                    assert not fold(reference[[0, 2, 5]], power).any()
                if 2*power <= 1024:
                    assert np.array_equal(fold(reference[[0, 2, 5]], 2*power), predicted[1])
                comparisons += 1
    print("Verified degree tables through width 1024", comparisons)


def cell_bound(degree, lower):
    """Inequalities for remaining sites after the full viewer trial screen."""
    m = degree//2
    assert LAST == 536_838_145 and LAST < 1 << 29
    assert 84*4096 < 1 << 19
    assert 2*m*arb(2).log() > 100_000_000*arb(10).log()
    eligible_classes = [j for j in range(24) if j % 8 in (1, 7) and j % 3]
    assert eligible_classes == [1, 7, 17, 23]
    primes_upper = 4*((LAST+23)//24)
    assert primes_upper*arb(3).log() < 142_000_000*arb(2).log()
    assert max(142_000_000, lower//2+3) < m-50
    return m-49


def examples(read):
    class_bound = lower_bound()
    for prime in (18_433, 19_457):
        power = (prime-1) & (1-prime)
        assert fmpz(prime).is_prime() and prime >= 4*power+5
        degree = prime*prime
        assert degree > class_bound
        source = read(prime//2)
        first = two_rows(source, power)
        groups = [first]
        if prime == 18_433:
            assert first.sum(axis=1).tolist() == [978, 970]
        else:
            second = three_rows(source, power)
            assert first.sum(axis=1).tolist() == [494, 530]
            assert second.sum(axis=1).tolist() == [526, 544, 502]
            groups.append(second)
        assert first[:, 0].tolist() == [0, 1]
        assert not fold(exact(read, degree)[ROWS], power//2).any()
        print("Degree, P, lower exponent on surviving sites per cell",
              degree, power, cell_bound(degree, prime))
        for group in groups:
            print("Width, row counts, SHA-256", group.shape[1], group.sum(axis=1).tolist(),
                  sha256(group.tobytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for independent verification")
    ctx.threads = 1
    ctx.prec = 128
    with TemporaryDirectory() as folder:
        lib = build(folder)
        start = process_time()
        table = tables(lib, 1024)
        compare(table)
        examples(table)
        print("CPU seconds excluding compilation", round(process_time()-start, 3))
