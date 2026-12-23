"""Find the next line giving all 87 yes answers at step 30,030."""
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
from gmpy2 import jacobi
import numpy as np

from prime_thirteen_residues import ORIGINAL, PAIRS

START, STEP = ORIGINAL
PERIOD = 4 * STEP
SPAN = 12 * STEP
GRID = 536_838_145
ROWS = range(13)


def original_square(i, j):
    p = START + i * STEP
    return pow(START + j * STEP, (p - 1)//2, p) == 1


YES = [(i, j) for i, j in PAIRS if original_square(i, j)]
NO = sorted(set(PAIRS) - set(YES))


def admissible():
    """The same Jacobi class is necessary for a match or a one-cell miss."""
    assert len(YES) == 87
    bounds = {}
    for q in (2, 3, 5, 7, 11, 13):
        # For q | A, all rows in one class mod q have q^2 | A+iD.
        # In each such row the entries in other classes have valuation 1.
        bounds[q] = min(sum(i % q == r and j % q != r for i, j in YES)
                        for r in range(q))
    print("Minimum lost positives at nonunit starts", bounds)
    assert min(bounds.values()) > 1
    losses = Counter()
    good = []
    for a in range(1, PERIOD, 2):
        if gcd(a, STEP) != 1:
            continue
        count = sum(jacobi((j-i)*STEP, a+i*STEP) < 0 for i, j in YES)
        losses[count] += 1
        if count == 0:
            assert all(jacobi((j-i)*STEP, a+i*STEP) == -1 for i, j in NO)
            good.append(a)
    print("Unit starts per period, first losses", losses.total(), sorted(losses.items())[:4])
    assert losses.total() == 23040 and losses[1] == 0 and len(good) == 180
    return good


def sieve_rows(cut):
    for q in range(17, cut+1, 2):
        if fmpz(q).is_prime():
            bad = {i for i, j in YES if pow((j-i)*STEP, q//2, q) == q-1}
            yield q, sum(1 << i for i in bad)


def near_misses(classes):
    # A value holds the set of rows that have lost a positive answer.
    # Each prime eliminates a progression of starts for each forbidden row.
    starts = np.array(classes)
    size = (GRID-SPAN)//PERIOD + 1
    rejected = np.zeros((size, len(classes)), dtype=np.uint16)
    for p, forbidden in sieve_rows(isqrt(GRID)):
        inverse = pow(-PERIOD, -1, p)
        for i in ROWS:
            if not forbidden & (1 << i):
                continue
            first = ((starts + i*STEP)*inverse) % p
            if p >= size:
                cols, = np.nonzero(first < size)
                rejected[first[cols], cols] |= 1 << i
            else:
                indices = first + np.arange(0, size, p)[:, None]
                r, c = np.nonzero(indices < size)
                rejected[indices[r, c], c] |= 1 << i
    candidates = {}
    for k, col in zip(*np.nonzero((rejected & (rejected-1)) == 0)):
        a = int(starts[col] + k*PERIOD)
        if a + SPAN <= GRID:
            candidates[a] = int(rejected[k, col])
    print("At most one failing row", candidates)
    assert candidates == {1216543: 4096, START: 0, 23148823: 4096, 139300327: 2}


def search(binary, classes, low, high, cut=2039, wheel=3):
    """The endpoints low, high refer to the last member and are inclusive."""
    data = [f"{low - SPAN} {high - SPAN} {len(classes)} {wheel}",
            " ".join(map(str, classes))]
    data.extend(f"{q} {bad}" for q, bad in sieve_rows(cut))
    result = subprocess.run([binary], input="\n".join(data)+"\n", text=True,
                            stdout=subprocess.PIPE, check=True)
    survivors = sorted(map(int, result.stdout.split()))
    assert len(survivors) == len(set(survivors))
    assert all(low <= a+SPAN <= high and a % PERIOD in classes for a in survivors)
    return survivors


def certify(a):
    """Check actual square conditions at every distinct prime divisor."""
    composite = {}
    for i in ROWS:
        n = a + i*STEP
        if fmpz(n).is_prime():
            continue  # Admission has already verified the Jacobi symbol.
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        if any(pow((j-i)*STEP, p//2, p) != 1 for p, _ in factors
               for row, j in YES if row == i):
            return None
        composite[i+1] = factors
    return composite


def product_losses(composite):
    """Each pair of target nonsquares should multiply to a square."""
    for row, factors in composite.items():
        i = row-1
        negative = [j for r, j in NO if r == i]
        for k, j in enumerate(negative):
            for h in negative[:k]:
                if any(jacobi((j-i)*(h-i), p) < 0 for p, _ in factors):
                    yield row, h+1, j+1


def main(high):
    ctx.threads = 1
    assert GRID <= high <= 10**14
    classes = admissible()
    print("Grid starts with matching signs", sum((GRID-SPAN-a)//PERIOD+1 for a in classes))
    near_misses(classes)
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "copies"
        subprocess.run(["clang++", "-O3", "-Wall", "-Wextra", "-Werror", "-std=c++17",
                        Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
        hits = {}
        for a in search(binary, classes, SPAN+1, high):
            factors = certify(a)
            if factors is not None:
                hits[a] = factors
                print("Match, last, composite positions, failed pairs", a, a+SPAN, factors,
                      list(product_losses(factors)))
        assert [a for a in hits if a+SPAN <= GRID] == [START]
        print("All matches, with composites", len(hits), sum(bool(f) for f in hits.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10**12)
