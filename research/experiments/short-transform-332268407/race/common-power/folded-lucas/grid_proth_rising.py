"""Project the remaining rising diagonals through 2^30 and retest the 2310 gap."""

from dataclasses import dataclass
from hashlib import sha256
from math import isqrt, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz
import numpy as np

from grid_proth_diagonal import SPACING, STOP, refined_mask
from grid_run_projection import GAP, STEP
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST
from principal_factorial_screen import cpu, remainder_tree
from proth_binary_interval import COUNT, LIMIT, offset
from proth_interval_archive import hits, projector
from proth_interval_nodes import interval


BITS = Path(__file__).with_suffix(".bits")
PAIR_SHA = "5bbb1f02e63f4e26c769ade5af56809c4c21a3eb4b39e8c1477e9b27a9d8e19f"
FRESH_SHA = "57796f8b13f3c2341eaf646a9db162cad766c12faef705e09d61320d0ce7362a"
MASK_SHA = "f253cf098239524b4cda2bbaae2e22ace35f41cc9ca7a675e92adcf51d39102e"
STRATUM = 128*(STEP//6)
BLOCK = 19*STRATUM
SHIFTS = tuple(GAP*k for k in (1, 3, 5, 7, 9, 11))
SIEVE = [(p, pow(6, -1, p)) for p in small_primes(isqrt(STOP-1)) if p > 3]


@dataclass
class Overlap:
    edges: int = 0
    useful: int = 0
    expected: float = 0.0
    variance: float = 0.0

    def add(self, population, selected, edges, adjacent, useful):
        """Condition on a fixed number of useful projected primes in the stratum."""
        p2 = selected*(selected-1)/(population*(population-1))
        p3 = p2*(selected-2)/(population-2)
        p4 = p3*(selected-3)/(population-3)
        disjoint = edges*(edges-1)-2*adjacent
        self.edges += edges
        self.useful += useful
        self.expected += edges*p2
        self.variance += (edges*p2*(1-p2) + 2*adjacent*(p3-p2*p2)
                          + disjoint*(p4-p2*p2))


def compare(scores, primes, useful):
    """Use the same left endpoints for all six shifts. Stay in each stratum."""
    for first in range(0, len(primes), STRATUM):
        eligible = primes[first:first+STRATUM]
        fresh = useful[first:first+STRATUM]
        count = len(eligible) - SHIFTS[-1]//6
        if count <= 0:
            continue
        population = int(np.count_nonzero(eligible))
        selected = int(np.count_nonzero(fresh))
        assert population >= 4
        for shift, score in scores.items():
            gap = shift//6
            paired = eligible[:count] & eligible[gap:gap+count]
            edges = int(np.count_nonzero(paired))
            adjacent = int(np.count_nonzero(paired[:-gap] & paired[gap:]))
            marked = int(np.count_nonzero(fresh[:count] & fresh[gap:gap+count]))
            score.add(population, selected, edges, adjacent, marked)


def sieve(first, stop, sign):
    """Primality on q=6k+sign for first <= k < stop, excluding the previous pass."""
    flags = np.ones(stop-first, dtype=bool)
    for p, inv in SIEVE:
        flags[(-sign*inv-first) % p::p] = False
    period = SPACING//2
    skip = ((1-sign)//2*pow(3, -1, period)-first) % period
    earlier = int(np.count_nonzero(flags[skip::period]))
    flags[skip::period] = False
    return flags, earlier


def project_sign(sign, project, before, scores):
    first = (LAST-sign)//6 + 1
    end = (STOP-1-sign)//6 + 1
    assert LAST < 6*first+sign <= LAST+6
    assert STOP-6 <= 6*(end-1)+sign < STOP
    stamps = []
    tested = skipped = 0
    started = cpu()
    for start in range(first, end, BLOCK):
        flags, old = sieve(start, min(start+BLOCK, end), sign)
        q = (6*(start+np.flatnonzero(flags))+sign).astype(np.uint64)
        assert (q % SPACING != 1).all()
        found, labels = hits(project, q)
        factors = q[found].astype(np.uint32)
        stamps.append(np.column_stack((labels, factors)))
        live = np.zeros_like(flags)
        live[(factors[before[labels]].astype(np.int64)-sign)//6-start] = True
        compare(scores, flags, live)
        tested += len(q)
        skipped += old
        print("Sign, projected, cumulative, pairs, CPU s",
              sign, len(q), tested, len(labels), round(cpu()-started, 2), flush=True)
    pairs = np.vstack(stamps).astype("<u4")
    assert (np.diff(pairs[:, 1].astype(np.int64)) > 0).all()
    indices = pairs[:, 0]
    new = indices[before[indices]]
    print("Sign, primes, skipped, pairs, distinct, fresh pairs, distinct fresh",
          sign, tested, skipped, len(indices), len(np.unique(indices)),
          len(new), len(np.unique(new)))
    return pairs, tested, skipped


def verify(pairs):
    """Reduce the full Y independently of the scaled GMP projection."""
    labels, factors = pairs.astype(np.int64).T
    assert (labels < COUNT).all()
    assert (factors > LAST).all() and (factors < STOP).all()
    assert (factors % SPACING != 1).all()
    assert all(fmpz(int(q)).is_prime() for q in factors)
    y = interval()[1]
    assert y.bit_length() == 332_192_842
    assert np.array_equal(remainder_tree(factors, y) + offset(labels), factors)
    print("Full divisions and prime checks", len(pairs))


def build():
    assert STEP == 6*43*127 and LIMIT < LAST and GAP == 2310
    before = refined_mask()
    assert before.sum() == 7_382_624
    scores = {h: Overlap() for h in SHIFTS}
    with TemporaryDirectory() as folder:
        project = projector(folder)
        plus, n_plus, skipped_plus = project_sign(1, project, before, scores)
        minus, n_minus, skipped_minus = project_sign(-1, project, before, scores)
    assert skipped_plus + skipped_minus == 1_638_006
    assert n_plus + n_minus == 26_208_930 - 1_638_006
    print("Shift, eligible pairs, useful pairs, conditional mean, SD, z")
    for shift, score in scores.items():
        sd = sqrt(score.variance)
        print(shift, score.edges, score.useful, score.expected, sd,
              (score.useful-score.expected)/sd)
    pairs = np.vstack((plus, minus))
    verify(pairs)
    pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))].astype("<u4")
    fresh = pairs[before[pairs[:, 0]]]
    assert sha256(pairs).hexdigest() == PAIR_SHA
    assert sha256(fresh).hexdigest() == FRESH_SHA
    ordered = fresh[np.argsort(fresh[:, 1])]
    indices, left, right = np.intersect1d(ordered[:, 1]+GAP, ordered[:, 1],
                                          assume_unique=True, return_indices=True)
    assert len(indices) > 0
    print("First two useful divisors separated by 2310",
          ordered[[left[0], right[0]]].tolist())
    labels, multiplicities = np.unique(fresh[:, 0], return_counts=True)
    crossed = np.intersect1d(plus[:, 0], minus[:, 0])
    print("Pairs, distinct labels, fresh pairs, distinct new, shared new",
          len(pairs), len(np.unique(pairs[:, 0])), len(fresh), len(labels),
          int(before[crossed].sum()))
    print("Fresh labels by multiplicity from 1", np.bincount(multiplicities)[1:].tolist())
    print("All and fresh pairs SHA", sha256(pairs).hexdigest(), sha256(fresh).hexdigest())
    print("Examples", fresh[:6].tolist())
    before[labels] = False
    data = np.packbits(before, bitorder="little").tobytes()
    print("Remaining, mask SHA", int(before.sum()), sha256(data).hexdigest())
    return data


def remaining_mask():
    """Return a checked Boolean vector indexed by zero-based Proth label."""
    data = BITS.read_bytes()
    if len(data)*8 != COUNT or sha256(data).hexdigest() != MASK_SHA:
        raise ValueError("Rising-diagonal survivor mask failed verification")
    return np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").astype(bool)


def save(data):
    if sha256(data).hexdigest() != MASK_SHA:
        raise ValueError("Unexpected rising-diagonal survivor mask")
    with TemporaryDirectory(dir=BITS.parent) as folder:
        temp = Path(folder)/BITS.name
        temp.write_bytes(data)
        temp.replace(BITS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    started = cpu()
    save(build())
    print("CPU seconds", round(cpu()-started, 2))
