"""Choose a four-bit pattern on the viewer diagonal, then freeze and test it."""
from dataclasses import dataclass
from math import gcd, lcm, prod, sqrt

from flint import fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_proth_diagonal import CENTER, STRIDE
from grid_proth_returns import diagonal
from grid_strip_holdout import small_primes

END = 2*CENTER + 1
WHEEL = prod(small_primes(251))


def read_grid():
    # Use the viewer on one ray. Its reflected copy would repeat every number.
    outcomes = viewer_sieve(1+END*STRIDE, f"""
    process.stdout.write(primeProgression(last, {END}, {STRIDE}).reverse());
    """)
    assert len(outcomes) == END
    numbers = diagonal(1, END+1)
    odds = [(n-1)//((n-1) & (1-n)) for n in numbers]
    common = lcm(*odds)
    exponents = [common >> (common.bit_length()-b) for b in (6, 7)]
    assert exponents == [36, 73]
    powers = [3**k for k in exponents]
    data = []
    for n, h in zip(numbers, odds):
        step = (n-1)//STRIDE
        m = ((n-1) & (1-n)).bit_length()-1
        assert n == (h << m)+1 and h < 1 << m
        assert ((common // h) & 1) and n % 24 == 17
        prime = outcomes[step-1]
        assert prime == bool(fmpz(n).is_prime()) == (pow(3, (n-1)//2, n) == n-1)
        words = [x % n % STRIDE for x in powers]
        assert words == [(x - x//n) % STRIDE for x in powers]
        data.append((step, m, prime, int(gcd(n, WHEEL) == 1), *words))
    return np.array(data).T


@dataclass(frozen=True)
class Rule:
    source: int
    shift: int
    value: int

    def select(self, data):
        a, b = data[-2:]
        feature = (a, b, a ^ b)[self.source]
        return ((feature >> self.shift) & 15) == self.value


@dataclass(frozen=True)
class Score:
    eligible: int
    primes: int
    selected: int
    hits: int
    expected: float
    sigma: float

    def z(self):
        return (self.hits - self.expected) / self.sigma if self.sigma else 0.0


def measure(rule, data):
    step, m, truth, eligible = data[:4]
    picks = rule.select(data) & eligible
    bins = (step-1)//1024 * 7 + (m-15)//2
    size, available, chosen = [np.bincount(bins, weights=v) for v in
                                (eligible, truth, picks)]
    size = np.maximum(size, 1)
    mean = chosen * available / size
    variance = mean*(size-chosen)*(size-available)/(size*np.maximum(1, size-1))
    return Score(int(eligible.sum()), int(truth.sum()), int(picks.sum()),
                 int((picks & truth).sum()), float(mean.sum()), sqrt(variance.sum()))


def experiment():
    data = read_grid()
    assert (data[2] <= data[3]).all()
    train = data[:, data[0] <= CENTER]
    test = data[:, data[0] > CENTER]
    assert train.shape[1] == 3636 and test.shape[1] == 3643
    best = None
    for source in range(3):
        for shift in range(12):
            for value in range(16):
                rule = Rule(source, shift, value)
                score = measure(rule, train)
                if best is None or score.z() > best[1].z():
                    best = rule, score
    rule, fitted = best
    validation = measure(rule, test)
    print("Selected on grid", rule)
    print("Grid", fitted, "z", fitted.z())
    print("Extension", validation, "z", validation.z())
    for rows in (train, test):
        for power in rows[-2:]:
            counts = [int(((power % (1 << b) == 0) & (rows[2] == 1)).sum())
                      for b in (1, 4, 8, 15)]
            print("Prime hits matching 1, 4, 8 and 15 zero bits", counts)
    return rule, train, test


if __name__ == "__main__":
    experiment()
