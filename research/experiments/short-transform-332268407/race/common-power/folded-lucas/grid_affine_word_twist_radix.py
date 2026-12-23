"""How much of a base-three test can share identical Gaussian digit polynomials?"""
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import acb, arb, ctx

from grid_affine_word_twist import factors, K, M, screen, SIDE
from grid_affine_word_twist_square import evaluate, multiply, normalize


# Sweep the low window in 128-bit arithmetic. The product never reaches 2^110.
WINDOW = r"""
#include <cstdint>
#include <cstdio>
int main() {
    using Wide = __uint128_t;
    constexpr Wide cutoff = Wide(1)<<79;
    constexpr Wide modulus = Wide(1)<<108;
    Wide power = 1;
    for (int e = 1; e <= 106000000; ++e) {
        power = (3*power) & (modulus-1);
        if (e >= 50 && (power < cutoff || power > modulus-cutoff)) {
            std::printf("%d\n", e);
        }
    }
}"""


def early_window(data):
    """Two distinct pre-wrap evaluations at a shared polynomial force a small residue."""
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"low-window"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-x", "c++", "-", "-o", str(exe)],
            input=WINDOW, text=True, check=True)
        result = run(["rtk", "proxy", str(exe)], text=True, capture_output=True, check=True)
        assert not result.stdout.strip()
    short, long = [int(data[i, 2])*int(data[i+SIDE//2, 2]) << (2*K) for i in (0, SIDE//2-1)]
    assert 1 << 158 < short < long and 9*long < 16 << 158
    assert 4*3**98 < short and 3**100 > long
    assert 104_796_330*arb(3).log()+arb(8).log() < M*arb(short).log()/2
    assert M*arb(long).log()/2 < 106_000_000*arb(3).log()
    print("Small centered residues from exponent 50 to 106,000,000", 0)


def scalar_digits(value, z):
    """Apply the existing three carry passes to a folded square supported at zero."""
    parts = [(divmod(value, 1 << K), (0, 0))]+[((0, 0), (0, 0))]*15
    return tuple(normalize(parts, z, K))


def short_checks(data):
    """Use actual bases, both orientations, and short vectors at full digit precision."""
    radices = []
    for i in range(8):
        x, y = map(int, data[i, :2])
        for j in range(8):
            u, v = map(int, data[SIDE//2+j, :2])
            for sign in (-1, 1):
                radices.append(multiply((x, y), (u, sign*v)))
    assert len(set(radices)) == len(radices)
    states = set()
    outcomes = [0, 0]
    for z in radices:
        w = z[0] << K, z[1] << K
        for e in range(50, 100):
            value = 3**e
            digits = scalar_digits(value, z)
            assert evaluate(digits, w) == (value, 0)
            assert digits not in states
            states.add(digits)
        # This common state carries on either the first or the second one bit.
        value = 11 << 35
        for step in range(2):
            value = 3*value**2
            digits = scalar_digits(value, z)
            assert evaluate(digits, w) == (value, 0)
            if digits[0] != (value, 0):
                outcomes[step] += 1
                break
    assert min(outcomes) > 0 and sum(outcomes) == len(radices)
    print("Distinct first-carry states, forced corrections at steps 1 and 2", len(states), outcomes)


def direction(x, y, p):
    """Return the two rigorously rounded coordinates of a unit raised to M."""
    vector = (acb(x, y)/arb(p).sqrt())**M * (1 << 30)
    return tuple(int((u+arb(0.5)).floor().unique_fmpz()) for u in (vector.real, vector.imag))


def signs(data, live):
    """Classify all imaginary parts by two small array products per row."""
    pairs = np.array([direction(x, y, p) for x, y, p in data.tolist()], dtype=np.int64)
    x, y = np.repeat(pairs, 2, axis=0).T
    y[1::2] *= -1
    minimum = 1 << 62
    raw = selected = 0
    for i in range(SIDE):
        imag = x[i]*y[SIDE:]+y[i]*x[SIDE:]
        minimum = min(minimum, int(np.min(np.abs(imag))))
        raw += int(np.count_nonzero(imag > 0))
        selected += int(np.count_nonzero((imag > 0) & live[i]))
    assert minimum > 1 << 32 and raw == SIDE**2//2
    negative = int(live.sum())-selected
    assert (selected, negative) == (2_200_190, 2_201_355)
    print("Minimum scaled magnitude, positive and negative survivors", minimum, selected, negative)
    return negative


def price(data, negative):
    """Check the norm inequalities and the lower bounds with integer rounding."""
    assert 404*M < 3*(158*M-1)-3*53
    assert 202*M < 2*(158*M-1)-53
    assert 3**63 > 1 << 90
    top = int(data[SIDE//2-1, 2])*int(data[-1, 2])
    bound = 52_855_572
    assert arb(top).log()*M/2 < bound*arb(2).log()
    ones = K*M-1-bound
    tail = K*M-22
    rate = arb.const_euler().exp()*42*arb(2).log()/(100_000_000*arb(10).log())
    count = int((arb(0.5).log()/(1-rate).log()).ceil().unique_fmpz())
    assert count == 3_078_115
    labels = count-negative
    # Any seven input levels contain a level at or above the threshold.
    # Use a conservative count of complete blocks and omit six boundary states.
    blocks = (ones-6)//7
    pairs = isqrt((11*blocks)**2*labels//12)
    year = 320_000_000_000*31_557_600
    transfer = 32*6*M
    assert pairs*transfer > year
    print("Mandatory positive labels, consecutive ones, zero tail", labels, ones, tail)
    print("Regrouping, charged pairs and device-years", pairs, pairs*transfer/year)
    fixed = ((labels+1)//2)*(ones-6)
    print("Fixed groups after first six steps, pairs and device-years", fixed, fixed*transfer/year)
    # Every eight zero steps from a nonmonomial require a correction.
    assert 2**128 > 1 << 90
    # At each low time charge 16 excesses. High times already exceed the low bound.
    zero_pairs = (tail-8)*(arb(count).sqrt()/2-3*(arb(count)/3).sqrt()/16)
    print("Zero tail without early monomials, charged pairs and device-years",
          int(zero_pairs.floor().unique_fmpz()), float(zero_pairs*transfer/year))
    # Four free scalar orientations halve the two incidence lower bounds.
    units = (pairs+zero_pairs/arb(10).sqrt())/2
    assert units*transfer > year
    print("Free Gaussian units, one tenth reaching the full zero tail, device-years",
          float(units*transfer/year))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for certificate checks")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    data = factors()
    early_window(data)
    short_checks(data)
    live = screen(data)
    price(data, signs(data, live))
    print("Python process CPU seconds", round(process_time()-start, 3))
