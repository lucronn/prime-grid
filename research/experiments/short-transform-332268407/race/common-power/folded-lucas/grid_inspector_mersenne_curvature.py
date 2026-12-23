"""Check the real signed-square moment and two off-root evaluations."""

import resource
from time import process_time

from flint import acb, arb, ctx, fmpz


def curvature(m):
    value = m * (m * m - 1) // 6
    for x in range(1, m // 2 + 1):
        r = (x * x) % m
        value -= 2 * r * (m - r)
    return value


def square_counts(m):
    """Visit every residue, updating the square by consecutive odd increments."""
    counts = [0] * m
    r = 0
    for x in range(m):
        counts[r] += 1
        r = (r + 2 * x + 1) % m
    return counts


def signed_value(counts, t):
    forward = arb(0)
    backward = arb(0)
    for k in range(1, len(counts)):
        forward = forward * t + counts[k]
        backward = backward * t + counts[-k]
    return counts[0] + (forward + backward) * t / 2


def check_lifts(m, exact):
    counts = square_counts(m)
    half = signed_value(counts, arb(1) / 2)
    if exact:
        assert half >= arb(5) / 2
    else:
        assert half.contains(2 - arb(2) ** (1 - m))

    t = (-arb(1) / m).exp()
    gap = signed_value(counts, t) * (1 - t) / (1 - t**m) - 1
    assert gap < 2 / (3 * arb(m).sqrt())
    if exact:
        ratio = (2 * gap / (1 - t) - (counts[0] - 1)) * m**2 / exact
        assert arb(23) / 24 < ratio < 1
    else:
        assert gap.contains(0)

    spectrum = acb.dft(counts)
    moment = arb(0)
    kernel = arb(0)
    for k in range(1, m // 2 + 1):
        sine_sq = (arb(k) / m).sin_pi() ** 2
        coefficient = spectrum[k].real
        moment += coefficient / sine_sq
        kernel += 2 * coefficient / ((1 - t) ** 2 + 4 * t * sine_sq)
    assert moment.unique_fmpz() == exact
    transformed = (1 - t) / 2 * (counts[0] - 1 + (1 - t**2) * kernel / m)
    assert (gap - transformed).contains(0)
    return gap.str(9)


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    print("p, prime, curvature, smoothed relative gap, moment CPU seconds")
    for p in range(3, 22, 2):
        m = (1 << p) - 1
        before = process_time()
        exact = curvature(m)
        elapsed = process_time() - before
        prime = bool(fmpz(m).is_prime())
        assert exact >= 0 and (exact == 0) == prime
        gap = check_lifts(m, exact) if p <= 15 else "skipped"
        print(p, prime, exact, gap, round(elapsed, 6))
    # A small repeated-square control to exercise the nonzero constant correction.
    m = 7**2 * 23
    assert square_counts(m)[0] == 7
    print("Extra control", m, check_lifts(m, curvature(m)))
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    main()
