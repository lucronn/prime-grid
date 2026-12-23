"""Check archive reuse and fresh-seed polynomial bounds for the dense Proth test."""

from flint import ctx, fmpz, fmpz_poly, nmod_poly

from grid_census import check_results
from grid_parallel_pelldiskmiddense import SIZE, Q
from grid_parallel_pelldiskmiddensejointtest import COUNT, square_roots
from suffix import schedule


def archive():
    parents = check_results()
    assert all(p % 2 and fmpz(p).is_prime() for p in parents)
    assert (len(parents), sum(parents)) == (3536, 1_269_611_234_012)
    assert Q == 332_192_812 and 1 + 30 * (SIZE - 1) < 2**32
    cutoff = Q * (Q // 32)
    assert cutoff == 3_448_501_886_192_300
    assert cutoff > sum(parents) and cutoff > 2**19 * 2**32
    print(
        "Archive count, exponent sum, signed cutoff", len(parents), sum(parents), cutoff
    )
    signed = 0
    for q in range(8, 33):
        for k in range(3, 32, 2):
            n = 1 + (k << q)
            for exponent in range(1, q * (q // k.bit_length())):
                a, d = divmod(exponent, q)
                residue = pow(2, exponent, n)
                for sign in (-1, 1):
                    delta = (-1) ** a * (1 << d) - sign * k**a
                    assert 0 < abs(delta) < n
                    assert (k**a * (residue - sign) - delta) % n == 0
                    assert residue != sign % n
                    signed += 1
    print("Reduced signed comparisons", signed)


def bounds():
    order, descent = schedule(Q, 32)
    r = order + 1
    assert (r, descent) == (83_066_438, 1139)
    assert COUNT < 2**24
    k_min = 1 + 30 * 24  # First remaining position in the archive reuse replay.
    assert 2**9 < k_min < 2**10
    largest_short = Q - r + 9
    assert largest_short == 249_126_383
    assert 4 * (Q + 32) + 128 - (Q + 32) > Q
    attempts_bits = 78
    labels_bits = 24
    nominated = r - 3 - attempts_bits - labels_bits
    moving = Q + 9 - r - 1 - attempts_bits - labels_bits
    assert nominated == 83_066_333 and moving == 249_126_280
    print(
        "Minimum nominated products, negative log bounds before b and t",
        largest_short + 1,
        nominated,
        moving,
    )
    print("Moving-root t+b cap for 2^-128", moving - 128)


def folded_controls():
    x = fmpz_poly([0, 1])
    labels = checks = 0
    for q in (8, 12, 16, 20):
        r = q // 2
        for k in range(1, min(1 << q, 1500), 30):
            p = 1 + (k << q)
            if not fmpz(p).is_prime():
                continue
            labels += 1
            assert pow(3, (p - 1) // 2, p) == p - 1
            exponent = k << (q - r)
            c = pow(3, exponent // 2, p)
            lower = (exponent - 1).bit_length()
            binary = q - r + (k.bit_length() - 1) + (k.bit_count() - 1)
            assert lower <= binary <= lower + 30
            for u in (1, 2, 3, 7, 11, 17, p - 1):
                y = pow(3 * u**2, exponent // 2, p)
                assert y == c * pow(u, exponent, p) % p
                assert pow(y, 1 << r, p) == p - 1
                relation = (x - y) * (x + u) * (x**2 - 3)
                for _ in range(r):
                    relation = square_roots(relation, p)
                assert relation(-1) % p == 0
                checks += 1
    print("Reduced prime labels, degree-four folded checks", labels, checks)


def exhaustive():
    # The small Fermat prime allows all seeds and all pairs to be checked.
    p, r, t = 257, 4, 3
    exponent = (p - 1) >> r
    degree = 1 << t
    alpha = pow(3, exponent // 2, p)
    assert pow(alpha, 1 << r, p) == p - 1
    x = nmod_poly([0, 1], p)
    stationary = x - alpha
    samples = []
    nominated = moving = exact = 0
    for u in range(p):
        y = pow(3 * u**2, exponent // 2, p)
        value = pow(u, degree, p)
        nominated += value == y and u != 0
        moving += pow(value, 1 << r, p) == p - 1
        exact += y == alpha * pow(u, exponent, p) % p
        # A rational branch with a pole at 0, and all coefficients zero at 1.
        if u not in (0, 1):
            scale = (u - 1) * pow(u, -1, p) % p
            samples.append(stationary * (x - u) * scale)
    assert nominated == 8 and moving == (1 << r) * degree == 128
    assert exact == p
    recovered = sum(a.gcd(b) == stationary for a in samples for b in samples)
    assert recovered == (p - 2) * (p - 3)
    assert p**2 - recovered <= 8 * degree * p
    print("Nominated unit hits, moving hits, exact identity", nominated, moving, exact)
    print("Two draws recovering only the stationary factor", recovered, "of", p**2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    archive()
    bounds()
    folded_controls()
    exhaustive()
