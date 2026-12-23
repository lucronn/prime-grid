"""Check two actual early proof updates for the first centered trial survivor."""

from hashlib import sha256
from time import process_time

from gmpy2 import mpz

from grid_parallel_pelldiskmidcenter import Q
from grid_parallel_pelldiskmidcentersquare import Scalar


def prefix(q, j, depth):
    """Return 2^(2^depth) modulo 25N via powers of the quadratic root 2^q."""
    c = (27 + 50 * j) ** 2 - 10
    assert depth < q - c.bit_length()
    power, shift = divmod(1 << depth, q)
    # If z^2+c*z+25=0, then z^h = a*z + b+c*a for a=L_h, b=L_(h+1).
    a, b = mpz(0), mpz(1)
    for bit in bin(power)[2:]:
        even = a * (2 * b + c * a)
        odd = (b - 5 * a) * (b + 5 * a)
        if bit == "1":
            a, b = odd, -c * odd - 25 * even
        else:
            a, b = even, odd
    modulus = (mpz(1) << (2 * q)) + (mpz(c) << q) + 25
    return (((a << q) + b + c * a) << shift) % modulus


def reduced():
    checked = 0
    for q in (208, 408, 808):
        for j in (0, 19, 1024):
            c = (27 + 50 * j) ** 2 - 10
            modulus = (1 << (2 * q)) + (c << q) + 25
            for depth in range(20):
                assert prefix(q, j, depth) == pow(2, 1 << depth, modulus)
                checked += 1
    print("Independent small prefix checks", checked)


def prize():
    j = 19
    ring = Scalar(Q, j)
    start = process_time()
    value = prefix(Q, j, 49)
    print("Input bits, CPU seconds", value.bit_length(), process_time() - start)
    for depth in (50, 51):
        start = process_time()
        value = ring.square_run(value, 1)
        print(
            "Reached depth, signed bits, update CPU seconds",
            depth,
            value.bit_length(),
            process_time() - start,
        )
    start = process_time()
    canonical = value % (25 * ring.n)
    assert canonical == prefix(Q, j, 51)
    print("Independent recurrence CPU seconds", process_time() - start)
    actual = canonical % ring.n
    size = (actual.bit_length() + 7) // 8
    print(
        "Verified depth 51, N bits, residue bits, SHA256",
        ring.n.bit_length(),
        actual.bit_length(),
        sha256(actual.to_bytes(size, "big")).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reduced()
    prize()
