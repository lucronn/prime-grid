"""Can repeated squaring use the folded checksum as its state?"""
import json
from math import gcd
from pathlib import Path
import sys

from probe import P, Q, N, B, T, U, start

HERE = Path(__file__).resolve().parent


def balanced(x):
    # Only the first two digits are used by the collision.
    radix = 1 << start(1)
    upper = (x + radix // 2) // radix
    low = x - radix * upper
    if abs(upper) >= 1 << (start(2) - start(1) - 1):
        raise ValueError("third digit required")
    return low, upper


def project(x, size):
    low, high = balanced(x)
    phase = (-P) % N
    a, k = divmod(phase, size)
    out = {0: low % Q}
    out[k] = (out.get(k, 0) + high * pow(T, a * size, Q)) % Q
    return {i: v for i, v in out.items() if v}


def check():
    if not __debug__:
        raise RuntimeError("assertions required")
    assert pow(T, N, Q) == 2 and pow(T, B, Q) == U
    m = (pow(2, P, Q)-1) % Q
    assert gcd(m, Q) == 1
    x, y = 3, 3+Q
    assert start(1) == 41 and balanced(y) == (y, 0)
    assert balanced(y*y)[1] == 8 and y*y < (1 << 45)
    # Repeat for all powers of two dividing N, including the single
    # scalar checksum and the full polynomial modulo the check prime.
    for j in range(24):
        size = 1 << j
        assert N % size == 0
        assert project(x, size) == project(y, size) == {0: 3}
        assert project(x*x, size) == {0: 9}
        assert project(y*y, size) != {0: 9}
        # At z=T the carry changes the folded result by
        # 8*(1-T^p)*T^r with r = N*41-p.
        scalar = lambda out: sum(v*pow(T, k, Q) for k, v in out.items()) % Q
        change = scalar(project(y*y, size)) - 9
        assert (change - 8*(1-pow(T, P, Q))*pow(T, (-P)%N, Q)) % Q == 0
        assert gcd(change, Q) == 1
    return dict(p=P, q=Q, mersenne_mod_q=m, bucket_counts_checked=24,
                bucket_count=B, inputs=[x, y], common=project(x, B),
                raw_square={0: 9}, carried=[project(z*z, B) for z in (x, y)],
                digits=[balanced(z*z) for z in (x, y)])


if __name__ == "__main__":
    result = json.dumps(check(), indent=2) + "\n"
    target = HERE / "carry_check.json"
    if sys.argv[1:] == ["--record"]:
        with target.open("x") as out:
            out.write(result)
    if target.exists() and target.read_text() != result:
        raise ValueError("changed result")
    print(result)
