"""Check signed radix arithmetic against the two diagonal segments and GMP."""
from fractions import Fraction
from pathlib import Path
from subprocess import PIPE, Popen, run
from sys import argv
from tempfile import TemporaryDirectory

from flint import fmpz

from grid_proth_diagonal import CENTER
from grid_proth_returns import diagonal
from grid_proth_windows import updated_mask
from proth_binary_interval import COUNT, LIMIT, POWER, odd_lcm, offset
from proth_interval_nodes import interval


def labels():
    cases = diagonal(1, CENTER + 1) + diagonal(CENTER + 1, 2 * CENTER + 2)
    expected = 0
    lines = []
    for n in cases:
        m = ((n-1) & (1-n)).bit_length() - 1
        h = (n-1) >> m
        assert h % 6 == 5 and h < 1 << m and m % 2
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        lines.append(f"{h} {m}\n")
        expected += prime
    return "".join(lines).encode(), f"Grid {len(cases)} {expected}"


def shared_controls():
    """Hold the large multiplier fixed while the exponent and label change."""
    checked = prime_count = steps = 0
    for count in (2, 4, 8):
        limit = offset(count-1)
        odd = odd_lcm(limit)
        while odd % 3 == 0:
            odd //= 3
        H = int(odd)**2
        m = (H.bit_length() + 2*limit.bit_length() + 4) | 1
        d = (m + H.bit_length() + 2*limit.bit_length() + 3) // 2
        factor = H << (m - d)
        for t in range(32):
            y = H << (m + 2*t)
            radix = 1 << (d + 2*t)
            assert 3 * limit**2 * y < radix**2 and factor * radix == y
            for j in range(count):
                a = offset(j)
                n = 1 + y // a
                scale = radix**2 * pow(a*a, -1, n) % n
                x = 3 * scale % n
                prefix = 1
                for digit in bin(y // 2)[3:]:
                    bit = int(digit)
                    x = fold_pair(x*x*(3 if bit else 1), a, radix, factor)
                    prefix = prefix*2 + bit
                    assert -y < x < y
                    assert x % n == pow(3, prefix, n) * scale % n
                    steps += 1
                result = fold_pair(x, a, radix, factor) % n
                prime = bool(fmpz(n).is_prime())
                assert (result == n-1) == prime == (pow(3, (n-1)//2, n) == n-1)
                checked += 1
                prime_count += prime
    print("Shared multiplier, labels, primes, internal checks", checked, prime_count, steps)


def fold_pair(x, a, radix, factor):
    for _ in range(2):
        top, low = divmod(abs(x), radix)
        step = a*top - factor*low
        x = step if x >= 0 else -step
    return x


def common_cutoff(H):
    """One order threshold for every exponent layer and both signs."""
    s = 95_484_317
    h = H.bit_length()
    assert LIMIT < 3 << 24 and h-s+1 <= min(h-6, s-10)
    assert 0 < int((H >> (s-4)) % 16) < 15
    for t in range(32):
        m = POWER + 2*t
        d = 2*s - m
        precision = 6 if t < 30 else 4
        assert precision <= d < s < m and d + 26 <= h-1
        assert 0 < int((H >> (d-precision)) % (1 << precision)) < (1 << precision)-1
        assert 2*h + m + 24 - 5*s + 2*precision <= -8
        assert h-1 + POWER-s + s+2*t-1 == 332_192_840 + 2*t
    assert 12 * Fraction(65, 64)**2 / 256 + Fraction(1, 1024) < Fraction(1, 16)
    print("Global order cutoff, common prefix, layer-zero suffix", s, h-1+POWER-s, s-1)


def send(child, mode, h, m, scale, chain=0, repeats=3):
    data = int(h).to_bytes((h.bit_length()+7)//8, "little")
    assert h % 6 == 5 and h.bit_length()+m <= scale <= 2*m
    child.stdin.write(f"{mode} {m} {scale} {chain} {repeats} {len(data)}\n".encode())
    child.stdin.write(data)
    child.stdin.flush()
    count = 2 if mode == "one" else 1
    for _ in range(count):
        result = child.stdout.readline().decode().strip()
        if not result:
            raise RuntimeError("Native arithmetic check failed")
        print(result)


def scaled(child):
    shared_controls()
    child.stdin.write(b"controls\n")
    child.stdin.flush()
    print(child.stdout.readline().decode().strip())
    lines, expected = labels()
    child.stdin.write(b"small\n" + lines + b"0 0\n")
    child.stdin.flush()
    direct = child.stdout.readline().decode().strip()
    print(direct)
    assert direct == expected
    print("Milliseconds for GMP, split at m, split in half")
    for limit, chain, repeats in [
            (47, 0, 9), (191, 0, 9), (631, 0, 3), (1259, 0, 3),
            (5003, 128, 3), (20011, 32, 3), (160001, 8, 3)]:
        odd = odd_lcm(limit)
        while odd % 3 == 0:
            odd //= 3
        h = odd**2 // 5
        b = h.bit_length()
        start = max(b + 64, (b * POWER) // 145_228_641) | 1
        scale = start + b + 64
        for t in ((0, 15, 31) if limit <= 191 else (31,)):
            send(child, "bench", h, start + 2*t, scale, chain, repeats)


def full(child):
    assert updated_mask()[0]
    H = interval()[0]
    assert LIMIT == offset(COUNT-1)
    common_cutoff(H)
    d = (POWER + H.bit_length() + 2*LIMIT.bit_length() + 3) // 2
    assert d <= POWER and 3 * LIMIT**2 * H < 1 << (2*d - POWER)
    print("Shared split and factor widths", d, H.bit_length()+POWER-d)
    h = H // offset(0)
    assert h.bit_length() == 145_228_639
    send(child, "one", h, POWER, POWER+h.bit_length()+64)


def main():
    if not __debug__ or argv[1:] not in ([], ["--full-step"]):
        raise SystemExit("Run with assertions and optional --full-step")
    with TemporaryDirectory() as folder:
        binary = str(Path(folder) / "fold")
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
             "-isystem", "/opt/homebrew/opt/gmp/include", "-L/opt/homebrew/opt/gmp/lib",
             str(Path(__file__).with_suffix(".cpp")), "-lgmpxx", "-lgmp", "-o", binary], check=True)
        with Popen([binary], stdin=PIPE, stdout=PIPE) as child:
            if argv[1:]:
                full(child)
            else:
                scaled(child)
            child.stdin.close()
            assert child.wait() == 0


if __name__ == "__main__":
    main()
