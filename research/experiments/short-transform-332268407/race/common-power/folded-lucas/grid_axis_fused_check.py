"""Compare the compiled fused correction with exact signed products at both scales."""
from ctypes import CDLL, c_bool, c_char_p, c_int, c_size_t, create_string_buffer
from hashlib import sha256
from pathlib import Path
from random import Random
from resource import RUSAGE_SELF, getrusage
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx
from gmpy2 import mpz

from grid_axis_fused import GOLD, K, RADIX, centered
from grid_axis_packed import CUTOFF, DEPTH, OFF, choices, multiplier, wheel
from grid_axis_window import records


def compile_correction(directory):
    path = Path(directory)/"correction.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-shared", "-fPIC", str(Path(__file__).with_name("grid_axis_fused.cpp")),
         "-o", str(path)], check=True)
    kernel = CDLL(str(path)).correction
    kernel.argtypes = [c_size_t, c_char_p, c_char_p, c_char_p, c_bool, c_char_p]
    kernel.restype = c_int

    def evaluate(v, m, n, length):
        width = 5*length//2
        magnitude = mpz(1) << (20*length-1)
        assert max(abs(v), abs(m), n) < magnitude and n > 0
        terms = 2*length
        if length == 1 << 24:
            assert n % (mpz(1) << K) == 1
            terms -= K//20-1
        assert 2*terms*(RADIX//2)**2 < GOLD
        output = create_string_buffer(width+8)
        inputs = [abs(x).to_bytes(width, "little") for x in (v, m, n)]
        status = kernel(length, *inputs, m < 0, output)
        if status:
            raise ArithmeticError(f"Correction failed with status {status}")
        return mpz.from_bytes(output.raw, "little", signed=True)
    return evaluate


def small(evaluate):
    rng = Random(2310)
    checked = 0
    for bits in range(1, 12):
        length = 1 << bits
        base = 1 << (20*length)
        edge = base//2-1
        for triple in [(edge, edge, edge), (-edge, -edge, edge),
                       (RADIX//2, -RADIX//2, 17), (0, 0, 1)]:
            v, m, n = triple
            assert (evaluate(v, m, n, length)-v*v+m*n) % (base+1) == 0
            checked += 1
        for _ in range(12):
            v = rng.randrange(-edge, edge+1)
            m = rng.randrange(-edge, edge+1)
            n = rng.randrange(1, edge+1)
            assert (evaluate(v, m, n, length)-v*v+m*n) % (base+1) == 0
            checked += 1
    print("Compiled correction checks", checked)


def full(evaluate):
    length = 1 << 24
    d = 20*length
    index = d-5-332_192_811
    assert index not in records()[:, 1]
    tag = multiplier(index, OFF, choices(DEPTH, OFF, 48))
    y = (wheel(CUTOFF)*tag) << (K//2)
    n = 1+y*y
    del y
    assert n.bit_length() == d-5
    r = (mpz(1) << d)-1
    assert 24*n < r
    # For the initial state v = 3R-a*n we already know a cancellation
    # coefficient m = -a*v mod R. This isolates the fused correction.
    a = (3*r+n//2)//n
    v = 3*r-a*n
    raw = -a*v
    adjust = (raw+r//2)//r
    m = raw-adjust*r
    del raw
    assert 2*abs(v) < n and 2*abs(m) < r
    print("Actual index, bits, a, adjustment, v and m bits", index, n.bit_length(), a,
          adjust, abs(v).bit_length(), abs(m).bit_length())
    started = process_time()
    delta = evaluate(v, m, n, length)
    elapsed = process_time()-started
    t = r+2
    twice = centered(-delta, t)
    assert twice % 2 == 0
    w = twice//2
    assert w == 3*v+adjust*n
    assert (w-9*r) % n == 0
    # Independently evaluate the integer products using GMP.
    check_start = process_time()
    exact = v*v-m*n
    assert exact == (w << d)-w
    assert centered((exact & r)-(exact >> d), t) == -2*w
    print("Compiled correction CPU seconds, exact comparison seconds", elapsed,
          process_time()-check_start)
    print("Signed w SHA256", sha256(w.to_bytes(d//8, "little", signed=True)).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    with TemporaryDirectory() as directory:
        correction = compile_correction(directory)
        small(correction)
        full(correction)
    print("Single-thread CPU seconds, peak RSS in native units",
          process_time()-started, getrusage(RUSAGE_SELF).ru_maxrss)
