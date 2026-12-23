"""Build and check the scalar and four-lane Proth kernels."""
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        flags = check_output(["rtk", "proxy", "pkg-config", "--cflags", "--libs", "gmpxx"],
                             text=True).split()
        executable = directory+"/cluster"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-mcpu=native", "-Wall", "-Wextra",
             "-Wno-deprecated-literal-operator",
             "grid_parallel_cluster.cpp", *flags, "-o", executable], check=True)
        result = check_output(["rtk", "proxy", executable], text=True)
    print("m, k_min, repeats, GMP ms, scalar ms, grouped ms, speed, outcomes")
    rows = result.splitlines()
    assert len(rows) == 10
    for line in rows[:6]:
        print(line)
        fields = line.split()
        m, start = map(int, fields[:2])
        outcomes = list(map(int, fields[-4:]))
        assert outcomes == [int(fmpz(1+((start+6*i) << m)).is_prime()) for i in range(4)]
    print("middle m, rounds, GMP ms, scalar ms, grouped ms, GMP folded ms, speed")
    for line in rows[6:]:
        assert line.startswith("middle ")
        print(line)
