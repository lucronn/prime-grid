"""Build the independent shift-44 census and digest each live board in order."""

from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory


def census(binary):
    bitmap = bytearray(2766**2)
    with Popen([binary], stdout=PIPE) as proc:
        print("bits primes hits first live x_min x_max x_over x_excess "
              "y_min y_max y_over y_excess sha256")
        for bits in (32, 36, 38, 39, 40):
            line = proc.stdout.readline().decode().strip()
            row = [int(field) for field in line.split()]
            assert len(row) == 13 and row[0] == bits
            if bits == 32:
                assert row[1:7] == [44, 1050846, 985947, 6664809, 2349, 2462]
                assert row[9:11] == [2352, 2465]
            if bits == 40:
                assert row[1] == 9748
            count = proc.stdout.readinto(bitmap)
            assert count == len(bitmap)
            assert bitmap.count(0) == row[3] and bitmap.count(1) == row[4]
            print(line, sha256(bitmap).hexdigest())
        assert proc.stdout.read(1) == b"" and proc.wait() == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census assertions")
    with TemporaryDirectory() as directory:
        target = Path(directory) / "rows"
        run(["clang++", "-std=c++17", "-O3", "-mcpu=native", "-ffp-contract=off",
             "-fno-math-errno", Path(__file__).with_suffix(".cpp"), "-o", target],
            check=True)
        census(target)
