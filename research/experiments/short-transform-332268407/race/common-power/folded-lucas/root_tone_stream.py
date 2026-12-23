"""Replay the harmonic projection and the low/high split used in its memory bound."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def split_checks():
    cases = exceptions = 0
    for m, k in ((6, 5), (9, 11)):
        n = (k << m)-1
        for bits in (2, m//2, m):
            H = 1 << bits
            for j in range(1, 17):
                scale = j*j
                bad = 0
                for top in range((n+1)//H):
                    q = top*H*scale//n
                    if q != ((top*H+H-1)*scale)//n:
                        bad += 1
                        continue
                    for lo in range(H):
                        carry, low = divmod(scale*lo+q, H)
                        high = scale*top+carry-q*k*(1 << (m-bits))
                        assert low+H*high == (scale*(lo+top*H)) % n
                        assert carry <= scale and q < scale
                        cases += 1
                assert bad <= scale
                exceptions += bad
    assert 2*83_048_128+94 <= 166_096_419
    assert 20+2-41_524_064+83_040_000//2 < -4001
    assert 128*(43+64*1024*8) <= 83_040_000
    assert 1024*(43+80_000) <= 83_040_000
    assert 32+83_048_128-332_192_838 < -4001
    return cases, exceptions


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--sample"]):
        raise SystemExit("enable assertions, --sample for a full-size timing")
    print("Split checks and flagged blocks", split_checks())
    here = Path(__file__).resolve().parent
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"tone"
        args = ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra"]
        prefix = Path("/opt/homebrew/opt/gmp")
        if prefix.is_dir():
            args.extend(["-isystem", str(prefix/"include"), "-L"+str(prefix/"lib")])
        subprocess.run([*args, here/"root_tone_stream.cpp", "-lgmpxx", "-lgmp", "-o", exe],
                       check=True)
        output = subprocess.check_output([exe, *sys.argv[1:]], text=True)
        lines = output.splitlines()
        assert lines[0] == "checks 8192 fallbacks 1664"
        if sys.argv[1:]:
            assert len(lines[1]) == 128 and set(lines[1]) == {"0", "1"}
            k, m, count, fallback, digest, seconds = lines[2].split()
            assert (int(k), int(m), int(count), int(fallback)) == (1073741843, 332192808, 128, 0)
            assert int(digest) == 16594256214067543401
            assert float(seconds) > 0
        print(output.strip())


if __name__ == "__main__":
    main()
