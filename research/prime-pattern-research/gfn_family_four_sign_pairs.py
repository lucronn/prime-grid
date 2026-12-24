"""Compare the base and combined methods on paired, resident input states."""

from itertools import product
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from gfn_family_four_sign_fused import check_tables
from gfn_family_four_sign_host import invoke
from gfn_family_four_sign_match import inputs


def measure(binary, data, check):
    header, *rows = invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    tag, ticks, size = header.split()
    assert tag == "clock" and int(size) == (256 if check else 2**21)
    samples = {}
    for row in rows:
        tag, *fields = row.split()
        k, scalar, index, first, *times = map(int, fields)
        key = k, scalar, index
        assert tag == "pair" and key not in samples and first == (index+scalar) % 2
        assert len(times) == 4 and min(times) > 0
        samples[key] = times
        if not check:
            print(row)
    assert set(samples) == set(product(range(3), range(2), range(10)))
    print("Matched pairs including warmup", size, len(samples))
    if check:
        return
    passed = True
    for clock, offset, divisor in (("CPU", 0, int(ticks)), ("wall", 2, 10**9)):
        for family in ("signed", "scalar", "pooled"):
            for order in ("Base-first", "All-first", "both"):
                pairs = []
                for (_, scalar, index), times in samples.items():
                    if index < 2 or family not in ("pooled", ("signed", "scalar")[scalar]):
                        continue
                    first = (index+scalar) % 2
                    if order in ("both", ("Base-first", "All-first")[first]):
                        pairs.append(times[offset:offset+2])
                base, all_cost = (sum(col)/divisor for col in zip(*pairs, strict=True))
                savings = [100*(a-b)/a for a, b in pairs]
                wins = sum(s > 0 for s in savings)
                if family != "pooled":
                    if order == "both":
                        passed &= wins >= 17
                    else:
                        passed &= all_cost < base
                print(clock, family, order, len(pairs), f"{base:.6f}", f"{all_cost:.6f}",
                      f"{100*(1-all_cost/base):.4f}", f"{median(savings):.4f}", wins)
    print("Resident improvement criterion", passed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable arithmetic checks")
    check_tables()
    data = inputs(False)
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"pairs"
        measure(binary, data, True)
        measure(binary, data, False)
