"""Check and compare three inverse transforms on target-size, degree-eight terminals."""

from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_family_four_sign_host import FIELDS, invoke


def run(binary, check):
    data = " ".join(map(str, FIELDS))+"\n"
    source = Path(__file__).with_suffix(".cpp")
    *rows, final = invoke(source, binary, data, check)
    name, cases, words, ticks, storage = final.split()
    sizes = [2**i for i in range(6, 15)]
    if not check:
        sizes.append(2**21)
    assert name == "checked" and int(cases) == len(sizes)*44 and int(words) == 88*sum(sizes)
    assert not check or not rows
    print("UBSan" if check else "Optimized", "cases, checked words, extra table bytes",
          cases, words, storage)
    return rows, int(ticks)


def report(rows, ticks):
    tests = list(product((FIELDS[0], FIELDS[-1]), (1, -1), (1, 2)))
    samples = {}
    for row in rows:
        kind, *values = row.split()
        q, sign, k, trial, arm, cpu, wall = map(int, values)
        key = (q, sign, k), trial, arm
        assert kind == "time" and key not in samples and min(cpu, wall) > 0
        samples[key] = cpu, wall
    assert set(samples) == set(product(tests, range(6), range(3)))
    print("Deferred / immediate and deferred / plain, CPU then wall")
    for subset in [[case] for case in tests]+[tests]:
        selected = list(product(subset, range(6)))
        totals = [[sum(samples[case, trial, arm][clock] for case, trial in selected)
                   for arm in range(3)] for clock in range(2)]
        ratios = [value for plain, immediate, deferred in totals
                  for value in (deferred/immediate, deferred/plain)]
        print(subset[0] if len(subset) == 1 else "pooled", *(f"{r:.6f}" for r in ratios))
        if len(subset) == 1:
            continue
        print("Seconds plain, immediate, deferred", *(f"{v/ticks:.6f}" for v in totals[0]))
        margin = 1_540_626/1_522_712-1
        for clock, name in enumerate(("CPU", "wall")):
            wins = sum(samples[case, trial, 2][clock] < samples[case, trial, 1][clock]
                       for case, trial in selected)
            premium = ratios[2*clock+1]-1
            threshold = 1 if premium <= margin else margin/premium
            print(name, "deferred wins over immediate, max inverse share", wins, f"{threshold:.7f}")


def main():
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"unit"
        run(binary, True)
        report(*run(binary, False))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
