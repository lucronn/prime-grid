"""Equal-check comparison of the resident 11M and exactly corrected 10M plans."""

from pathlib import Path
import re
from statistics import mean, median

from mersenne_crossover_t4 import FIRST, INITIAL, LEADS, SPACING, crossover_driver, parse, totals
from mersenne_direct_t4 import EXPONENT as PREVIOUS
from mersenne_native_guard import _replace
from mersenne_proof_power import DAY, proof_points, service


EXPONENT = 371_326_717
CONFIGS = ((11, 0, 2, 0), (10, 0, 2, 0))
VISIT = 1
END = INITIAL + FIRST + len(LEADS)*VISIT*SPACING
REGISTERS = ("seed-30.bin", "multiply-30.bin", f"residue-{INITIAL+FIRST+SPACING}.bin",
             f"residue-{END}.bin", f"acc0-{END}.bin")
REPORT_SHA256 = "d2723b071678b157b3a99ac389d02a42c7e99518c2f30d3da618f2f783062bac"


def lane_driver(source, src, direct):
    from mersenne_lane_host import patch_host
    from mersenne_lane_patch import patch_carry

    patch_carry(src)
    patch_host(src)
    direct = _replace(direct, f"exponent == {PREVIOUS}", f"exponent == {EXPONENT}")
    controls = Path(__file__).with_name("mersenne_lane_controls.hpp").read_text()
    return crossover_driver(source, direct, configs=CONFIGS, visit=VISIT, controls=controls)


def project(data, pairs):
    # Both plans execute a single ordinary Gerbicz comparison. Neither needs
    # the triple-check construction's additional terminal unit test.
    spans = [totals(data, i, projected=True, pairs=pairs, exponent=EXPONENT, visit=VISIT,
                    skip_checkpoint=True)
             for i in range(2)]
    points = proof_points(EXPONENT, 10)
    odd = 10-((EXPONENT-1) % 1024).bit_count()
    reference = mean(data[1][0][j][0] for j in pairs) / (SPACING*1000)
    proof, replay = service(10, (points[0], 1013, odd), 0, reference, .7898870833)
    common = proof+replay + 11*(196.405363191-180)
    days = [(1024*span/1000 + common)/DAY for span in spans]
    print(f"projected span seconds {spans[0]/1000:.5f} vs {spans[1]/1000:.5f}, "
          f"saving {1-spans[1]/spans[0]:.5%}")
    print(f"projected serial days {days[0]:.5f} vs {days[1]:.5f}, "
          f"saving {1-days[1]/days[0]:.5%}, ratio {days[0]/days[1]:.6f}")


def verify_lane(report):
    trial, = report["trials"]
    if trial["mode"] != "direct" or trial["size"] != 11 or trial["guard"]:
        raise ValueError("wrong resident plan")
    hashes = report["direct_hashes"]
    if (set(hashes) != set(REGISTERS) or len(set(hashes.values())) != len(REGISTERS)
            or not all(re.fullmatch("[0-9a-f]{64}", value) for value in hashes.values())):
        raise ValueError("missing or repeated checkpoints")
    log = trial["log"]
    if log.splitlines().count("PASS M19 controls") != 1:
        raise ValueError("missing adversarial controls")
    data = parse(log, exponent=EXPONENT, configs=CONFIGS, visit=VISIT, ordinary_only=True)
    starts, blocks, visits, reads, checks = data
    print("PASS GMP seeds and product, M19 controls, both checkpoints, J0 and both ordinary checks")
    for line in log.splitlines():
        if re.match(r"KERNEL \d carry ", line):
            print(line)
    for i, name in enumerate(("11M", "10M+M19")):
        clocks = [hz for row in blocks[i] for hz in row[2:10]]
        print(f"{name} main {mean(row[0] for row in blocks[i])/SPACING:.6f} ms, "
              f"SM {mean(clocks):.2f} ({min(clocks)}-{max(clocks)}), "
              f"memory {sorted(set(row[10] for row in blocks[i]))} MHz")
        print("active s for setup, visits, terminal, checking",
              *(f"{v/1000:.5f}" for v in (sum(starts[i]), sum(visits[i]), reads[i], sum(checks[i][0]))))
    differences = [1-b/a for a, b in zip(*visits, strict=True)]
    print("visit savings", *(f"{value:.4%}" for value in differences))
    print("median", f"{median(differences):.4%}", "wins", sum(v > 0 for v in differences))
    ordinary, corrected = (totals(data, i)/1000 for i in (0, 1))
    print(f"measured active {END-INITIAL} steps {ordinary:.5f} vs {corrected:.5f} s, "
          f"saving {1-corrected/ordinary:.5%}, ratio {ordinary/corrected:.6f}")
    for pairs in (range(8), range(4), range(4, 8),
                  [k for k, lead in enumerate(LEADS) if lead == 0],
                  [k for k, lead in enumerate(LEADS) if lead == 1]):
        a, b = [sum(row[k] for k in pairs) for row in visits]
        print(f"pairs {list(pairs)} measured visit saving {1-b/a:.5%}")
        project(data, pairs)
    return data
