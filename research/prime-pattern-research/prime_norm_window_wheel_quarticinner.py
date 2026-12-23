"""Fixed inner-transform T4 trial, signed field parameters and GMP oracle."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isfinite
from pathlib import Path
from statistics import mean, median
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
import sys

import prime_norm_window_wheel_quarticdevice as gpu


A = 83_052_291
T = 1
V = -72
ARMS = ("control", "six", "split", "two")
CHECKPOINTS = (1, 2, 16)
CHAIN_CHECKPOINTS = (1, 2, 96)
RESOURCES = (
    ("row", 64), ("outer_forward", 128), ("outer_inverse", 128),
    ("layout_project", 192), ("layout_interpolate", 192), ("trace_center", 128),
    ("cubic_project", 256), ("cubic_interpolate", 256),
    ("inner_six", 384), ("inner_split", 128), ("inner_two", 128), ("lift", 256),
)

# quarticfull.catalog(JOINT_ORDER, (V,)) with the negative twists first.
FIELDS = (
    (18446744016365027327, (9641391623271989887, 13943002700478184294),
     (358704035603688239, 8405466826410749211, 10032806953180551286, 18096510217535065917)),
    (18446743947030036479, (15762039778690549825, 10886754062122363852),
     (908197731558342846, 6845880576906390861, 12861211196234567244, 16278198389360772006)),
    (18446744033068843007, (15796819538261135812, 456125777316436977),
     (4280221113088171500, 6818217195792799116, 9702797900678242411, 16092251856578472986)),
    (18446744016421650431, (2786574345546181901, 3036111706628881688),
     (210673426003500368, 1295069892925389573, 4457694816685682709, 12483305880807077780)),
)

HASHES = {
    1: "e6570bd971887a55c5c0cb999b08ea754608f543da13b144ee5864e101a71492",
    2: "a36373ef54d83fe1f96e522ce185029fa317c04d39e7114e458bbb44e37df539",
    16: "b9f3c5f1f0586326d0a3750b23d3be311cff90dec851e4015ba0c40fe358380e",
}


def height(n):
    exponent, tail = divmod(2*A, n)
    return (n+tail) << (exponent-1)


def check_capacity(capacity):
    # For V=-72, the third native row attains all three maxima from
    # quarticwide.bounds_for(V, IDENTITY). Use the rational form of
    # quarticmix.range_test for six independent threshold bits at h=80.
    sign, squared, directional = 221, 15557, 26359
    eps = Fraction(1, 128)
    eta = Fraction(1, 1 << 52)
    rho = Fraction(2, gpu.N)
    half = 8*80*rho*(1+eps**2)/3
    allowance = 4*eps**2+8*rho+4*(2*eta+eta**2)+half
    variance = Fraction(9*80, 2*gpu.N)*(squared+8*eps**2*directional)
    gap = Fraction(capacity, height(gpu.N))-sign*allowance
    gpu.check(gap > 0 and gap**2 > (sign*half)**2+variance, "short CRT capacity")
    gpu.check(sign*height(108 << 14) < capacity, "wide CRT capacity")


def params(confirm=False):
    if confirm:
        return gpu.params(outer=True, confirm=True)
    gpu.check(len({p for p, _, _ in FIELDS}) == 4, "expected four distinct moduli")
    for i in (0, 2):
        check_capacity(FIELDS[i][0]*FIELDS[i+1][0])
    return "\n".join(gpu.field(i, *row, t=T, v=V, exponent=A)
                     for i, row in enumerate(FIELDS))


def expected(confirm=False):
    hashes = gpu.CONFIRM_HASHES if confirm else HASHES
    return {f"{arm}{step}": hashes[step] for arm in ARMS for step in CHECKPOINTS}


def digit_digest(stream, label):
    """Read one complete balanced digit array and its signed top trit."""
    gpu.check(sys.byteorder == "little", "checkpoints require little-endian integers")
    digest = sha256()
    remaining = 4*gpu.N*8+4
    while remaining:
        data = stream.read(min(remaining, 1 << 20))
        gpu.check(data, f"short checkpoint at {label}")
        digest.update(data)
        remaining -= len(data)
    return digest.hexdigest()


def reference(*, chain=False):
    source = Path(__file__).with_name("prime_norm_window_wheel_quarticdeviceref.cpp")
    gmp = Path("/opt/homebrew/opt/gmp")
    flags = ["-DQUARTIC_CONFIRM", "-DQUARTIC_CHAIN"] if chain else []
    with TemporaryDirectory(prefix="quartic-inner-") as tmp:
        program = Path(tmp)/"oracle"
        run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
             "-DQUARTIC_INNER", *flags, "-I", gmp/"include", source,
             "-L", gmp/"lib", "-lgmp", "-o", program], check=True)
        hashes = {}
        with Popen([program], stdout=PIPE) as child:
            for step in CHAIN_CHECKPOINTS if chain else CHECKPOINTS:
                hashes[step] = digit_digest(child.stdout, f"GMP step {step}")
            gpu.check(not child.stdout.read(1) and child.wait() == 0, "reference failed")
    return hashes


def host_check(confirm=False):
    flags = gpu.flags(outer=True, confirm=confirm)
    hashes = expected(confirm)
    with TemporaryDirectory(prefix="quartic-inner-host-") as tmp:
        folder = Path(tmp)
        (folder/"prime_norm_window_wheel_quarticdeviceparams.hpp").write_text(params(confirm))
        program = folder/"host"
        run(["clang++", "-x", "c++", "-std=c++17", "-O3", "-Wall", "-Wextra",
             "-DQUARTIC_HOST_TEST", "-DQUARTIC_INNER", *flags,
             "-I", folder, Path(gpu.__file__).with_suffix(".cu"), "-o", program], check=True)
        with Popen([program], stdout=PIPE) as child:
            for arm in ARMS:
                digest = digit_digest(child.stdout, arm)
                gpu.check(digest == hashes[f"{arm}1"], f"host {arm} mismatch")
                print("Host first square matched GMP", arm, flush=True)
            gpu.check(not child.stdout.read(1) and child.wait() == 0, "host replay failed")


def contrast(rows, arm, labels=ARMS, base=0):
    """Price the variant against its control within balanced visit groups."""
    first = []
    last = []
    for row in rows:
        order = list(row)
        if order.index(base) < order.index(arm):
            first.append(row)
        else:
            last.append(row)
    half = len(rows)//2
    gpu.check(len(first) == len(last) == half, "unbalanced control leads")
    paired = median(row[arm]/row[base] for row in rows)
    ratios = [paired]
    label = labels[arm] if base == 0 else f"{labels[arm]} vs {labels[base]}"
    groups = (("pooled", rows), ("first half", rows[:half]), ("second half", rows[half:]),
              (labels[base]+" first", first), (labels[base]+" last", last))
    for name, group in groups:
        ratio = sum(row[arm] for row in group)/sum(row[base] for row in group)
        ratios.append(ratio)
        wins = sum(row[arm] < row[base] for row in group)
        print(label, name, f"ratio {ratio:.8f} saving {1-ratio:.4%} wins {wins}/{len(group)}")
    direction = "mixed"
    if max(ratios) < 1:
        direction = "faster"
    elif min(ratios) > 1:
        direction = "slower"
    print(label, f"paired median ratio {paired:.8f} saving {1-paired:.4%}", direction)
    return direction


def validate_setup(lines, exponent, resources):
    gpu.check(next(lines, "") == f"DEVICE Tesla T4 7 5 {exponent} {4*gpu.N}", "inner device or dimensions")
    for name, required in resources:
        fields = next(lines, "").split()
        gpu.check(fields[:2] == ["RESOURCE", name] and len(fields) == 6, f"kernel order at {name}")
        regs, local, shared, threads = map(int, fields[2:])
        gpu.check(regs > 0 and min(local, shared) >= 0 and threads >= required,
                  f"invalid resource limits for {name}")
    for tag in ("SETUP", "CHECKS"):
        fields = next(lines, "").split()
        gpu.check(len(fields) == 2 and fields[0] == tag and 0 < float(fields[1]) < 100, tag)


def validate_timing(lines, labels, orders, *, steps=CHECKPOINTS[-1]):
    clocks = [[] for _ in labels]
    memory = set()
    rows = []
    for index, order in enumerate(orders):
        row = {}
        for arm in order:
            fields = next(lines, "").split()
            prefix = ["TIME", str(index), str(arm), str(steps)]
            gpu.check(len(fields) == 8 and fields[:4] == prefix, "inner visit order")
            ms = float(fields[4])/steps
            before, after, mem = map(int, fields[5:])
            gpu.check(isfinite(ms) and ms > 0 and min(before, after, mem) > 0, "invalid timing")
            row[arm] = ms
            clocks[arm].extend((before, after))
            memory.add(mem)
        rows.append(row)

    stages = []
    for arm in range(len(labels)):
        fields = next(lines, "").split()
        gpu.check(len(fields) == 9 and fields[:2] == ["STAGES", str(arm)], "inner stage order")
        times = list(map(float, fields[2:]))
        gpu.check(all(isfinite(ms) and ms > 0 for ms in times), "invalid stage time")
        stages.append(times)
    gpu.check(list(lines) == ["DONE"], "incomplete or extra inner timing data")
    print("Memory MHz", sorted(memory))
    for arm, name in enumerate(labels):
        values = [row[arm] for row in rows]
        print(name, "mean and median ms", round(mean(values), 8), round(median(values), 8),
              "SM MHz mean and range", round(mean(clocks[arm]), 2), min(clocks[arm]), max(clocks[arm]))
        print(name, "recode, project, forward, middle, inverse, interpolate, carry ms", *stages[arm])
    for arm in range(1, len(labels)):
        contrast(rows, arm, labels)
    return rows


def validate(log, confirm=False):
    """Validate a complete T4 receipt and return per-square times in milliseconds."""
    lines = iter(log.splitlines())
    validate_setup(lines, gpu.A if confirm else A, RESOURCES)
    # Explicit Williams orders independent of the CUDA driver's index arithmetic.
    forward = [(0, 1, 3, 2), (1, 2, 0, 3), (2, 3, 1, 0), (3, 0, 2, 1)]
    orders = (forward+[order[::-1] for order in forward])*2
    return validate_timing(lines, ARMS, orders)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--confirm", action="store_true", help="use the independent v=1 fixture")
    parser.add_argument("--reference", action="store_true", help="regenerate and check the GMP digests")
    parser.add_argument("--host", action="store_true", help="check each host first square against GMP")
    args = parser.parse_args()
    print("parameter bytes", len(params(args.confirm)))
    if args.reference:
        actual = gpu.reference(outer=True, confirm=True) if args.confirm else reference()
        print("GMP SHA256", actual)
        gpu.check(actual == (gpu.CONFIRM_HASHES if args.confirm else HASHES), "inner reference hashes changed")
    if args.host:
        host_check(args.confirm)
