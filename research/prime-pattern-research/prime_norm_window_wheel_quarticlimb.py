"""Compare old and aligned 64-bit fields on short and longer dependent chains."""

from argparse import ArgumentParser
from itertools import permutations
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticdevice as gpu
import prime_norm_window_wheel_quarticinner as inner


ARMS = ("control", "aligned", "limb")
CHAIN_HASHES = {
    1: "be386b085baaf4d052753717c97453cf802ef3ba6f741d1474ba17a6da2f3b04",
    2: "59b9e61f739900a0fe722183ebabc3ae534b9d7d0010f02b06cb7e0b7a064c22",
    96: "6af11ce7116a2b67a0ffddfd88097904d54b3ff621464a09f01bc2a52d66522a",
}
RESOURCES = (
    ("outer_forward", 128), ("outer_inverse", 128), ("cubic_project", 256),
    ("cubic_interpolate", 256), ("inner_two", 128), ("lift", 256),
)

# Positive field triples from quarticlimbfields. The negative pair is unused.
FIELDS = (
    (18446732060686024703, (3269391102147763382, 1538011850987954185),
     (5875862371610804660, 8727536709246057892, 9228117668544614692, 13061947371970572161)),
    (18446694720240353279, (1142510777736983282, 3902658507116593730),
     (1248485230774392711, 9062360932570234122, 9863953303282832061, 16718589973853247663)),
)
CONFIRM_FIELDS = (
    (18446720090612170751, (8849773433670240471, 8760580813352695002),
     (13988987692003113314, 1605593172130566538, 1589554020270818500, 1262585206207672400)),
    (18446717797099634687, (13164228582026839025, 17231416459128606484),
     (15810224184953375419, 9877729956275237513, 7690090495397652016, 3515390957573004427)),
)


def params(confirm=False, chain=False):
    confirm = confirm or chain
    reference = inner.params(confirm)
    ordinary = gpu.FIELDS if confirm else inner.FIELDS
    a, t, v = (gpu.A, -1, 1) if confirm else (inner.A, inner.T, inner.V)
    pair = CONFIRM_FIELDS if confirm else FIELDS
    gpu.check(len({p for p, _, _ in (*ordinary, *pair)}) == 6, "field collision")
    # The v=-72 fixture is the more demanding one. The full independent
    # width audit also verifies each input using its own taps.
    inner.check_capacity(pair[0][0]*pair[1][0])
    aligned = "\n".join(gpu.field(i, *row, t, v, a, limb=i >= 2)
                        for i, row in enumerate((*ordinary[:2], *pair)))
    return f"#if QUARTIC_LIMB == 0\n{reference}\n#else\n{aligned}\n#endif\n"


def expected(confirm=False, chain=False):
    if chain:
        return {f"{arm}{step}": CHAIN_HASHES[step] for arm in ARMS for step in inner.CHAIN_CHECKPOINTS}
    hashes = gpu.CONFIRM_HASHES if confirm else inner.HASHES
    return {f"{arm}{step}": hashes[step] for arm in ARMS for step in inner.CHECKPOINTS}


def validate(log, confirm=False, chain=False):
    lines = iter(log.splitlines())
    exponent = gpu.A if confirm or chain else inner.A
    for _ in ARMS:
        inner.validate_setup(lines, exponent, RESOURCES)
    forward = list(permutations(range(len(ARMS))))
    orders = forward+forward[::-1]
    if not chain:
        orders += forward
    checkpoints = inner.CHAIN_CHECKPOINTS if chain else inner.CHECKPOINTS
    rows = inner.validate_timing(lines, ARMS, orders, steps=checkpoints[-1])
    inner.contrast(rows, 2, ARMS, base=1)
    return rows


def host_check(confirm=False, chain=False):
    # Use the identical generated header and translation units as the GPU.
    from prime_norm_window_wheel_quartict4 import package, PREFIX

    sources, hashes, _ = package(limb=True, confirm=confirm, chain=chain)
    flags = gpu.flags(outer=True, confirm=confirm or chain)
    if chain:
        flags.append("-DQUARTIC_CHAIN")
    with TemporaryDirectory(prefix="quartic-limb-host-") as tmp:
        folder = Path(tmp)
        for name, body in sources.items():
            (folder/name).write_text(body)
        for arm in ARMS:
            program = folder/arm
            run(["clang++", "-x", "c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                 "-DQUARTIC_HOST_TEST", "-DQUARTIC_INNER", *flags, "-I", Path(__file__).parent,
                 folder/(PREFIX+arm+".cu"), "-o", program], check=True)
            with Popen([program], stdout=PIPE) as child:
                digest = inner.digit_digest(child.stdout, arm)
                gpu.check(not child.stdout.read(1) and child.wait() == 0, "host replay failed")
                gpu.check(digest == hashes[arm+"1"], f"host {arm} mismatch")
            print("Host first square matched GMP", arm, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--confirm", action="store_true", help="use the v=1 fixture")
    parser.add_argument("--chain", action="store_true", help="use 96 mixed steps and a new v=1 seed")
    parser.add_argument("--reference", action="store_true", help="regenerate the 96-step GMP digests")
    parser.add_argument("--host", action="store_true", help="replay one step per arm")
    args = parser.parse_args()
    if args.reference and not args.chain:
        parser.error("--reference requires --chain")
    print("parameter bytes", len(params(args.confirm, args.chain)))
    if args.reference:
        actual = inner.reference(chain=True)
        print("GMP SHA256", actual)
        gpu.check(actual == CHAIN_HASHES, "longer reference hashes changed")
    if args.host:
        host_check(args.confirm, args.chain)
