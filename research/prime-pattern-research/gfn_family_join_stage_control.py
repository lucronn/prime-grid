"""Bind the five ordinary-verified B images to the original mixed timing script."""

from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path


TRIAL = Path(__file__).with_name("gfn_family_join_warm.txt")
LOG_SHA256 = "aa0a583680134a05dadc739ba89dcfc5f344b22f29ca853656bd148a162ed0c3"
MANIFEST = "60b526022a53ec73f8b6d4a5c2f4c16b444372c8bf62d91d0bfc817bd1344342"
RADIX = 4*596_303_557_241**4
ENDS = (28, 1612, 3196, 4780, 6364)
EXPECTED = (
    "CANONICAL B 28 dedb08e4bbb95aecbc5a2bafecca3566b6c4e12c20977b2db3f5fd79d34400b8 880e19c88a906b2866996dad9dcf421ca6a6fb210b6a9cc66d728b4fe23839aa",
    "CANONICAL B 1612 acf79f15de1add8666bc14506086503a88c73423daa3b8f3bcc4b3ddb0c82c38 3a0ba6022c763b9ba89197c391002d89d9f753290e40368d695e01c6fedf17eb",
    "CANONICAL B 3196 f96e0ee8e39dd703a39fee5201d810104933da94b27f63fa6f2053805733302a 5c25eae910f3f6d678c747d9f3da100926422527941feaa00de5226068050831",
    "CANONICAL B 4780 cd23b42957581b8ab4f6779e2175ec4cac34814311d1a9409421989144e54ca7 734a3bb01e161d34335c990952425c157867e377c3661b973818f05eb56bd30e",
    "CANONICAL B 6364 f574f7f2712ca1ab39cf84de1484bba253c5cdf42e5453c65d0bd3f0d114d856 fdc9d8f467bd3a027d37f219a24d67985567bd24afd0f03ad9655ecccafd4c28",
)


def _check_log(raw):
    from gfn_family_join_warm_score import assess

    # The original scorer checks all nine ordinary comparisons, the redraws,
    # the K reference and the uniqueness of all ten B half images.
    with redirect_stdout(None):
        canonical = assess(raw.decode("ascii"))["canonical"]
    if canonical != EXPECTED or tuple(int(line.split()[2]) for line in canonical) != ENDS:
        raise ValueError("unexpected B checkpoints")
    if sha256(raw).hexdigest() != LOG_SHA256:
        raise ValueError("public mixed trial changed")
    return canonical


def _check_input(data):
    import gfn_discovery_rotated_checkpoint as cp
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_parity_schedule import initializer

    # The timing experiment used the d=484 control prefix on the B radix.
    marker = "using timing::U;\n"
    bits = check_header(data["incumbent.h"].rsplit(marker, 1)[1])
    body, schedule = data["fourth.h"].rsplit(marker, 1)
    plan = cp.plan(RADIX)
    if body.count(cp.constants(plan).replace("#pragma once", "")) != 1:
        raise ValueError("unexpected proposal radix, fields or scaling")
    digit = -3*plan.s
    words = [digit*scale % q for q, _, _, scale in plan.fields]
    expected = f"""
constexpr char exponent_bits[] = "{bits}";
constexpr U witness[] = {initializer(words)};
constexpr uint8_t witness_parity = {digit & 1};
"""
    if schedule != expected or len(bits) != ENDS[-1]+1:
        raise ValueError("unexpected proposal witness or bit script")


def verify(data):
    """Check an unmodified gfn_family_join_warm.Trial.payload() before staging."""
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    from gfn_discovery_match_t4 import manifest

    _check_input(data)
    if manifest(data) != MANIFEST:
        raise ValueError("original warm source manifest changed")
    return _check_log(TRIAL.read_bytes())


def self_test(data):
    """Exercise each binding independently, including coherent redraw damage."""
    verify(data)

    def reject(check, value):
        try:
            check(value)
        except ValueError:
            return
        raise AssertionError("accepted modified warm trial or input")

    raw = TRIAL.read_bytes()
    # A plausible one-MHz change passes the parser but breaks the log pin.
    reject(_check_log, raw.replace(b"SENSOR 0 0 1230", b"SENSOR 0 0 1231"))
    line = EXPECTED[1].encode()
    low, high = line.split()[-2:]
    swapped = line.replace(low+b" "+high, high+b" "+low)
    reject(_check_log, raw.replace(line, swapped, 1))
    reject(_check_log, raw.replace(line, swapped))
    source = data["fourth.h"]
    marker = 'constexpr char exponent_bits[] = "'
    changed = source.replace(marker+"1", marker+"0")
    reject(_check_input, {**data, "fourth.h": changed})
    parity = source.replace("witness_parity = 1;", "witness_parity = 0;")
    reject(_check_input, {**data, "fourth.h": parity})
    reject(_check_input, {**data, "fourth.h": source.replace(str(RADIX), "0")})
    reject(verify, {**data, "fourth.h": "\n"+source})
