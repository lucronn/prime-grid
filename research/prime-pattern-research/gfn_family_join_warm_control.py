"""Replay the five confirmed d=484 compact images in the rotated timing harness."""

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).parent
RADIX = 535255573885629324128182618837934620010063331812
# The first comparison generated canonical halves from ordinary-verified states.
# The second used an independent six-plane lift on every live and restored image.
EXPECTED = (
    "CANONICAL 28 82ee0295cdffa7fe594af4b84f2568a8e0866b1f317cd454f239d9c049b3adcb 97bbb48fe00797e31d2410d99eba41d22222766a746f02330086053d6624b480",
    "CANONICAL 1612 c58744a112e9adf725e7353a0a59d4cc9126f1ea8a365a8929019dd136cda4f6 76dd0aa63f2345e726c58947ffc2411836bee20b4d68b481d8be87d038cddc6c",
    "CANONICAL 3196 4e43d2b53bc3e096613fa6ca077c2da2201895d1d9b13d985463bda82ef722bc 4dc64a3d9189eefda6735c067fc6a82f85f2d5f08e564f011be1ca51e4b465d7",
    "CANONICAL 4780 34f80581b2a3f20d7fce8afce0539725fbb6c2d31f2d5ceb9132367e626825d7 9760beb4beddd722dcc207daeb386b124759480a2617c48a3e0ccfbcaebec239",
    "CANONICAL 6364 83208b3e8f81f2de4279af936ffed20c9a0ff5a3e465ed09bad4e1a9b3cb5384 64b8f826f90ee980e9cfaa2b4b4211cbc38749ee07c0aebe18d4efee0b9f07cd",
)

RECEIPTS = (
    ("connected", "9a92e567d4394ca3adaa5c6e79f47597",
     "ce09f2d6eb1cab254d01dc3eef394052c0cd4d1ac605495a80c77613f201aee6"),
    ("confirm", "7f0d662141174b4da4ec87ce3ea8082b",
     "e3d3c71f4796d4a1e4c16bfa3e722c3a733221657185678c8918b1683d202a90"),
)
SCHEDULE = "e45e70e16f2a7add3a80150c5a4fe91c662d001557deeb6126520d4fc676a71f"
CONSTANTS = "d7c409955b3089f1fcab60553226f93baf94eecae6a06eb8fbd4fc74228a2559"
WARM = "gfn_discovery_match_warm.h"
LIFT = "gfn_family_column_lift.cuh"
PINS = {
    WARM: "f63d81386d2a81a176ef32b8e76700c24062a80d27f581172985a94df13cce52",
    LIFT: "a45e3f6b8eafea8136065b80b5f96e8fb9a3918b61171f4c12854c70c948bbee",
    "gfn_discovery_ordinary_compare.h": "06fe91d358845056f8c5514bcc9ce9e165ebef46b608a37ef10b487c5d4bb0f8",
}


def verify_archives(race):
    """Check the original end states and all redraws in the independent lift."""
    if not __debug__:
        raise RuntimeError("Enable archive checks")
    for kind, attempt, digest in RECEIPTS:
        path = race/("cuda-gfn-family-column-"+kind)/attempt/"report.json"
        raw = path.read_bytes()
        assert sha256(raw).hexdigest() == digest
        report = json.loads(raw)
        assert report["attempt"] == attempt and report["trial_exit"] == 0
        source = report["source"]
        assert source["parity_schedule.h"] == SCHEDULE
        assert source["gfn_discovery_ordinary_constants.h"] == CONSTANTS
        lines = report["trial"].splitlines()
        if kind == "connected":
            assert lines[-6:] == [*EXPECTED, "PASS COLUMN CONNECTED"]
        else:
            assert all(source[name] == value for name, value in PINS.items())
            expanded = [EXPECTED[0]]*2 + [line for line in EXPECTED[1:] for _ in range(4)]
            assert lines[-19:] == [*expanded, "PASS COLUMN CONFIRM"]


def check(data):
    """Prove that the zero-multiplier control describes the archived X/484."""
    if not __debug__:
        raise RuntimeError("Enable source checks")
    import gfn_discovery_rotated_checkpoint as cp

    body, schedule = data["incumbent.h"].split("using timing::U;\n")
    # The archived schedule includes the entire script, all witness words and parity.
    assert sha256(schedule.encode()).hexdigest() == SCHEDULE
    p = cp.control_plan()
    assert p.d == 484 and p.radix == RADIX == 484*p.s
    archived = cp.ordinary.constants(p=p)
    assert sha256(archived.encode()).hexdigest() == CONSTANTS
    rotated = cp.constants(p)
    assert rotated == archived.replace("int multiplier = 484;", "int multiplier = 0;")
    assert body.count(rotated.replace("#pragma once", "")) == 1
    for name, digest in PINS.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest
    race = ROOT.parent/"experiments"/"short-transform-332268407"/"race"
    if race.is_dir():
        verify_archives(race)


def header(data, proposal=False):
    """Generate namespace-local host checks after the expanded arm headers."""
    from gfn_family_four_timing import RADIX as fourth
    from gfn_five_sources import _replace

    check(data)
    radix = RADIX
    if proposal:
        import gfn_discovery_rotated_checkpoint as cp
        radix = fourth
        assert radix == 4*596_303_557_241**4
        constants = cp.constants(cp.plan(radix)).replace("#pragma once", "")
        assert data["fourth.h"].count(constants) == 1

    # Only the Linux timing worker executes this host code. Keep the exact
    # libcrypto and hex conversion from the archived two-half digest.
    warm = (ROOT/WARM).read_text()
    digest = warm[warm.index("inline std::string digest("):warm.index("inline void pack(")]
    start, branches = digest.split("#if defined(__APPLE__)\n")
    _, linux = branches.split("#else\n")
    digest = start + _replace(linux, "#endif\n", "")
    helper = ("namespace match_warm::detail {\nusing ordinary_compare::detail::require;\n"
              + digest + "}\n")

    source = (ROOT/LIFT).read_text()
    device = source[source.index("#if defined(__CUDA_ARCH__)"):source.index("#else")]
    host = source[source.index("namespace column_lift {", source.index("#else")):]
    # The legacy check used multiplier==484. In the rotated encoding
    # the initial compact digit at position n-1 is -3S in both arms.
    host = _replace(host, "ordinary_constants::multiplier == 484);", f"""ordinary_constants::multiplier == 0);
    const mpz_class base(ordinary_constants::radix);
    require(base == mpz_class("{radix}"), "wrong lifted radix");
    mpz_class digit = -3;
    for (int j=0; j<5; ++j) digit *= ordinary_constants::fields[j];
    require(witness_parity == mpz_odd_p(digit.get_mpz_t()), "wrong witness parity");
    for (int j=0; j<11; ++j) {{
        const mpz_class scaled = digit*ordinary_constants::scales[j];
        require(witness[j] == mpz_fdiv_ui(scaled.get_mpz_t(),ordinary_constants::fields[j]),
                "wrong witness column");
    }}""")
    if proposal:
        host = _replace(host, "CANONICAL %d", "CANONICAL B %d")
    return device + "#else\n" + helper + host
