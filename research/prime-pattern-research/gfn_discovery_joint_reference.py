"""Stage and independently check the d=484 reference for the joint parity trial."""

from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import gmpy2 as mp

import gfn_discovery_ordinary as ordinary
from gfn_discovery_ordinary_t4 import CONSTANTS, WEIGHTS
from gfn_discovery_parity_kernel import plan, sources
import gfn_discovery_parity_schedule as schedule
from gfn_discovery_skipped_t4 import COMMON, parent
from gfn_five_sources import _replace


HEAD = 4781
EXPONENT_BITS = 328_310_587+4_194_303+1
PREFIX = "d5a75998b8d921e12852ab3648abcc8d118066c4282c8a7c510c254381c2f2aa"
WITNESS = (0, 0, 0, 0, 0, 1072069370, 844879960, 206417849, 245923549, 658699159, 58581960)


def exponent(p):
    """Square C twenty-one times with outward integer rounding before division."""
    low = high = p.radix
    shift = 0
    for _ in range(21):
        low *= low
        high *= high
        trim = max(0, high.bit_length()-HEAD-512)
        low >>= trim
        high = -(-high >> trim)
        shift = 2*shift+trim
    divisor = (2*p.s**2*11**11) << (EXPONENT_BITS-HEAD-shift)
    assert low//divisor == high//divisor
    bits = bin(low//divisor)[2:]
    assert len(bits) == HEAD and bits.startswith(schedule.exponent_head(p))
    assert sha256(bits.encode()).hexdigest() == PREFIX
    return bits


def check_header(header):
    """Independently enclose the full exponent by directed MPFR rounding."""
    if not __debug__:
        raise RuntimeError("enable exponent and witness checks")
    p = plan()
    bits, = re.findall(r'constexpr char exponent_bits\[\] = "([01]+)";', header)
    assert len(bits) == HEAD and sha256(bits.encode()).hexdigest() == PREFIX
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=HEAD+192, round=rounding):
            power = mp.mpfr(p.radix)**(1 << 21)/(2*(p.radix//484)**2*11**11)
            mantissa, shift = power.as_mantissa_exp()
            width = mantissa.bit_length()
            assert width+shift == EXPONENT_BITS
            assert int(bits, 2) == int(mantissa) >> (width-HEAD)
    assert int(bits[:29], 2) == 0x15E064A8 and bits[1] == "0"
    assert [bits[i:i+1584].count("1") for i in range(29, HEAD, 1584)] == [800, 812, 801]
    words, bit = schedule.witness(p)
    assert tuple(words) == WITNESS and bit == 1
    assert header == _replace(schedule.schedule(p), schedule.exponent_head(p), bits)
    return bits


def adapt(data):
    """Replace the d=538 headers in place, preserving both transform bodies."""
    from gfn_discovery_match_t4 import RENAMES, isolate

    p = plan()
    updates = {}
    for key, source in sources(p).items():
        if key == "square.cu":
            continue
        name = RENAMES.get(key, key)
        if name in ("gfn_discovery_direct_plan.h", "gfn_parity_oriented.cuh"):
            updates[name] = isolate(source)
        else:
            assert data[name] == isolate(source), name
    updates[CONSTANTS] = ordinary.constants(p=p)
    updates[WEIGHTS] = ordinary.carry_table(p.radix)
    updates[parent.HEADER] = _replace(schedule.schedule(p), schedule.exponent_head(p), exponent(p))
    prepare = data[parent.PREPARE]
    for old, new in (
        ("exponent_bits[1]=='1'", "exponent_bits[1]=='0'"),
        ("const U multiplier = 3;", "const U multiplier = 1;"),
        ("Tripling the square gives [wrap, 0, ..., (d*wrap-27)*S].",
         "Squaring 3/d gives [wrap, 0, ..., (d*wrap-9)*S]."),
        ("538*last_draw < 27*65536", "484*last_draw < 9*65536"),
        ("538LL*wrap-27", "484LL*wrap-9"),
        ("3284,3292", "1212,1220"),
        ("20261221538ULL", "20261221951ULL"),
    ):
        prepare = _replace(prepare, old, new)
    updates[parent.PREPARE] = prepare
    common = _replace(data[COMMON], "plans[1].d == 538 && ref::multiplier == 538",
                      "plans[0].d == 484 && ref::multiplier == 484")
    common = _replace(common, "const auto& plan = boundary::plans[1];",
                      "const auto& plan = boundary::plans[0];")
    updates[COMMON] = _replace(common, "triples[0]==799", "triples[0]==800")
    assert updates.keys() <= data.keys()
    data.update(updates)


BRANCHES = """
    int mixed = 0;
    for (int i=0; i<48; ++i) {
        for (int j=0; j<33; ++j) step(exponent_bits[29+mixed++]=='1' ? 3 : 1);
        verify(Big(std::string(exponent_bits,29+mixed),2));
    }
    data = warm;
    digits = initial;
    int plain = 0;
    for (int i=0; i<48; ++i) {
        const int width = i==47 ? 33 : 32;
        for (int j=0; j<width; ++j) step(1);
        plain += width;
        verify(prefix<<plain);
    }
    assert(mixed==1584 && plain==1537);
    std::puts("3149 transitions at n=32, 1209216 residues, 97 direct powers");
"""


def check_host(folder, data):
    from gfn_discovery_ordinary_ntt import CHECK, ROOT

    for name in (CONSTANTS, WEIGHTS, parent.HEADER, "gfn_discovery_ordinary_carry.cuh",
                 "gfn_discovery_ordinary_ntt.cuh"):
        (folder/name).write_text(data[name])
    (folder/"ordinary_transform.hpp").write_text(CHECK.split("Image direct(")[0])
    host = (ROOT/"gfn_discovery_ordinary_host.cpp").read_text()
    host = _replace(host, "0x1999FB1F", "0x15E064A8")
    start = host.index("    for (int i=29; i<425;")
    end = host.index("\n}", start)
    source = folder/"joint.cpp"
    source.write_text(host[:start]+BRANCHES+host[end:])
    binary = folder/"joint"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         source, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=40)
    run([binary], check=True, timeout=40)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic controls")
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_skipped_receipt import MANIFEST
    from gfn_discovery_skipped_t4 import Trial

    payload = Trial.payload()
    assert manifest(payload) == MANIFEST
    adapt(payload)
    check_header(payload[parent.HEADER])
    print("Verified d=538 source manifest and d=484 exponent and witness", MANIFEST, PREFIX)
    with TemporaryDirectory() as temporary:
        check_host(Path(temporary), payload)
