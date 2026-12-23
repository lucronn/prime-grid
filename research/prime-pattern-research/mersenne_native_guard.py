"""Add two per-operation checksum fields to an isolated 10M PRPLL bundle."""

from hashlib import sha256
from pathlib import Path
import re

from mersenne_guarded_replay import RACE


def _replace(text, old, new, count=1):
    if text.count(old) != count:
        raise ValueError(f"Unexpected 10M kernel source for {old!r}")
    return text.replace(old, new)


def _patch_sections(text, patches):
    sections = text.split("#elif FFT_TYPE == FFT3161")
    if len(sections) != 1 + len(patches):
        raise ValueError("FFT3161 section count changed")
    for i, patch in enumerate(patches, 1):
        body, end, rest = sections[i].partition("#elif FFT_TYPE == FFT323161")
        if not end:
            raise ValueError("Missing end of FFT3161 section")
        sections[i] = patch(body) + end + rest
    return "#elif FFT_TYPE == FFT3161".join(sections)


def _coefficient(body):
    # The experiment disables both ordinary statistics and ROE.
    body = _replace(body, "u32* maxROE", "u32* coefficient, u32* wide, u32* nearLimit")
    body = _replace(body, "  // Mul by 3 and add carry",
                    "  *wide = checkCoefficient(value);\n  // Mul by 3 and add carry")
    start = body.index("  // Optionally calculate roundoff")
    stop = body.index("  // Compute the value using", start)
    return body[:start] + """  // Before MUL3 and incoming carries, c = n31 + (2^31-1)*n61.
  *coefficient = (n31 & 8191u) + (n31 >> 13) + 31u*guardSigned(n61);
  const i64 limit = (i64)15 << 56;
  *nearLimit |= (u32)(n61 <= -limit || n61 >= limit);

""" + body[stop:]


def _pairs(body):
    body = _replace(body, "u32* maxROE, float* carryMax) {",
                    "u32* checksum, u32* nearLimit, u32 oddFrac, uint2 weights, u64* wideSum) {"
                    "\n  u32 even, odd, wideEven, wideOdd;", 2)
    body = _replace(body, "  *carryMax = max(*carryMax, max(boundCarry(midCarry), boundCarry(*outCarry)));", "", 2)
    body = _replace(body, "inCarry, maxROE);", "inCarry, &even, &wideEven, nearLimit);", 2)
    return _replace(body, "midCarry, maxROE);",
                    "midCarry, &odd, &wideOdd, nearLimit);\n  *checksum += guardPair(even, odd, oddFrac);"
                    "\n  *wideSum += checkPair(wideEven, wideOdd, weights);", 2)


def _input(body):
    body = _replace(body, "Trig smallTrig) {",
                    "Trig smallTrig, P(u32) slots, u32 inputSlot, CP(uint2) checkWeights) {"
                    "\n  u32 digits = 0;\n  u64 wideDigits = 0;")
    body = _replace(body, "    // Convert and weight input",
                    "    digits += guardDigits(in[p], frac_bits);"
                    "\n    wideDigits += checkPair(checkDigit(in[p].x), checkDigit(in[p].y), checkWeights[g*WIDTH+p]);"
                    "\n    // Convert and weight input")
    return _replace(body, "  fft_WIDTH(lds31,",
                    "  guardStore(slots, inputSlot, digits, wideDigits, me, 0);\n  fft_WIDTH(lds31,")


def _track_limits(body, index):
    body = _replace(body, "float carryMax = 0;", "u32 nearLimit = 0;\n  u64 wideSum = 0;")
    return _replace(body, "&roundMax, &carryMax);",
                    f"&roundMax, &nearLimit, frac_bits, checkWeights[{index}], &wideSum);")


def _carry(body):
    body = _replace(body, "P(uint) bufROE) {", "P(uint) bufROE, CP(uint2) checkWeights) {")
    body = _track_limits(body, "p")
    return _replace(body, "  carryOut[G_W * g + me] = carry;",
                    "  guardStore(bufROE, 3*posROE + 2, roundMax, wideSum, me, nearLimit);"
                    "\n  carryOut[G_W * g + me] = carry;")


def _fused(body):
    body = _replace(body, "NttWtTab nttWeights) {", "NttWtTab nttWeights, CP(uint2) checkWeights) {")
    body = _track_limits(body, "line*WIDTH + lowMe + G_W*i")
    # Group zero exits before this point. Its replacement is the last group.
    body = _replace(body, "  // Shuffle carries up",
                    "  guardStore(bufROE, 3*posROE + 2, roundMax, wideSum, me, nearLimit);"
                    "\n  u32 digits = 0;\n  u64 wideDigits = 0;\n  // Shuffle carries up")
    after_carry = "    wu[i] = carryFinal(wu[i], carry[i], biglit0);"
    body = _replace(body, after_carry, after_carry + "\n    digits += guardDigits(wu[i], frac_bits);"
                    "\n    wideDigits += checkPair(checkDigit(wu[i].x), checkDigit(wu[i].y),"
                    "\n                            checkWeights[line*WIDTH + lowMe + G_W*i]);")
    return _replace(body, "  fft_WIDTH2(lds31,",
                    "  guardStore(bufROE, 3*(posROE + 1), digits, wideDigits, me, 0);\n  fft_WIDTH2(lds31,")


def kernels(cl):
    field = (RACE / "parity/product/checksum.cl").read_bytes()
    if sha256(field).hexdigest() != "124cebf7f1270f79912eba0ae3c6837ff5be90d096ca6d2310c6d87409d12df4":
        raise ValueError("Unexpected archived 32-bit field implementation")
    # OpenCL long is always 64 bits. CUDA follows the host ABI for long.
    portable = re.sub(r"\b(\d+)ul\b", r"(u64)\1", field.decode())
    portable = _replace(portable, "simd_sum(", "guardSum(", 2)
    helpers = _replace(Path(__file__).with_suffix(".cl").read_text(),
                       '#include "checksum.cl"', portable)
    src = {name: (cl / name).read_text() for name in (
        "carryutil.cl", "carryinc.cl", "fftp.cl", "carry.cl", "carryfused.cl")}
    src["carryutil.cl"] = helpers + "\n" + src["carryutil.cl"]
    src["carryinc.cl"] = _patch_sections(src["carryinc.cl"], [_coefficient, _pairs])
    fft = _patch_sections(src["fftp.cl"], [_input])
    src["fftp.cl"] = _replace(fft, '#include "weight.cl"', '#include "weight.cl"\n' + helpers)
    src["carry.cl"] = _patch_sections(src["carry.cl"], [_carry])
    src["carryfused.cl"] = _patch_sections(src["carryfused.cl"], [_fused])
    return src
