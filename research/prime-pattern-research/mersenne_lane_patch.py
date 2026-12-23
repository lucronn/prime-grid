"""Add the eight-slot M19 correction to a staged CUDA PRPLL carryFused."""

from pathlib import Path
import re


HERE = Path(__file__).resolve().parent


def _split(text, marker):
    if text.count(marker) != 1:
        raise ValueError(f"Unexpected PRPLL carry source near {marker!r}")
    return text.split(marker)


def _device_math():
    """Embed the tested arithmetic in NVRTC's virtual OpenCL source file."""
    field, carry, native = [
        (HERE / f"mersenne_lane_{name}.cuh").read_text()
        for name in ("field", "carry", "native")
    ]
    carry, _ = _split(carry, "#if defined(__CUDACC__) || defined(__CUDA__)\n"
                             "template<bool Correct, bool Packed>")
    source = "\n".join((field, carry, native))
    source = re.sub(r'^#(?:pragma once|include "mersenne_lane_\w+\.cuh")\n', "", source, flags=re.M)
    # EXP is passed on the command line and P is PRPLL's pointer macro.
    source = re.sub(r"\b(EXP|P|L|M|N)\b", r"m19_\1", source)
    source = source.replace("__host__ __device__", "__device__")
    return "namespace m19 {\n" + source + "} // namespace m19\n"


_GATE = """
#if CUDA_BACKEND && FFT_TYPE == FFT3161 && NWORDS == 10485760 && EXP == 371326717 && WMUL == 2 && !LL
#define M19_CARRY 1
#if WIDTH != 1024 || NW != 8 || SMALL_HEIGHT != 512 || PFA != 5 || WordSize != 8
#error M19 requires the 1024 by 10 by 512 layout with eight pairs per lane
#endif
#if M19_STORE && INPLACE
#error The materialized Word2 output requires a separate buffer
#endif
"""


_REGISTERS = """
#if M19_CARRY
  m19::Pair m19Small[NW];
  m19::lane_carry::Limbs m19Large[NW];
  m19::lane_carry::Digits m19Digits[NW];
  i64 m19Carries[NW];
#endif
"""


_UNWEIGHT = """
    // The second forward transform used as an inverse exchanges x and y.
    // GF61's lazy right shift can exceed M61. Two folds leave 0..M61.
    m19Small[i] = {shr(u31[i].y, m31_weight_shift0), shr(u31[i].x, m31_weight_shift1)};
    m19Large[i] = {modM61(modM61(shr(u61[i].y, m61_weight_shift0))),
                   modM61(modM61(shr(u61[i].x, m61_weight_shift1)))};
"""


_DECODE = """
#if M19_CARRY
  // WMUL=2 uses the first 2560*1024 i64s for the carry hand-off.
  unsigned char *m19Space = reinterpret_cast<unsigned char *>(carryShuttle);
  const u32 m19Pos = m19::native_lane::address(lowMe, line);
  unsigned char *m19Input = m19Space + 25*1024*1024;
  const m19::Plane<true> m19Inverse = {
      reinterpret_cast<unsigned *>(m19Input), m19Input + 4*m19::m19_M};
#if MUL3
  constexpr int m19Scale = 3;
#else
  constexpr int m19Scale = 1;
#endif
  m19::native_lane::decodePairs<m19Scale>(lowMe, line, m19Small, m19Large,
                                         m19Inverse.read(m19Pos), m19Digits, m19Carries);
  #pragma unroll
  for (u32 i = 0; i < NW; ++i) carry[i] = m19Carries[i];
#endif
"""


_FINISH = """
#if M19_CARRY
  // The first group already returned. Only the redo group owns lines 0 and 1.
  #pragma unroll
  for (u32 i = 0; i < NW; ++i) m19Carries[i] = carry[i];
  const m19::Pair m19Next = m19::native_lane::finish(lowMe, line, m19Digits, m19Carries);
  #pragma unroll
  for (u32 i = 0; i < NW; ++i) wu[i] = U2(m19Digits[i].a, m19Digits[i].b);
#if M19_STORE
  Word2 *m19Words = reinterpret_cast<Word2 *>(out);
  #pragma unroll
  for (u32 i = 0; i < NW; ++i) m19Words[line*WIDTH + lowMe + G_W*i] = wu[i];
#else
  unsigned char *m19Output = m19Space + 20*1024*1024;
  const m19::Plane<true> m19Forward = {
      reinterpret_cast<unsigned *>(m19Output), m19Output + 4*m19::m19_M};
  m19Forward.write(m19Pos, m19Next);
#endif
#endif
#if !M19_CARRY || !M19_STORE
"""


def patch_carry(src: Path) -> None:
    """Patch just the fused 31+61 kernel, keeping the stock carry shuttle and weights."""
    path = src / "cl" / "carryfused.cl"
    start = "#elif FFT_TYPE == FFT3161\n"
    end = "#elif FFT_TYPE == FFT323161\n"
    before, rest = _split(path.read_text(), start)
    body, after = _split(rest, end)
    if "#define M19_CARRY" in body:
        raise ValueError("M19 carry was already installed")

    registers = "  Word2 wu[NW];\n"
    prefix, rest = _split(body, registers)
    unweight = "    wu[i] = weightAndCarryPairSloppy("
    setup, rest = _split(rest, unweight)
    next_pair = "    // Generate weight shifts and frac_bits for next pair"
    original, rest = rest.split(next_pair, 1)
    shuttle = "  // Write out our carries for the last line in this group."
    shifts, rest = _split(rest, shuttle)
    forward = "  // Apply each 32 or 64 bit carry to the 2 words.  Apply weights."
    exchange, rest = _split(rest, forward)
    final = "    wu[i] = carryFinal(wu[i], carry[i], biglit0);\n"
    weights, rest = _split(rest, final)
    last_write = "  writeCarryFusedLines(u61, out61, gr, me, line, lowMe);\n"
    transforms, tail = _split(rest, last_write)

    patched = "".join((
        _GATE, _device_math(), "#else\n#define M19_CARRY 0\n#endif\n",
        prefix, registers, _REGISTERS, setup,
        "#if M19_CARRY\n", _UNWEIGHT, "#else\n", unweight, original, "#endif\n",
        next_pair, shifts, _DECODE, shuttle, exchange, _FINISH, forward, weights,
        "#if !M19_CARRY\n", final, "#endif\n", transforms, last_write, "#endif\n", tail,
    ))
    path.write_text(before + start + patched + end + after)
