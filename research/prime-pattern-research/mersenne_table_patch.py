"""Fixed-seed, 389151821-only trial in staged CUDA and Metal sources."""

from pathlib import Path

from mersenne_native_build import _change
from mersenne_native_guard import _patch_sections, _replace


def _gate():
    header = Path(__file__).with_name("mersenne_table_native.cuh").read_text()
    return """
#if CUDA_BACKEND && NWORDS == 10485760 && EXP == 389151821
#if WIDTH != 1024 || NW != 8 || SMALL_HEIGHT != 512 || PFA != 5 || WordSize != 8 || NTT_WEIGHT_TABLE
#error Unexpected fixed-table trial layout
#endif
#define TABLE_TRIAL 1
""" + header.removeprefix("#pragma once\n") + """
#else
#define TABLE_TRIAL 0
#endif
"""


_ENTRANCE = """
#if TABLE_TRIAL
    const bool lowBig = frac_bits <= FRAC_BPW_HI;
    const bool highBig = frac_bits >= (0u - FRAC_BPW_HI);
    const u32 px = table_native::previousX(p, g);
    const u32 pg = table_native::previousLine(g);
    const i64 prior = inputBase[pg*WIDTH + px].y;
    const int incoming = table_native::shift(prior, priorBig, table_native::threshold(thresholds, px, pg, true));
    const int lo = table_native::shift(in[p].x, lowBig, table_native::threshold(thresholds, p, g, false));
    const int hi = table_native::shift(in[p].y, highBig, table_native::threshold(thresholds, p, g, true));
    const Word2 digits = U2(table_native::recode(in[p].x, lowBig, lo, incoming),
                            table_native::recode(in[p].y, highBig, hi, lo));
#else
    const Word2 digits = in[p];
#endif
"""


def _entrance(body):
    body = _replace(body, "Trig smallTrig) {", """Trig smallTrig
#if TABLE_TRIAL
    , NttWtTab thresholds
#endif
    ) {""")
    body = _replace(body, "  in += g * WIDTH;", """#if TABLE_TRIAL
  const Word2* inputBase = in;
#endif
  in += g * WIDTH;""")
    # The predecessor uses the counter before the step that sets the two current flags.
    step = "    m31_combo_counter += m31_combo_step;"
    body = _replace(body, step, """#if TABLE_TRIAL
    const bool priorBig = frac_bits < FRAC_BPW_HI;
#endif
""" + step)
    for coord in ("x", "y"):
        body = _replace(body, f"in[p].{coord}", f"digits.{coord}", 2)
    return _gate() + _replace(body, "    // Convert and weight input", _ENTRANCE)


_PARTIAL = """
#if TABLE_TRIAL
    // Preserve the stock unsigned low split. weightAndCarryOne applies MUL3
    // before adding the incoming carry. XY is exchanged by the inverse.
    const i96 first = weightAndCarryOne(u31[i].y, u61[i].y, m31_weight_shift0, m61_weight_shift0,
                                       false, (i64)0, &roundMax);
    i64 middle;
    wu[i].x = carryStepUnsignedSloppy(first, &middle, biglit0);
    const i96 second = weightAndCarryOne(u31[i].x, u61[i].x, m31_weight_shift1, m61_weight_shift1,
                                        true, middle, &roundMax);
    const u32 t = table_native::threshold(nttWeights, lowMe + G_W*i, line, true);
    const auto upper = table_native::split(i96_lo64(second), (i64)i96_hi64(second), biglit1, t);
    wu[i].y = upper.digit;
    carry[i] = upper.carry;
#else
"""


_FINAL = """
#if TABLE_TRIAL
    const i64 value = wu[i].x + carry[i];
    const u32 t = table_native::threshold(nttWeights, lowMe + G_W*i, tableLine, false);
    const auto lower = table_native::splitLow(value, biglit0, t);
    wu[i].x = lower.digit;
    wu[i].y += lower.carry;
#else
    wu[i] = carryFinal(wu[i], carry[i], biglit0);
#endif
"""


def _fused(body):
    start = body.index("    wu[i] = weightAndCarryPairSloppy(")
    end = body.index("    // Generate weight shifts and frac_bits for next pair", start)
    body = body[:start] + _PARTIAL + body[start:end] + "#endif\n" + body[end:]
    barrier = "  if (NTT_WEIGHT_TABLE == 2) { OPAQUE(ntwIdx); }"
    body = _replace(body, barrier, barrier + """
#if TABLE_TRIAL
  u32 tableLine = line;
  OPAQUE(tableLine);  // Defer the low-plane reads until the shuttle has completed.
#endif""")
    return _gate() + _replace(body, "    wu[i] = carryFinal(wu[i], carry[i], biglit0);", _FINAL)


_GENERATE = """
// Repeatable benchmark data only. Each u32 packs four slots from one digit plane.
static vector<u32> trialThresholds() {
  std::mt19937 generator(20261220);
  vector<u32> words((10u << 20) / sizeof(u32));
  for (auto& v : words) v = generator();
  return words;
}
"""


def patch_table(src):
    """Only patch a scratch copy, after the ordinary 10M changes."""
    cl = src / "cl"
    for filename, patch in (("carryfused.cl", _fused), ("fftp.cl", _entrance)):
        path = cl / filename
        path.write_text(_patch_sections(path.read_text(), [patch]))

    gpu = src / "Gpu.cpp"
    _change(gpu, "#include <cstring>", "#include <cstring>\n#include <random>")
    _change(gpu, "Weights genWeights(", _GENERATE + "\nWeights genWeights(")
    dummy = "  if (weightsIF.empty()) { weightsIF.push_back(0); }"
    _change(gpu, dummy, """  if (N == (10u << 20) && E == 389151821 && fft.shape.fft_type == FFT3161) {
    if (!weightsIF.empty() || nttTable || !pfa || W != 1024 || nW != 8 || fft.WordSize != 8)
      throw std::runtime_error("unsupported table trial");
    const auto table = trialThresholds();
    weightsIF.resize(N/sizeof(double));
    memcpy(weightsIF.data(), table.data(), N);
  }
""" + dummy)
    _change(gpu, "    kfftP.setFixedArgs(2, bufTrigW);", """    if (N == (10u << 20) && E == 389151821 && fft.shape.fft_type == FFT3161) {
      const auto table = trialThresholds();
      vector<u32> readback(table.size());
      if (bufWeights.size*sizeof(double) != N || useLongCarry || statsBits || wantROE ||
          cuMemcpyDtoH(readback.data(), bufWeights.get()->ptr, N) != CUDA_SUCCESS || readback != table)
        throw std::runtime_error("invalid fixed-table trial or upload");
      kfftP.setFixedArgs(2, bufTrigW, bufWeights);
      std::printf("TABLE_TRIAL %u bytes verified\\n", unsigned(N));
    } else {
      kfftP.setFixedArgs(2, bufTrigW);
    }""")


def patch_metal(src):
    """Keep the same digit arithmetic, with Metal buffer addresses and host readback."""
    patch_table(src)
    for name in ("fftp.cl", "carryfused.cl"):
        path = src / "cl" / name
        _change(path, "#if CUDA_BACKEND && NWORDS == 10485760 && EXP == 389151821",
                "#if METAL_BACKEND && NWORDS == 10485760 && EXP == 389151821")
        _change(path, "using Signed = long long;", "using Signed = i64;")
        _change(path, "using Unsigned = unsigned long long;", "using Unsigned = u64;")
        _change(path, "threshold(const unsigned* table,", "threshold(NttWtTab table,")
        _change(path, "own*(1ll << (37 + big))", "own*(Signed(1) << (37 + big))")
    _change(src / "cl/fftp.cl", "const Word2* inputBase = in;", "const global Word2* inputBase = in;")
    _change(src / "Gpu.cpp", """      if (bufWeights.size*sizeof(double) != N || useLongCarry || statsBits || wantROE ||
          cuMemcpyDtoH(readback.data(), bufWeights.get()->ptr, N) != CUDA_SUCCESS || readback != table)""",
            """      if (bufWeights.size*sizeof(double) != N || useLongCarry || statsBits || wantROE)
        throw std::runtime_error("unsupported Metal trial");
      queue.readSync(bufWeights.get(), N, readback.data(), nullptr);
      if (readback != table)""")
