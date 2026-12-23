"""Stage the resident 10M M19 transform on the checked CUDA driver's stream."""

from pathlib import Path

from mersenne_native_build import _change


def device_source():
    """Reuse the tested device arithmetic with unmangled NVRTC entry points."""
    def header(name):
        text = Path(__file__).with_name(f"mersenne_lane_{name}.cuh").read_text()
        return (text.replace("#pragma once", "")
                .replace('#include "mersenne_lane_field.cuh"', "")
                .replace("__host__ ", ""))

    binary = header("binary")
    binary = binary[:binary.index("}  // namespace lane_binary")] + "}\n"
    kernel = "__global__ __launch_bounds__(threads, 2)"
    if binary.count(kernel) != 1:
        raise ValueError("unexpected binary FFT declaration")
    binary = binary.replace(kernel, "__device__ __forceinline__")
    carry = header("carry")
    carry = carry[:carry.index("} // namespace lane_carry")] + "}\n"
    return "\n".join((header("field"), binary, carry, header("rows"),
                      Path(__file__).with_suffix(".cu").read_text()))


def patch_host(src):
    """Apply only to the scratch PRPLL tree for the fixed 371326717 benchmark."""
    template = Path(__file__).with_suffix(".hpp").read_text()
    (src / "M19Resident.h").write_text(template.replace("@DEVICE@", device_source()))
    header = src / "Gpu.h"
    gpu = src / "Gpu.cpp"
    _change(header, "struct PRPResult;", "struct PRPResult;\nclass M19Resident;")
    _change(header, "  bool use_graphs;", """  std::unique_ptr<M19Resident> m19;
  void finishM19(Buffer<double>& input, Buffer<Word>* output, bool mul3);
  bool use_graphs;""")
    _change(gpu, '#include "Gpu.h"', '#include "Gpu.h"\n#include "M19Resident.h"')

    # The resident experiment has ROE disabled. Its 10M materializing carry
    # has the same signature as carryFused and uses the same fixed arguments.
    for name, flags in (("kCarryFusedROE", ""), ("kCarryFusedMulROE", "-DMUL3=1 ")):
        declaration, = (line for line in gpu.read_text().splitlines()
                        if line.startswith(f"  K({name},"))
        old = f'"{flags}-DROE=1"'
        if old not in declaration:
            raise ValueError("unexpected carry kernel options")
        options = f'(N == (10u << 20) ? "{flags}-DM19_STORE=1" : {old})'
        _change(gpu, declaration, declaration.replace(old, options))

    _change(gpu, "  // Process the queue.  I don't know if this is really needed.", """
  if (N == (10u << 20)) {
    if (E != 371326717 || fft.shape.fft_type != FFT3161 || WIDTH != 1024 || SMALL_H != 512 ||
        nW != 8 || wmul != 2 || in_place || multi_q || zero_q || l2_striping || !use_graphs ||
        useLongCarry || statsBits || wantROE || bufCarry.get()->size < (40u << 20))
      throw std::runtime_error("unsupported resident M19 plan");
    m19 = std::make_unique<M19Resident>(queue.get()->stream, bufCarry.get()->ptr);
    // Resolve both graph-eligible kernels before a capture can begin.
    kCarryFused.startLoad(&compiler);
    kCarryFusedMul.startLoad(&compiler);
    kCarryFused.finishLoad();
    kCarryFusedMul.finishLoad();
  }
""")

    _change(gpu, "  kfftP(*out, in);", """  kfftP(*out, in);
  if (m19) m19->pack(in.get()->ptr, &buf == &buf2);""")
    anchor = "void Gpu::carryFused(Buffer<double>& buf) {"
    _change(gpu, anchor, """// Both branches consume the two primary inverse middle transforms
// and the auxiliary inverse. Only a width-leading square emits the next X.
void Gpu::finishM19(Buffer<double>& input, Buffer<Word>* output, bool mul3) {
  endBottomHalf();
  m19->transform(&input == &buf2);
  if (output) {
    Kernel& store = mul3 ? kCarryFusedMulROE : kCarryFusedROE;
    store(*output, input, updateCarryPos(1u << (mul3 ? 3 : 2)));
  } else {
    Kernel& fused = mul3 ? kCarryFusedMul : kCarryFused;
    fused(buf3, input, updateCarryPos(1u << (mul3 ? 1 : 0)));
  }
}

""" + anchor)
    _change(gpu, "  fftMidOut(tmp1);\n  fftW(buf3, tmp1);", """  fftMidOut(tmp1);
  if (m19) {
    if (&tmp1 != &buf2 || &inB != &buf1) throw std::runtime_error("M19 product buffers");
    finishM19(tmp1, &ioA, mul3);
    return;
  }
  fftW(buf3, tmp1);""")
    _change(gpu, "  if (leadInB == LEAD_NONE) fftP(buf1, inB);", """
  if (m19 && leadInB != LEAD_NONE) throw std::runtime_error("M19 product needs both inputs");
  if (leadInB == LEAD_NONE) fftP(buf1, inB);""")
    _change(gpu, "  // Use CUDA graphs for some common squarings", """
  if (m19 && (doLL || leadIn == LEAD_MIDDLE || leadOut == LEAD_MIDDLE))
    throw std::runtime_error("unsupported M19 square");

  // Use CUDA graphs for some common squarings""")
    _change(gpu, "  if (leadOut == LEAD_NONE) {\n    fftW(buf3, buf1);", """  if (m19) {
    finishM19(buf1, leadOut == LEAD_NONE ? &out : nullptr, doMul3);
  } else if (leadOut == LEAD_NONE) {
    fftW(buf3, buf1);""")
