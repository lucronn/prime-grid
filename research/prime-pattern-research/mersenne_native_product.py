"""Extend the native 10M GF31 polynomial tail to ordinary Gpu::modMul."""

from pathlib import Path


PRODUCT = r"""
// (a + c z)(e + g z) modulo z^2 - b+ z + 1.
void fiveMultiply(GF31 a, GF31 c, GF31 e, GF31 g, GF31 *ra, GF31 *rc) {
  GF31 first = cmul(a, e), last = cmul(c, g);
  GF31 cross = sub(sub(cmul(add(a, c), add(e, g)), first), last);
  *ra = sub(first, last);
  *rc = add(cross, fiveBeta(last));
}

void fiveProductPair(GF31 *pa, GF31 *pc, GF31 *ma, GF31 *mc,
                     GF31 e, GF31 g, GF31 f, GF31 h, GF31 phase) {
  GF31 a = *pa, c = *pc, b = conjugate(*ma), d = conjugate(*mc);
  f = conjugate(f);
  h = conjugate(h);
  GF31 sa, sc, ua, uc, va, vc;
  // The two packed odd parts are differences divided by 2i. At the
  // native scale of four this gives a shared negative correction.
  fiveMultiply(sub(a, b), sub(c, d), sub(e, f), sub(g, h), &sa, &sc);
  GF31 correctionA = sub(sa, cmul(phase, sc));
  GF31 correctionC = add(sc, cmul(phase, add(sa, fiveBeta(sc))));
  fiveMultiply(a, c, e, g, &ua, &uc);
  fiveMultiply(b, d, f, h, &va, &vc);
  ua = sub(shl(ua, 2u), correctionA);
  uc = sub(shl(uc, 2u), correctionC);
  va = conjugate(sub(shl(va, 2u), correctionA));
  vc = conjugate(sub(shl(vc, 2u), correctionC));
  *pa = SWAP_XY(ua);
  *pc = SWAP_XY(uc);
  *ma = SWAP_XY(va);
  *mc = SWAP_XY(vc);
}

void fiveProductTail(local GF31 *lds, CPA_TM(GF31) in31, CP(GF31) a31,
                     PA_TM(GF31) out31, TrigGF31 table, u32 u) {
"""

SECOND_INPUT = r"""
  GF31 e[NH], g[NH], f[NH], h[NH];
  readTailFusedLine(a31, e, ia, me);
  readTailFusedLine(a31, g, ic, me);
  readTailFusedLine(a31, f, ja, me);
  readTailFusedLine(a31, h, jc, me);
  fft_HEIGHT1(lds, e, table, 1, me);
  fft_HEIGHT1(lds, g, table, 1, me);
  fft_HEIGHT1(lds, f, table, 1, me);
  fft_HEIGHT1(lds, h, table, 1, me);

"""

PAIR_LOOP = r"""  reverseLineMaybeBump(lds, f, u == 0);
  reverseLineMaybeBump(lds, h, u == 0);
#define FIVE_PRODUCT(k, w) fiveProductPair(&a[k], &c[k], &b[k], &d[k], e[k], g[k], f[k], h[k], w)
  #pragma unroll
  for (u32 j = 0; j < NH/4; ++j, phase = mul_t8(phase)) {
    GF31 quarter = mul_t4(phase);
    FIVE_PRODUCT(j, phase);
    FIVE_PRODUCT(j+NH/4, quarter);
    FIVE_PRODUCT(j+NH/2, neg(phase));
    FIVE_PRODUCT(j+3*NH/4, neg(quarter));
  }
#undef FIVE_PRODUCT
"""

DISPATCH = r"""
#if PFA == 5 && MIDDLE == 10
  // Keep the first T/2 workgroups on the stock scalar-row path.
  u32 group = get_group_id(0);
  if (group >= PFA_TW/2) {
    if (group < 3*PFA_TW/2)
      fiveProductTail(lds, in31, a31, out31, smallTrig31, group-PFA_TW/2);
    return;
  }
#endif
"""


def _product_tail() -> str:
    """Share the native square's layout, binary phases, reversals and inverse."""
    square = Path(__file__).with_name("mersenne_native_tail.cl").read_text()
    header = square[:square.index("// Work in K")]
    start = square.index("  const u32 me", square.index("void fiveTail("))
    phase = square.index("  // Row zero", start)
    loop = square.index("  #pragma unroll", phase)
    inverse = square.index("  reverseLineMaybeBump(lds, b", loop)
    return (header + PRODUCT + square[start:phase] + SECOND_INPUT
            + square[phase:loop] + PAIR_LOOP + square[inverse:])


def patch(text: str) -> str:
    """Patch only the GF31 tail, with an explicit rejection of pretransformed inputs."""
    marker = "void OVERLOAD onePairMul(GF31* pa"
    signature = "KERNEL_CAP(G_H) tailMulGF31("
    if text.count(marker) != 1 or text.count(signature) != 1 or "fiveProductTail(" in text:
        raise ValueError("expected the stock GF31 multiplication tail")
    begin = text.index(marker)
    dispatch = text.index("  readTailFusedLine(in31, u, line1, me);", text.index(signature))
    guard = """#if PFA == 5 && MIDDLE == 10 && MUL_LOW
#error The quadratic GF31 product does not support MUL_LOW
#endif
"""
    return (text[:begin] + guard + _product_tail() + "\n" + text[begin:dispatch]
            + DISPATCH + text[dispatch:])
