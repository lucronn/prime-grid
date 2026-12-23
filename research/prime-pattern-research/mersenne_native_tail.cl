// Insert in the native GF31 tail after tailutil.cl and middle.cl have
// supplied the register FFT, line I/O and reversal helpers.
#if PFA == 5 && MIDDLE == 10
#if !SINGLE_WIDE || !SINGLE_KERNEL || TAIL_TRIGS31 != 0
#error The quadratic GF31 tail requires single-wide full-table mode
#endif

GF31 fiveBeta(GF31 x) {
  return sub(mul_const(mul_t4(x), 2094509257u), shr(x, 1u));
}

// Work in K[z]/(z^2-b+ z+1). The minus component at the reflected
// frequency becomes a plus component under coefficient conjugation.
// The native binary inverse expects SWAP_XY and a factor of four.
void fiveSquarePair(GF31 *pa, GF31 *pc, GF31 *ma, GF31 *mc, GF31 phase) {
  GF31 a = *pa, c = *pc, b = conjugate(*ma), d = conjugate(*mc);
  GF31 la = add(mul2(a), fiveBeta(c));
  GF31 lb = add(mul2(b), fiveBeta(d));
  GF31 da = sub(a, b), dc = sub(c, d);

  // Shared correction (1 + phase*z) ((a-b) + (c-d)z)^2.
  GF31 sa = cmul(sub(da, dc), add(da, dc));
  GF31 sc = cmul(dc, sub(la, lb));
  GF31 correctionA = sub(sa, cmul(phase, sc));
  GF31 correctionC = add(sc, cmul(phase, add(sa, fiveBeta(sc))));

  GF31 ua = sub(shl(cmul(sub(a, c), add(a, c)), 2u), correctionA);
  GF31 uc = sub(shl(cmul(c, la), 2u), correctionC);
  GF31 va = conjugate(sub(shl(cmul(sub(b, d), add(b, d)), 2u), correctionA));
  GF31 vc = conjugate(sub(shl(cmul(d, lb), 2u), correctionC));
  *pa = SWAP_XY(ua);
  *pc = SWAP_XY(uc);
  *ma = SWAP_XY(va);
  *mc = SWAP_XY(vc);
}

void fiveTail(local GF31 *lds, CPA_TS(GF31) in31, PA_TS(GF31) out31, TrigGF31 table, u32 u) {
  const u32 me = get_local_id(0);
  const u32 v = (PFA_TW-u) % PFA_TW;
  const u32 ia = PFA_TW+u, ic = 2*PFA_TW+u;
  const u32 ja = 3*PFA_TW+v, jc = 4*PFA_TW+v;
  GF31 a[NH], c[NH], b[NH], d[NH];
  readTailFusedLine(in31, a, ia, me);
  readTailFusedLine(in31, c, ic, me);
  readTailFusedLine(in31, b, ja, me);
  readTailFusedLine(in31, d, jc, me);
  fft_HEIGHT1(lds, a, table, 1, me);
  fft_HEIGHT1(lds, c, table, 1, me);
  fft_HEIGHT1(lds, b, table, 1, me);
  fft_HEIGHT1(lds, d, table, 1, me);

  // Row zero supplies powers of the native binary root. For u>T/2
  // the reflected table entry has exponent L/NH-(u+T*me).
  bool reflected = u > PFA_TW/2;
  u32 idx = reflected ? v*G_H + G_H-1-me : u*G_H + me;
  GF31 phase = TOLOAD(&table[SMALL_HEIGHT + idx]);
#if NH == 8
  if (reflected) phase = mul_t8(conjugate(phase));
#else
  if (reflected) phase = mul_t4(conjugate(phase));
#endif

  reverseLineMaybeBump(lds, b, u == 0);
  reverseLineMaybeBump(lds, d, u == 0);
  #pragma unroll
  for (u32 j = 0; j < NH/4; ++j, phase = mul_t8(phase)) {
    GF31 quarter = mul_t4(phase);
    fiveSquarePair(&a[j], &c[j], &b[j], &d[j], phase);
    fiveSquarePair(&a[j+NH/4], &c[j+NH/4], &b[j+NH/4], &d[j+NH/4], quarter);
    fiveSquarePair(&a[j+NH/2], &c[j+NH/2], &b[j+NH/2], &d[j+NH/2], neg(phase));
    fiveSquarePair(&a[j+3*NH/4], &c[j+3*NH/4], &b[j+3*NH/4], &d[j+3*NH/4], neg(quarter));
  }
  reverseLineMaybeBump(lds, b, u == 0);
  reverseLineMaybeBump(lds, d, u == 0);
  dependentLaunch();
  fft_HEIGHT2(lds, d, table, 1, me);
  fft_HEIGHT2(lds, b, table, 1, me);
  fft_HEIGHT2(lds, c, table, 1, me);
  fft_HEIGHT2(lds, a, table, 1, me);
  writeTailFusedLine(d, out31, transPos(jc, MIDDLE, WIDTH), me);
  writeTailFusedLine(b, out31, transPos(ja, MIDDLE, WIDTH), me);
  writeTailFusedLine(c, out31, transPos(ic, MIDDLE, WIDTH), me);
  writeTailFusedLine(a, out31, transPos(ia, MIDDLE, WIDTH), me);
}
#endif
