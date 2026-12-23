// Radix 5 for the 10M FFT3161 middle. Each lane is a scalar DFT over Z/M61.
// c_j = (w^j + w^-j)/2 and s_j = (w^j - w^-j)/2 for the pinned PFA_W61.
void OVERLOAD fft5by(GF61 *u, u32 base, u32 step, u32 M) {
  const Z61 HALF_C2_C1 = 411512974590175583u;
  const Z61 S2 = 359591414418026295u;
  const Z61 S1_S2 = 1353936766607509646u;
  const Z61 NEG_S1_PLUS_S2 = 232723413770131715u;

  // Inputs <= M61+7. A(1), A(2) become pair sums p,q and A(4), A(3)
  // become differences r,v each biased by 2 M61.
  X2qp(&A(1), &A(4));
  X2qp(&A(2), &A(3));
  GF61 sum = modM61q(A(1) + A(2), 0);
  // c1+c2 = -1/2. The two even rows are center +/- delta.
  GF61 center = A(0) - shr(sum, 2);
  GF61 delta = weakModM61q(mulq(addq(A(1) - A(2), 3), HALF_C2_C1), 1);
  A(0) = modM61q(A(0) + sum, 0);

  // Share s2*(r+v) between s1*r+s2*v and s2*r-s1*v.
  GF61q common = mulq(A(4) + A(3), S2);
  GF61 odd1 = weakModM61q(madq(A(4), S1_S2, common), 3);
  GF61 odd2 = weakModM61q(madq(A(3), NEG_S1_PLUS_S2, common), 2);
  GF61 even1 = center - delta;
  GF61 even2 = center + delta;

  // Unsigned intermediates can wrap. After the indicated M61 offsets
  // all four arguments fit in u64, including y4 <= 8*M61+7.
  A(1) = modM61q(even1 + odd1, 3);
  A(4) = modM61q(even1 - odd1, 7);
  A(2) = modM61q(even2 + odd2, 2);
  A(3) = modM61q(even2 - odd2, 4);
}
