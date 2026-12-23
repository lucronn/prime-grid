// Each pair of rows shares one product. The portable u128 helpers add
// modulo 2^128. Only the final biased dot products are reduced modulo M61.
u128 r11sub(u128 a, u128 b) {
  u64 lo = u128_lo64(a), other = u128_lo64(b);
  return make_u128(u128_hi64(a) - u128_hi64(b) - (lo < other), lo - other);
}

// Add t * (2^61 - 1) with the same scaling as mulq. Each t is constant.
u128 r11start(Z61q common, Z61 t) {
  u128 top = Q61X8 ? make_u128(t, 0) : make_u128(t >> 3, t << 61);
  u128 low = Q61X8 ? make_u128(t >> 61, t << 3) : make_u128(0, t);
  return add(common.v, r11sub(top, low));
}

// i -> j: subtract d*(x[i]-x[j]) from i and add it to j. The 3*M61
// shift makes the variable factor positive. r11start cancels the shifts.
void r11edge(u128 *from, u128 *to, Z61 diff, const i64 d) {
  Z61 factor = d < 0 ? 3*M61 - diff : 3*M61 + diff;
  u128 term = mulq(factor, (Z61)(d < 0 ? -d : d)).v;
  *from = r11sub(*from, term);
  *to = add(*to, term);
}

// Both five-row matrices have coefficients h[(i+j)%5]. Their balanced
// deviations d from the mean sum to zero even over the integers.
// Each row sends to the next two rows cyclically. Finish and release
// each wide accumulator as soon as its fourth edge has been computed.
void r11rows(Z61 *x, Z61q common, const bool odd) {
  const i64 d0 = odd ?  349132079746278709 :   929769395120230901;
  const i64 d1 = odd ? -620273110490304826 :    25201956298447532;
  const i64 d2 = odd ?  539095598501332934 : -1001801913552992576;
  const i64 d3 = odd ?  562890012147861274 :   154190790428750939;
  const i64 d4 = odd ? -830844579905168091 :  -107360228294436796;

  u128 a = r11start(common, odd ? 2323321300408798497u : 4602201562598451071u);
  u128 b = r11start(common, odd ? 4299407155042310802u :  225582011127221858u);
  r11edge(&a, &b, x[0] - x[1], d1);
  u128 c = r11start(common, odd ? 2628677688355141293u : 1702778951524498706u);
  r11edge(&a, &c, x[0] - x[2], d2);
  u128 d = r11start(common, odd ? 2792445802586215536u : 2662432250914921406u);
  r11edge(&d, &a, x[3] - x[0], d3);
  u128 e = r11start(common, odd ? 3088242801572400432u : 2336220269903376719u);
  r11edge(&e, &a, x[4] - x[0], d4);
  x[0] = weakModM61q(makeZ61q(a), 3);

  r11edge(&b, &c, x[1] - x[2], d3);
  r11edge(&b, &d, x[1] - x[3], d4);
  r11edge(&e, &b, x[4] - x[1], d0);
  x[1] = weakModM61q(makeZ61q(b), 3);
  r11edge(&c, &d, x[2] - x[3], d0);
  r11edge(&c, &e, x[2] - x[4], d1);
  x[2] = weakModM61q(makeZ61q(c), 3);
  r11edge(&d, &e, x[3] - x[4], d2);
  x[3] = weakModM61q(makeZ61q(d), 3);
  x[4] = weakModM61q(makeZ61q(e), 3);
}

// Representatives of +/- pairs are powers of 3 modulo 11. The negative
// sine convention keeps the mean small enough for the cheap x8 reduction.
void OVERLOAD fft11(GF61 *u) {
  X2qp(&u[1], &u[10]);
  X2qp(&u[3], &u[8]);
  X2qp(&u[9], &u[2]);
  X2qp(&u[5], &u[6]);
  X2qp(&u[4], &u[7]);

  GF61 sum = modM61q(u[1] + u[3] + u[9], 0);
  sum = modM61q(sum + u[5] + u[4], 0);
  GF61 diff = modM61q(u[10] + u[8] + u[2], -2);
  diff = modM61q(diff + u[6] + u[7], 0);
  GF61q evenBase = madq(sum, 230584300921369395u, u[0]);
  GF61q oddBase = mulq(diff, 850366217520035394u);
  u[0] = modM61q(u[0] + sum, 0);

  // Keep the wide row sums for one component and one half at a time.
  Z61 ex[5] = {u[1].x, u[3].x, u[9].x, u[5].x, u[4].x};
  Z61 ox[5] = {u[10].x, u[8].x, u[2].x, u[6].x, u[7].x};
  Z61 ey[5] = {u[1].y, u[3].y, u[9].y, u[5].y, u[4].y};
  Z61 oy[5] = {u[10].y, u[8].y, u[2].y, u[6].y, u[7].y};
  r11rows(ex, evenBase.x, false);
  r11rows(ox, oddBase.x, true);
  r11rows(ey, evenBase.y, false);
  r11rows(oy, oddBase.y, true);
  const u32 order[5] = {1, 3, 9, 5, 4};
  #pragma unroll
  for (u32 i = 0; i < 5; ++i) {
    GF61 even = U2(ex[i], ey[i]), odd = U2(ox[i], oy[i]);
    u[order[i]] = modM61q(even - odd, 4);
    u[11 - order[i]] = modM61q(even + odd, 0);
  }
}
