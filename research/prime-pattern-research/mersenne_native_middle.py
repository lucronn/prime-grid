"""Install the five-row GF31 polynomial transform in a copy of fft-middle.cl."""


FIVE = r"""#if PFA == 5 && MIDDLE == 10
// z^5 - 1 = (z-1)(z^2-b+ z+1)(z^2-b- z+1), with b+ and b-
// equal to -1/2 +/- 2094509257 i.  Store total, A+, C+, A-, C-,
// where A + C z is the remainder in each quadratic component.
void OVERLOAD pfaDftR(GF31 *a) {
  GF31 total = add(a[0], add(add(a[1], a[2]), add(a[3], a[4])));
  GF31 da = sub(a[4], a[3]), dc = sub(a[2], a[3]);
  GF31 baseA = sub(sub(a[0], a[2]), shr(da, 1u));
  GF31 baseC = sub(sub(a[1], a[4]), shr(dc, 1u));
  GF31 tiltA = mul_const(mul_t4(da), 2094509257u);
  GF31 tiltC = mul_const(mul_t4(dc), 2094509257u);
  a[0] = total;
  a[1] = add(baseA, tiltA);
  a[2] = add(baseC, tiltC);
  a[3] = sub(baseA, tiltA);
  a[4] = sub(baseC, tiltC);
}

// The tail applied SWAP_XY = i * conjugation. Thus slots 3,4 now
// carry the plus component and slots 1,2 the minus component.
// D = b+ - b- = 2041534867 i, D^2 = 5, so D(A+ - A-) = 5 da.
// Return five times the joined coefficients: pfaTwiddleInv supplies 1/5.
void OVERLOAD pfaIdftR(GF31 *a) {
  GF31 total = a[0];
  GF31 sumA = add(a[3], a[1]), sumC = add(a[4], a[2]);
  GF31 fiveDA = mul_const(mul_t4(sub(a[3], a[1])), 2041534867u);
  GF31 fiveDC = mul_const(mul_t4(sub(a[4], a[2])), 2041534867u);
  // sumA = 2(v0-v2) - da, sumC = 2(v1-v4) - dc.
  GF31 v3 = sub(total, shr(add(add(sumA, sumC), add(fiveDA, fiveDC)), 1u));
  a[0] = add(add(total, mul2(sumA)), shr(sub(fiveDC, sumC), 1u));
  a[1] = add(add(total, mul2(sumC)), shr(sub(fiveDA, sumA), 1u));
  a[2] = add(v3, fiveDC);
  a[3] = v3;
  a[4] = add(v3, fiveDA);
}
#else
"""


def patch(text: str) -> str:
    """Replace the odd-row step only. Keep the native row layout and binary twiddles."""
    forward = "void OVERLOAD pfaDftR(GF31 *a)"
    if text.count(forward) != 1:
        raise ValueError("expected one stock GF31 forward transform")
    start = text.rindex("// Forward PFA-point DFT", 0, text.index(forward))
    end = text.index("// Rotate a[0..PFA-1]", start)
    stock = text[start:end]
    if stock.count("void OVERLOAD pfaIdftR(GF31 *a)") != 1:
        raise ValueError("expected one stock GF31 inverse transform")
    return text[:start] + FIVE + stock + "#endif\n\n" + text[end:]
