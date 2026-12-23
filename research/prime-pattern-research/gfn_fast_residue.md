# Two wide products per unscaled GFN digit residue

## Conversion · 2026-12-21

The [new converter](gfn_fast_residue.cuh) returns the canonical
residue of the signed carry digit in each of the six
[lazy fields](../eff-prime-search/quartet_lazy_carry.cuh).
It takes the same low and middle 32-bit words and signed top
word. Its result uses the original digit scale, so it can feed
the next Shoup transform or an ordinary sample comparison.

For \(L,M\in[0,2^{32})\) and \(-65536\le H<65536\), set
\(x=L+2^{32}M+2^{64}H\). These bounds cover the entire range
\(-2^{80}\le x<2^{80}\), including all digits permitted by
the [lazy carry proof](gfn_fused_scalar.md). Split at bit 53,
the existing boundary between the two carry components.

\[
 m=M\bmod 2^{21},\qquad
 t=2^{11}(H+65536)+\lfloor M/2^{21}\rfloor .
\]

Thus \(0\le m<2^{21}\), \(0\le t<2^{28}\), and
\(x=L+2^{32}m+2^{53}t-2^{80}\). For each field q precompute
\(r=2^{32}\bmod q\), \(s=2^{53}\bmod q\),
\(c=(-2^{80})\bmod q\), and \(v=\lfloor2^{61}/q\rfloor\).
The header forms c as \(q-(2^{27}s\bmod q)\) since q is odd.
This constant calculation fits in 57 bits. All four constants
are compile-time expressions.

Compute

\[
 z=L+mr+ts+c,\quad h=\lfloor z/2^{29}\rfloor,\quad
 a=\lfloor hv/2^{32}\rfloor .
\]

Each field satisfies \(3\cdot2^{28}\le q<2^{30}\).
Consequently \(v<2^{32}\) and
\(z<2^{32}+2^{51}+2^{58}+2^{30}<2^{59}\). Both products and
the sum fit unsigned 64 bits. The top word h is below \(2^{30}\).
Dropping the low bits and flooring the reciprocal gives

\[
 0\le\frac{z}{q}-\frac{hv}{2^{32}}
 =\frac{z-h2^{29}}{q}
  +\frac{h}{2^{32}}\left(\frac{2^{61}}{q}-v\right)
 <\frac23+\frac14<1 .
\]

Hence \(a\) is the exact quotient or one below it.
The difference \(z-aq\) lies in \([0,2q)\), inside one
unsigned word. Taking the low word of z and subtracting
the low word of aq with unsigned wrap gives precisely that
difference. A single conditional subtraction returns
\(x\bmod q\) in \([0,q)\), including for negative inputs.

## Checks and limits

The [host comparison](gfn_fast_residue.py) compiles the header
and the archived conversion in one temporary library. It
implements the high multiply by shifting an exact unsigned
64-bit product. Python integers check both results. The
26,064 signed inputs cover word boundaries, both extremes,
the two production radix endpoints, multiples of every q
and adjacent values, and 16,384 pseudorandom digits. All
156,384 residues per implementation agreed. On one low-priority
M4 thread the run including compilation used 0.22 CPU seconds,
0.30 wall seconds and 46,497,792 bytes peak RSS.

Each field replaces three wide products with two and two
conditional corrections with one. Both conversions also use
one 32-bit high multiply and one low multiply. The new version
adds a shared split and a per-field shift. A small Clang 22.1.8
device-only compile for sm_75 produced 88 PTX operations for
the six new conversions and 109 for the archived version,
counting the same parameter loads, stores and return and using
the same high-multiply expression. Whole-step timing depends
on the generated device instructions and the surrounding carry.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_fast_residue.py
~~~
