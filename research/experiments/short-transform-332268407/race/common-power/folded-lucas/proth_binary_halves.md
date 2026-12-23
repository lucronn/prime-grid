# Computing the exact quotient selector with two half-width coordinates

The [mixed-radix selector](proth_binary_aligned.md) can be computed
without a full-width modular reduction in the powering loop.
On a 2,097,150-bit scaled label, two-coordinate squaring took 8.68 ms
per step versus 11.56 ms for GMP powering over the same 12 steps.
Both implementations of the split reproduced all 35 checked quotient
digits. The 8,994,752-label family still needs **333,825,882 steps per
label** under this algorithm. [GMP replay](proth_binary_halves.py)

## State and update

For the [binary construction](proth_binary_phase.md), put
\[
 B=2^{m-1},\quad M=u(1+xB),\quad d=2s,\quad A=u^2+d^2.
\]
Then \(An=M^2+d^2\). Use \(M>16d^2\) and \(M>8A\), which hold
throughout the full family. Maintain the residue of \(2^j\) as
\(a+bM\bmod n\), with \(0\le a<M\) and \(|b|<2M\).
Start at \((2,0)\) for the leading exponent bit. For each further
bit \(e\), update \(j\) to \(2j+e\). Form two products
\[
 P=2^e(a-db)(a+db),\qquad Q=2^{1+e}ab.
\]
Because \(M^2\equiv-d^2\bmod n\), the new value is \(P+QM\bmod n\).
With Euclidean quotient and nonnegative remainder perform
\[
 (h,p)=\operatorname{divmod}(P,M),\qquad
 (k,b_0)=\operatorname{divmod}(Q+h,M),\qquad
 (c,a')=\operatorname{divmod}(p-d^2k,M),\qquad b'=b_0+c.
\]
The bounds \(|P|<8d^2M^2,\ |Q|<8M^2\) imply
\(|h|\le8d^2M,\ |k|\le9M,\ |c|\le10d^2\).
Thus the last quotient is short and the state bounds hold inductively.

## Sharing the constant divisor

For either of the first two divisions, let the dividend be \(V\).
Split it by a shift, then use one common division by \(x\) and a
single-word divisor \(u\):
\[
 V=V_1B+V_0,\quad V_1=xH+w,\quad H=uK+v .
\]
The trial quotient \(K=\lfloor V/(M-u)\rfloor\) leaves
\[
 V-KM=(w+xv)B+V_0-uK .
\]
Hence the correction is a short division by \(M\). Indeed
\(|V|<8d^2 M^2,\ M-u\ge M/2\), so its absolute quotient is below
\(16ud^2+3<2^{63}\). This also works for negative dividends.

The replay compares GMP division by \(x\) with one precomputed inverse
shared by all slopes, steps and carry lanes. Set \(S=2^{\mathrm{bits}(x)}\)
and \(I=\lfloor S^2/x\rfloor\). Given a remainder \(r<x\) and the next
digit \(v<S\), estimate \(\lfloor(rS+v)/x\rfloor\) by
\(\lfloor rI/S\rfloor\). It is low by at most two since
\(r/S+v/x<3\). Two products by fixed operands and up to two
subtractions suffice per digit. Negative inputs use
\(-1-V\) and complement the resulting quotient and remainder.

In a subfamily with \(u=1,\ s\le200000000\) and \(A\mid W\),
the radix \(M\) itself is common. Both divisions by \(u\) disappear,
a reciprocal of \(M\) could also be shared, and \(16d^2+3<2^{62}\).
The products still use each label's \(d,a,b\).

## Recovering the actual digit

Let \(r=a+bM\) be the final representative. To find
\(k=\lfloor r/n\rfloor\), use
\[
 (\ell,v)=\operatorname{divmod}(Ab,M),\qquad
 (h,w)=\operatorname{divmod}(Aa-\ell d^2,M).
\]
Then \(Ar-\ell(M^2+d^2)=(v+h)M+w\).
The difference between \(Ar/(M^2+d^2)\) and \(Ab/M\) has magnitude
below \(A(M+2d^2)/M^2<1\). Decrement \(\ell\) if \(v+h<0\).
Increment it if \(v+h>M\), or at equality when \(w\ge d^2\).
This gives \(k\) using short quotients.

With \(q>A,\ q\nmid n\), the desired output is exactly
\[
 \left\lfloor2^E/n\right\rfloor\bmod q
 =\bigl[(2^E-a-bM)n^{-1}+k\bigr]_q ,
 \qquad [n]_q=[(M^2+d^2)A^{-1}]_q.
\]
Here \(2^E\bmod q\) is shared. The identity follows from the canonical
remainder \(r-kn\). A prime passes the digit comparison in the
[aligned test](proth_binary_aligned.md), after which a full proof is needed.

## Chain length and measured cost

For the least CRT representative, \(2^t\le x<2^t(1+2^{-1000000})\)
with \(t=41096440\) by the spacing bound in the construction.
The replay checks \(2^{1633006}\le R^2<(7/4)2^{1633006}\).
From \(E=2^{2m-4}R^2x^2(1+1/(2^{m-2}x))\) this gives 333,825,883
exponent bits. With all \(u=1\), \(R=1\) reduces that to 332,192,877.
For all original labels the split would require
3,002,681,019,771,264 updates, or 95.15 million per second for a
365.25-day run.

The replay checked both carry methods on two labels at \(m=8\),
four at \(m=160\) and 29 at \(m=331\). The reference was
\(\lfloor[2^E]_{qn}/n\rfloor\), also checked by literal integer
division in the first group.

Scaled timings use gmpy2 2.3.2 with GMP 6.3.0, one low-priority process.
For each nominal size \(L\) the replay takes \(m=3L/8\),
\(x\) near \(2^{L/8}\) adjusted so that \(A\mid W\) for slope
\((313421,169049)\), and starts at \(2^{\mathrm{bits}(n)-1}\).
Each column runs the same consecutive squarings. Values are median
CPU microseconds per step over three trials.

| Bits of n | Steps | GMP powmod | Square then mod | Split with GMP division | Split with shared inverse |
|---:|---:|---:|---:|---:|---:|
| 8,190 | 128 | 7.15 | 7.98 | 6.30 | 11.53 |
| 32,765 | 96 | 55.71 | 70.16 | 39.15 | 44.72 |
| 131,070 | 64 | 381.97 | 503.17 | 289.25 | 340.25 |
| 524,285 | 24 | 1,960.63 | 2,408.46 | 1,599.83 | 1,758.12 |
| 2,097,150 | 12 | 11,556.83 | 12,067.50 | 8,676.42 | 8,992.33 |

The split with GMP division gave 1.23–1.42× over powmod in the four
larger trials. All outputs were checked outside the timer. Split setup
and final conversion were excluded. GMP powmod includes its own
internal setup, which matters for short runs. The explicit shared
inverse lost to GMP division in this run.

Per bit the split still requires two products near \(L/2\) bits and
two divisions of roughly \(5L/8\) bits by a common \(L/8\)-bit value,
plus linear work. With near-linear multiplication the two half-size
products together cost roughly one large multiplication. If the
measured ratios persist, the gain would be around 1.3×. Full-scale
timing, optimized special-modulus competitors and the actual prize
digits remain untested.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with gmpy2 --python 3.12 python -B proth_binary_halves.py
~~~
