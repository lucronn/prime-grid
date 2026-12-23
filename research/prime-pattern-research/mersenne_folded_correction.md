# Exact correction with a quarter-length convolution

At \(p=389151821\) the 10M plan can recover **every raw
square coefficient of balanced inputs** with one additional
convolution of length \(N/4\). The method covers 409,407 of
the 788,011 archived exponents in the conservative 10M window.
A simple cost sensitivity consumes the entire projected margin.
The [oracle](mersenne_folded_correction.py) runs on the CPU.
Neither this correction nor the [four-product butterfly](#four-product-butterfly)
has a GPU timing.

## Packing four corrections into 19 bits

Use \(N\) divisible by four, \(\gcd(p,N)=\gcd(19,N)=1\),
\(m=N/4\), \(e_i=\lceil pi/N\rceil\), \(F_i=(-pi)\bmod N\),
\(w_i=e_{i+1}-e_i\). Represent a residue by digits at offsets
\(e_i\) with \(-2^{w_i-1}\le x_i<2^{w_i-1}\).

For \(i+j=k\bmod N\), write \(h=\lfloor(i+j)/N\rfloor\).
A contribution to \(c_k\) is \(x_i y_j 2^{e_i+e_j-e_k-ph}\).
With \(Q=(2^{31}-1)(2^{61}-1)\), the primary transforms give
\(c_k\bmod Q\). For squares, every off-diagonal pair is even.
At even \(k\), exactly one of \(k/2,k/2+N/2\) has \(F_j<N/2\).
Its digit gives the coefficient parity. Odd \(k\) has parity zero.
Use unsigned residues \(a_k=c_k\bmod U\) with \(U=2Q\) for
squares or \(U=Q\) for products. For squares add \(Q\) to the
unsigned residue modulo \(Q\) if its parity disagrees, including
when the residue is zero. Write \(c_k=a_k+U d_k\).

In the field modulo \(P=2^{19}-1\) use
\(W_i=2^{e_i-ip(N^{-1}\bmod19)}\). The ratio
\(W_i W_j/W_k\) is precisely the input shift factor since
\(2^{19}=1\bmod P\). Fold each weighted vector into \(m\)
entries by adding positions \(i+tm\) for \(0\le t<4\).
Cyclic convolution of folded inputs equals the fold of the
weighted result because reduction of the index modulo \(m\)
respects addition. Subtract the fold of \(W_k a_k\) and divide
entry \(i\) by \(UW_i\). This yields

\[
  D_i=\sum_{t=0}^3 d_{i+tm}2^{z_t}\pmod P,\qquad
  z_t=([rN>4F_i]-5r)\bmod19,\quad r=pt\bmod4.
\]

Indeed \(4^{-1}=5\bmod19\). Subtracting \(rN/4\) from \(F_i\)
wraps precisely when the indicator is one. The sorted positions
for \(\lfloor4F_i/N\rfloor=0,1,2,3\) are respectively
\((0,5,10,15),(0,5,10,14),(0,5,9,14),(0,4,9,14)\).
Reading each gap through the end at bit 19, the unique
four-bit slot always has \(F_k\ge3N/4\).

Add a bias of 8 in each narrow slot and 16 in each wide one,
then reduce modulo \(P\). Require \(|c_k|<8U\) in narrow
slots and \(|c_k|<15U\) in wide slots. As \(d_k=\lfloor
c_k/U\rfloor\), biased narrow digits lie in 0 through 15 and
wide digits in 1 through 30. The packed word therefore avoids
both zero and all ones. Bit extraction recovers every quotient.

## Sharp limit for balanced squares

With \(f=F_k,\ t=(f-2p)\bmod N\) and
\(S=2^{\lfloor(2p+t)/N\rfloor-2}\), each ordered term is
bounded by \(S\,2^{[F_{i+1}>t]}\). Substitute the digit
limits into the coefficient formula and use
\(F_{i+1}+F_{j+1}=t+N[F_{i+1}>t]\). The phases permute
all \(N\) residues. Setting both inputs to their negative
endpoints attains the simultaneous maxima

\[
  C(f)=S(2N-1-t).
\]

For fixed \(p\), the maximum on a phase interval occurs at
its start or at \(2p\bmod N\) if included. For fixed \(f\)
the envelope increases with \(p\). Between jumps \(t\)
decreases, while at a jump \(S\) doubles and the new second
factor is at least \(N\).

Take \(N=10\cdot2^{20}\), \(p=37N+r/2\) and \(0<r<3N/4\).
The wide peak is \((N+r-1)2^{73}\), the narrow peak
\((5N/4+r-1)2^{72}\). For \(p=389151821\) these are
\(24.496386Q\) and \(14.748193Q\), below \(30Q\) and
\(16Q\). The narrow peak limits \(r\) to 3,670,016. The
last admissible odd \(p\) is 389,808,127. The corresponding
limits for 8M and 9M are 313,524,223 and 351,666,175.

**Counterexample.** At prime exponent 389,808,131 take every
digit at its negative endpoint. Bucket zero has true quotients
\((13,11,9,8)\). The nonzero packed word decodes as
\((14,11,9,-8)\). Checking for a zero word alone would silently
accept this wrong answer. Enforce the input bound before use.
Native carry slack, scaled squarings and device faults each
need their own handling.

## Unequal products

The unconditional product limit at 10M is 384,565,247. Above
it, an input-dependent guard can still certify a product.
Let \(u_i=|x_i|/2^{w_i-1}\) and \(R_x=\sum_i\lceil16u_i\rceil^2\).
By Cauchy-Schwarz, \(|c_k|\le2S\sqrt{R_xR_y}/256\). At the
benchmark \(2S\le2^{74}\) in wide slots and \(2S\le2^{73}\)
in narrow ones. It suffices that each \(R\le\lfloor
15Q/2^{66}\rfloor=1006632959\). The oracle uses the product
of the two sums, with separate tests for the two slot widths.
Each sum fits unsigned 32 bits at this size. On guard failure
use a trusted larger plan. Uniform random digits give no
guarantee on a particular trajectory.

## Evidence and costs

The [reference](mersenne_folded_correction.py) uses the
[packed 31/61 transforms](mersenne_radix_five.py) and a direct
cyclic convolution on the extra plane. At \(N=20,40,80,160\)
it matched 5,500 exact coefficients including 2,958 outside
the centered CRT range, plus the reduced integer products.
Twenty-two of 48 unequal products required fallback in these
deliberately stressful examples. A separate boundary check
evaluated the weights directly for 2,500 quotient tuples.
An independent derivation confirmed the cutoff and the
counterexample. The full-width checks evaluate analytic
bounds and a single endpoint bucket.

| December 20 archived 10M window above 369,177,120 | Exponents | Main steps |
|---|---:|---:|
| All balanced products through 384,565,247 | 305,068 | 114,972,196,974,932 |
| All balanced squares through 389,808,127 | 409,407 | 155,371,055,945,047 |
| [Conservative window](mersenne_radix_five.md#checked-base-3-intervals) | 788,011 | 306,578,550,867,069 |

The square window represents about 21.18–21.25% of modeled
Mersenne main work. The [T4 projection](mersenne_crossover_t4.md#full-test-projections)
leaves \(3342.11041-3096.28653=245.82388\) seconds per
380,032-step span for every added cost. That is 0.64685 ms
per main square or 8.076% of its 8.009926 ms price. The
extra 32-bit plane adds one byte per original coefficient to
a 12-byte surface. If time scaled with these bytes alone,
the charge would be 0.66749 ms per square, already 7.85 s
over budget per span before extra checks or product fallback.
At 10M the paired auxiliary length is \(5\cdot2^{18}\).
The binary root fits the norm-one group. Since \(P=2\bmod5\),
the fifth-root step needs the same quadratic decomposition as
the 31-bit field. Actual time depends on memory reuse, arithmetic
and register pressure. Credit zero incremental saving.

## Four-product butterfly

The [opt-in patch](mersenne_winograd.cl) changes the five-point
61-bit transform for the 10M middle only. For the primitive
root \(w\) set \(c_j=(w^j+w^{-j})/2,\ s_j=(w^j-w^{-j})/2\).
Let \(a,b\) be pair sums at indices \((1,4),(2,3)\) and
\(r,v\) the corresponding differences. Since \(c_1+c_2=-1/2\),
the two even parts share \(x_0-(a+b)/4\) and differ by the
sign of \((c_2-c_1)(a-b)/2\). The odd parts share \(s_2(r+v)\)
and add \((s_1-s_2)r\) or \((-s_1-s_2)v\).

The [host comparison](mersenne_winograd.py) verifies the pinned
source digest, checks inclusive bounds through \(2^{64}-1\),
and compiles both portable arithmetic modes in temporary folders.
For inputs through \(2^{61}-1+7\), 32,768 edge and 8,192 seeded
scalar cases matched stock and direct DFTs in each mode and
passed inverse checks. Products per scalar transform fall from
seven to four, wide reductions from four to three. At two
passes of \(N/5\) scalar transforms this removes 12,582,912
wide products and 4,194,304 wide reductions per main square.
The next comparison should isolate this change on the same
resident GPU plan, including registers, spills and final checks.

~~~sh
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_folded_correction.py --coverage
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B mersenne_winograd.py
~~~

The M4 runs took 1.47 wall and 1.42 CPU seconds with
113,082,368 bytes peak RSS for correction including the census,
and 0.62 wall and 0.49 CPU seconds with 61,161,472 bytes peak
RSS for the butterfly. The latter compiles host code. Device
code generation and speed remain open. No Colab time used.
