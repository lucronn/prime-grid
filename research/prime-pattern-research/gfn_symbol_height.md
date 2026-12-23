# Finite formal product ambiguity at the physical GFN height

## Protocol · December 21, 2026

The [aggregate theorem](gfn_symbol_product.md) gave asymptotic
support after a fixed smooth-order projection. Test a quantitative
version giving the selector the aggregate on every rational
prime through 68,299, together with both high and low bits of
the candidate. Use the explicit Chebotarev bound conditional
on the generalized Riemann hypothesis for the required Dedekind
zeta functions. State exactly which information the matching
product still fails to satisfy.

* Verify the physical width, prime count, primorial, conductor,
  degree, discriminant and both endpoint error estimates by
  small exact arithmetic. Target arbitrary positive high width
  h and low width \(t\ge48\) with \(h+t\le165725000\).
  Use a first prime between \(2^{200000}\) and \(2^{200001}\)
  and a second near N divided by the first. Fix the first
  class so its 68,299-smooth part of q minus one equals A.
  Make the second part exactly 3A and force the complementary
  symbol row. Also check the alternate near-square construction
  for all prescribed base-axis cells modulo \(A^2\operatorname{rad}
  (\operatorname{oddpart}D)\).
* As a finite arithmetic control use A = 8, all four axes
  through seven, 16 low and 12 high bits. Take the first two
  FLINT-proven primes \(N=(35\cdot2^s)^4+1\) for integer
  \(16\le s\le200\). Use the least prime above 1,000 in the
  prescribed first class, with residues 2 modulo five and 4
  modulo seven. Scan the first 200,000 second-class positions
  on the roomier side, stopping at the first prime satisfying
  the entire formal row. Stop at the side boundary if reached.
  Require two matches, exact low and high bits, the prescribed
  smooth parts, all four row sums and two nondivisors. A failed
  toy search would limit the example. The analytic statement
  uses the much larger physical height.
* Check the constants and applicability independently. Reject
  the finite implication if the explicit main term fails to
  dominate both endpoint errors plus the excluded divisors.
  Charge no change to actual discovery odds from formal
  competitors. Use no full-size powers, accelerator or cloud.

## Finite implication and its scope

Set \(A=2^{24},\ B=256D,\ N=B^{A/2}+1\) on the retained
[doubled grid](gfn_doubled_order.md). Let \(P\) be the product
of all primes through \(Y=68299\). On **all 6,796 rational
prime axes** through Y take any admissible aggregate U for
\(N\bmod W,\ W=2^t P/2\). As before, use zero exponents for
axes outside B. Every prime divisor of N exceeds A, hence
\(\gcd(N,W)=1\). Assume GRH for the Dedekind zeta functions
of the finite extensions used below.

For \(t\ge48,\ h\ge1,\ t+h\le165725000\) there are distinct
primes \(q_1,q_2\), neither dividing N, such that

* both pass the complete Y-smooth projection of the order
  condition and the oriented rows sum to U modulo A,
* \(q_1q_2=N\bmod W\) and \(q_1q_2\) has the same bit length
  and leading h bits as N,
* \(2^{200000}<q_1\le2^{200001}\) and
  \(0<|q_1q_2/N-1|\le2^{-h-2}\).

For example one may keep all **67,108,864** low bits guaranteed
by the base shift and **98,616,136** leading bits at once.
This is a failure of a particular formal necessary-condition
test. The comparison product itself need not be a generalized
Fermat candidate. The predicates omit the rough order test
\(\beta=B\bmod q_i\), exact equality to N and any deductions
using the intervening digits. A rule using those omitted data
falls outside the result.

## Explicit interval estimate

For a Galois field E over the rationals let \(n=[E:\mathbb Q]\),
\(r_E=|\operatorname{disc}E|^{1/n}\) and let C be a single
nonempty Frobenius conjugacy class. On GRH the number of
unramified rational primes through y in this class satisfies
\[
 \left|\frac{n}{|C|}\pi_C(y)-\int_2^y\frac{dz}{\log z}\right|
 \le \sqrt y\,n\left[
 \left(\frac1{2\pi}+\frac3{\log y}\right)\log r_E+
 \frac{\log y}{8\pi}+\frac1{4\pi}+\frac6{\log y}\right].
\]
The second inequality in the original corollary counts primes
without logarithmic weights. [Grenié and Molteni, Corollary 1.2,
page 3](https://arxiv.org/pdf/1709.07609#page=3)

Each interval used below lies in \([X/2,2X]\) and has length
at least \(X2^{-b}\). At either endpoint
\(2^{16}<\log y<2^{28}\) and \(\log r_E<2^{27}\). Thus
the bracket is below \(2^{29}\). The two errors together
are below \(2^{31} n\sqrt X\), while the integral difference
is at least \(X2^{-b-28}\). If \(X\ge2^x,\ n<2^l\),
the main term exceeds the error by a factor greater than
\[
 2^{\lfloor x/2\rfloor-b-28-l-31}.
\]
When the exponent exceeds one, more than \(2^{x-b-28-l-1}\)
primes are in the interval, using \(|C|\ge1\). Comparing at
the same X keeps this bound valid across all candidate widths.

For conductor M divisible by m and all quadratic conductors
of the axes, put \(F=\mathbb Q(\zeta_M)\) and
\(E=F(p_i^{1/m}:1\le i\le d)\). Here m is the exact smooth
part of \(q-1\). By the [Kummer argument](gfn_symbol_product.md)
\(n=\varphi(M)(m/2)^d\), so every adjoining step has degree
\(j=m/2\). Its monic minimal polynomial is \(T^j-\sqrt{p_i}\).
The relative discriminant divides the polynomial discriminant
generated up to sign by \(j^j(\sqrt{p_i})^{j-1}\).
Taking norms and using the tower formula, each step multiplies
the root discriminant by at most \(j\sqrt{p_i}\). Hence
\[
 n\le Mj^d,\qquad r_E\le Mj^d\sqrt{\prod p_i}.
\]
The starting cyclotomic root discriminant is at most M.
The field is Galois over the rationals since it contains the
m-th roots of unity. A fixed smooth pass and row over an
admissible class correspond to a nonempty union of conjugacy
classes. One class suffices. It is enough to fix the rough
cofactor u modulo A since the row is \(u e_i/t'\bmod A\)
for an orientation unit \(t'\), and the pass only tests
the dot product modulo m.

## Constructing the two classes

The [driver](gfn_symbol_height.py) verifies \(P<2^{98099}\)
and \(2^{332192806}<N<2^{333192839}\). First take the
following progression for \(q_1\) modulo \(2^{25}P/2\).

* Take \(q_1=1+A\bmod 2A\) and \(q_1=2\bmod3\).
* At each odd prime dividing B, prescribe a nonidentity
  square except at one odd exponent where a nonsquare is
  prescribed. All these primes are at least five. Such an
  exponent exists by primitivity. Since N is one at each
  such prime, these prescriptions also avoid N.
* At every remaining prime through Y above three, avoid
  \(0,1,N\) in the corresponding residue field.

The exact smooth part of \(q_1-1\) is A. Reciprocity gives
\((B/q_1)=-1\), so \(B^{(q_1-1)/A}\) has exact order A.
The first formal pass is automatic and we may read its row
after choosing the prime. Use the cyclotomic field alone.
With \(x=200000,\ b=0,\ l=98123\) the margin exponent is
1,818 and the count exceeds \(2^{101848}\). At most 1,665
primes in this interval could divide N by its bit length.
Choose a nondivisor.

Set \(c_2=N/q_1\bmod W\) by modular inversion. Its dyadic
valuation \(v_2(c_2-1)\) is 24 since \(N=1\bmod2A\).
At three, \(N=2\bmod3\) makes \(c_2=1\bmod3\). Lift to 4
modulo nine. For every other odd prime through Y the first
class avoided N, hence \(c_2\ne1\) there. Thus \(m=3A\)
exactly. The class modulo \(M=3W\) fixes u modulo A, since
\(mA\mid M\). The complementary row is admissible by the
subgroup identity. Its existence in this refinement follows
from the Kummer lift count. This step works even when
\(t>v_2(N-1)\).

Now \(j<2^{25},\ d=6796\), so \(n<2^{t+268001}\) and
\(r_E<2^{t+317051}\). Put \(X=N/q_1>2^{331992805}\).
If N has w bits then its leading-h-bit bin has width
\(2^{w-h}>N2^{-h}\). Take the roomier side and use an
interval abutting X on that side with \(b=h+2\). Every
product in this interval stays strictly inside the bin.
The minimum margin exponent is 3,340 and the count is
greater than \(2^{165999773}\). Exclude actual divisors.
This proves the three assertions without constructing any
of the physical auxiliary primes.

## A balanced pair with prescribed individual rows

An independent check considered just the prime axes of B,
\(W_0=A^2\operatorname{rad}(\operatorname{oddpart}D)<2^{80}\)
and **any prescribed admissible pair of classes and rows**
with the desired product and sum. There are at most nine
axes including two, by multiplying the first nine possible
odd primes beginning at five. In each class choose the
smallest possible valuations at primes through Y. Lift the
saturated ones by one digit and take 2 modulo any missing
odd prime. Then \(m\mid W_0\) and
\(M=\operatorname{lcm}(W_0,Am,mP)\mid W_0P2^{23}\).
The above field bounds give \(l=98913\) and root discriminant
below \(2^{98933}\).

Take \(X=\sqrt N,\ x=166096403,\ \eta=2^{-82949200}\).
Use the two intervals
\(X(1-\eta/2,1-\eta/4]\) and
\(X(1+\eta/16,1+\eta/8]\).
Their products lie just below N within relative distance
\(\eta/2\). Interchange the offset sizes to put products
above N instead. Here \(b=82949204\) gives margin exponent
25 and more than \(2^{83048257}\) primes per chosen cell.
Again remove any divisors of N. This balanced result concerns
fewer axes and a smaller CRT modulus than the first one.

## Finite checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symbol_height.py
~~~

The first two eligible prime shifts were 100 and 168.
Both had \(q_1=6857\) and second progression 4,661,113
modulo 20,643,840. Both products matched the high word
2,930, low word 1 and all the odd axis classes. Rows on
two, three, five and seven were (0,1,5,4) and (0,6,3,4),
summing to (0,7,0,0) modulo eight. Both pairs consisted
of proven nondividing primes. The signed gaps determine the
second primes exactly by \(q_2=(N+\text{gap})/6857\).

| Shift | Positions | Probable primes | Smooth passes among them | Second prime bits | Signed gap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 13,943 | 185 | 52 | 408 | −1,973,622,442,229,760 |
| 168 | 29,226 | 251 | 95 | 680 | −4,136,981,695,365,120 |

An independent base-three Proth scan and FLINT checks gave
the same results. A separate base-1,280 control with A = 8,
Y = 5, six low and eight high bits covered all 16 admissible
aggregate rows among 243 projected passes. Each row appeared
10 to 20 times.

The final low-priority M4 replay used 1.38 CPU / 1.53 wall
seconds, peak RSS 43,663,360 bytes. I stopped an earlier
version that proved every intervening prime after 22.09 CPU /
23.17 wall seconds. The revised scan checks necessary conditions
first and proves each matching prime with FLINT. Peak RSS across
both was 43,991,040 bytes. Independent completed runs used
about 2.57 CPU seconds, plus an interrupted run exceeding ten
wall seconds with no exact CPU reading. Retrieving and rendering
the original corollary took .17 timed CPU seconds. No accelerator,
cloud calculation or full-size verdict. The conditional
[discovery price](gfn_prefix_recovery.md) receives no credit.
