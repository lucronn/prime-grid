# What the sum across a strip can resolve

For the [midpoint search](grid_record_midpoints.md) set
\(B=2^{59633129}a^2,\ P=2^{136279841}-1,\ N=BP^2-1\).
A **single** value of the ordinary divisor sum \(\sigma\) detects primality.
The sum over the strip \(BP^2-x^2\) has a closed form, but loses the
distinction between \(x=1\) and many other locations. [Replay](grid_record_minus.py)

## Single location

Let \(P\ge 2^{21}\) be prime and \(B\) be a positive even nonsquare
at most \(\sqrt P/4\). Then
\[
            P\mid \sigma(BP^2-1) \iff BP^2-1\text{ is prime}.
\]
At a prime \(\sigma(N)=BP^2\). For the converse, suppose \(N\) is
composite. A proper divisor greater than one congruent to \(1\) or
\(-1\bmod P\) would give \(N=(uP+1)(vP-1)\) with positive even
\(u,v\). Hence \(P\mid v-u\) and \(B=uv+(v-u)/P\).
If \(v\ne u\), then \(B\ge(1-1/P)uv\ge P-1\). Equality of \(u,v\)
would make \(B\) square.

A zero of the divisor sum requires a zero of a local factor
\(1+q+\cdots+q^e=KP\) for a prime power \(q^e\parallel N\).
Thus \(q^{e+1}=1\bmod P\). Odd \(e\) gives a forbidden proper
divisor \(q^{(e+1)/2}=\pm1\bmod P\). For even \(e\ge2\) write
\[
 Y=N/q^e=tP-q,\quad A=q(q-1),\quad KA-t=hP.
\]
Indeed \(q^e=1/q\bmod P\), and expanding the product gives
\(BP=tq^e-(q-1)K\), which gives the last equation after
multiplication by \(q\bmod P\).

If \(q\ge P\) then \(e=2,\ Y\le B\) and
\(0<Y^2-Y+1<P\) would be divisible by \(P\). Hence \(q<P\).
Since \(Y,q\) are odd, \(t\) is even and at least two. Thus
\(Y>P,\ q^e<BP,\ q/P<P^{-1/4}/2\) and
\[
 0<K<1.5q^e/P<1.5B,\qquad
 Kt<1.5 B(1+q/Y)<2B,\qquad t<2B<P.
\]
If \(h=0\), then \(q\mid t\) and \(q\mid Y\), contradicting exact
multiplicity. Therefore \(h>0\).

* For \(e=2\), \(A=-(2q+1)\bmod P\) and \((2q+1)^2=-3\bmod P\).
  Hence \(P\mid t^2+3K^2\), strictly between zero and \(11B^2<P\).
* For \(e\ge6\), \(hP<1.5B(BP)^{1/3}<P\).
* For \(e=4\), \(q^2>\sqrt{2P/3}\) and \(q<P^{3/8}/\sqrt2\).
  Use \(KP=A(q^2+2q+3)+4q+1\) and \(hKP=K^2A-Kt\).
  Then \(A\mid h(4q+1)+Kt\). This positive remainder divided by
  \(q^2\) is less than
  \[
       7.5 Bq/P + 2B/q^2
       < \frac{7.5}{4\sqrt 2}\,2^{-21/8}+\sqrt{3/8}<0.83.
  \]
  This contradicts \(A/q^2=1-1/q\), since \(q\ge37\).

This includes repeated prime factors. The replay checked 1,262 labels
with four values of \(P\), including 232 with repeated factors and
69 primes. At \(P=2097397\), both the square \(B=4\) and the
oversized nonsquare \(B=4P+2\) give composite false positives outside
the hypotheses. In the small controls FLINT took a median 0.0060 CPU
seconds to compute all the divisor sums and 0.00010 seconds for
direct primality tests. Computing a single large sum efficiently is open.

## An independent certificate

Write \(V_0(t)=2,\ V_1(t)=t,\ V_{i+1}(t)=tV_i(t)-V_{i-1}(t)\).
It suffices to exhibit
\[
             \gcd(t-2,N)=1,\qquad V_P(t)=2\bmod N .
\]
For any prime \(q\mid N\), take a root \(z\) of
\(z^2-tz+1\) in \(\mathbf F_{q^2}\). Since \(V_i=z^i+z^{-i}\),
we have \(z^P=1\) and \(z\ne1\). Frobenius fixes \(z\) or takes it
to \(1/z\), so \(P\mid q-1\) or \(P\mid q+1\). The proper divisor
exclusion forces \(q=N\). To generate a witness at a prime, try
\(t=V_{BP}(u)\) with \(u^2-4\) a quadratic nonresidue, changing
\(u\) if \(t=2\bmod N\). This verified all 69 control primes.
The computation still requires large modular powers at prize size.

## Complete sum

Suppose \(4\mid B,\ 0<B<P\). Write \(F(M)=\sum_x\sigma(M-x^2)\)
over positive odd \(x<\sqrt M\). If \(r_5\) counts ordered signed
representations by five squares, then
\[
 F(M)=(r_5(M)-r_5(M/4))/20 \qquad(4\mid M).
\]
The representations left after removing the all-even ones have four
odd coordinates. Restricting the first to be odd selects four fifths.
Jacobi's four-square identity counts these as \(16F(M)\) with both signs.

The [weight 5/2 recurrence](grid_record_moment.md#the-unweighted-eigenvalue)
at \(B/4\) gives \(F(BP^2)=(1+P^3-P(B/P))F(B)\), with the Legendre
symbol \((B/P)\). For \(P\mid x\) the summands have form
\(\sigma(P^2(B-y^2))=(1+P+P^2)\sigma(B-y^2)\). Consequently
\[
 \boxed{\displaystyle
 \sum_{\substack{0<x<P\sqrt B,\ x\ {\rm odd}\\P\nmid x}}
           \sigma(BP^2-x^2)=P\left(P^2-P-1-(B/P)\right)F(B).}
\]
All 111 direct checks agreed. At the record exponent \((B/P)=1\)
and \(F(B)\) reduces by the same recurrence to a product over the
small prime powers of the midpoint \(a\). The entire sum vanishes
modulo \(P\) at every label, regardless of primality. For a check
at \(P=8388617,\ B=72\), the terms at \(x=1,2P-1,2P+1\) have
residues \(0,5410515,5600694\), although all three squares agree
modulo \(P\).

## Sharp limit for extracting one term from polynomial moments

Consider arbitrary integer weights \(c_x\) over the same strip,
with or without the restriction \(P\nmid x\). Even access to
**every** sum \(\sum_x x^{2j} c_x\bmod P^k\), \(j\ge0\), requires
at least \(k=h+1\) to recover \(c_1\bmod P\) in general. Here
\[
 m=\#\{x>0\text{ odd}:x<P\sqrt B\},\qquad
 h=\lfloor m/P\rfloor+\lfloor(m-1)/P\rfloor .
\]

There are exactly \(h\) other positive odd \(x\) with
\(x^2=1\bmod P\). They are \(2Pt\pm1\) in range, \(t>0\).
On these and \(x=1\), put \(y_x=(x^2-1)/P\). The residues
\(0,\pm4t\bmod P\) are distinct since \(B<P\).
For \(h>0\), put
\[
 c_x=\left(\prod_{u\ne x}(y_x-y_u)\right)^{-1}\bmod P^h
\]
on this set of \(h+1\) positions and zero elsewhere. Lagrange
interpolation at the \(y_x\) gives \(\sum_x c_x y_x^i=0\bmod P^h\)
for \(0\le i<h\). Expanding \((1+P y_x)^j\) makes every moment
zero modulo \(P^h\), with \(c_1\) a unit. Thus these inputs and the
all-zero inputs are indistinguishable even by nonlinear processing.

Conversely, the polynomial \(\prod_{x\ne1}(z-x^2)\) over all other
positions vanishes off the target. At \(z=1\) its valuation is
exactly \(h\), so precision \(P^{h+1}\) suffices in principle.
The replay checked the bound on 66 strips. At the smallest midpoint
\(h>2^{29816586}\), already prohibitive. This bound concerns
general polynomial projections. A method exploiting the actual
divisor sums would need additional structure.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_minus.py
~~~
