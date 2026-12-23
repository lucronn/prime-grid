# Reading a quantum interference signal without estimating amplitudes

An ideal two-register Fourier experiment produces a score with
conditional mean essentially **1/2 on primes** and at most **1/4 on
composites** in the [sieved Proth list](paired_band.md). The needed
measurement has probability **below \(2^{-321119713}\)** in one run.
The same bound holds for any one fixed primitive linear relation
between the measured frequencies.
This rules out obtaining enough samples by repeating that procedure.
[Two independent Fourier calculations](proth_projection.py)

## Which outcomes give the signal?

Write \(U\) for the units modulo \(n\), \(\phi=|U|\), \(\chi\) for
the Jacobi symbol and \(e_n(z)=\exp(2\pi i z/n)\). Grant preparation
of the state
\[
       \frac1{\sqrt\phi}\sum_{v\in U}\chi(v)|v,v^{-1}\rangle .
\]
Transform both registers by the additive quantum Fourier transform.
The joint frequency probability is
\[
   P(a,b)=\frac1{n^2\phi}
          \left|\sum_{v\in U}\chi(v)e_n(av+b/v)\right|^2.
\]
Accept a reading when \(a=b=t\). For a unit \(t\), the
[quadratic Gauss sum calculation](../folded-salie/proof.md) gives
\[
  M(t)^2=\frac1n\left|\sum_{v\in U}\chi(v)e_n(t(v+v^{-1}))\right|^2
         =\left|\sum_{x^2=1\bmod n}e_n(2tx)\right|^2 .
\]
Indeed impose \(x^2=1\) by additive orthogonality. The linear
coefficient \(2t\) kills all nonunit quadratic coefficients. Complete
the square for a unit coefficient \(u\), then set \(u=-tv\).
The Gauss factor has magnitude \(\sqrt n\) and its common phase
disappears on squaring. The conditional law samples in proportion
to \(M(t)^2\) for the first expression defining \(M\), including
nonunits. Its overall normalization is computed below.

For a unit reading use score \(\cos(8\pi t/n)\), otherwise zero.
By CRT write \(t/n=\sum_i t_i/d_i\bmod1\) for the maximal prime
powers \(d_i=q_i^{e_i}\) in \(n\). Here \(t_i=t(n/d_i)^{-1}\bmod d_i\).
On units the weights factor as
\(\prod_i(2+2\cos(8\pi t_i/d_i))\), since each prime power has
the two roots \(1,-1\). On a local unit grid, the sum of the first
or second cosine harmonic is \(\mu(d_i)\), by subtracting the
multiples of \(q_i\) from the full grid. Sine sums vanish. Hence the
sum of the weights times the score over all units is
\[
                 \prod_i \big(\varphi(d_i)+3\mu(d_i)\big).
\]

## Exact normalization and probability

Put \(C(s)=\sum_{v+v^{-1}=s}\chi(v)\) over units. Parseval gives
\(\sum_t M(t)^2=\sum_s C(s)^2\). For a collision between \(v,w\)
the congruence is \((w-v)(wv-1)=0\bmod n\). At every prime the two
residues agree or are reciprocals, so \(\chi(v)\chi(w)=1\).
Consequently this squared norm counts ordered collisions and factors
over the prime powers.

Modulo \(q^e\) the units outside \(\pm1\bmod q\) contribute
\(2q^{e-1}(q-3)\) pairs, since one factor in the congruence is a unit.
Near either sign, \((w-v,wv-1)=(x,y)\) runs bijectively over pairs
of multiples of \(q\). Each pair lifts uniquely from that sign at
each power of \(q\) because the Jacobian determinant is a unit
\(\pm(w+v)\). For \(x=0\) there are \(q^{e-1}\) choices of \(y\).
For each valuation \(1,\ldots,e-1\) of \(x\) there are
\((q-1)q^{e-1}\) pairs with \(xy=0\bmod q^e\). Adding both signs gives
\[
 \sum_t M(t)^2=\prod_{q^e\parallel n} 2q^{e-1}(e(q-1)-1),
 \qquad
 \Pr(a=b)=\frac1n\prod_{q^e\parallel n}2\left(e-\frac1{q-1}\right).
\]
Dividing the score sum by this norm gives \((p-4)/(2(p-2))\)
at a prime. Each local ratio has magnitude at most \(1/2\). Every
composite in this family has at least two distinct prime divisors
by the [proper-power exclusion](proth_unit.md), so its conditional
mean has magnitude at most \(1/4\).

Every prime factor exceeds \(2^{30}\), and
\(2^{332192807}<n<2^{332192839}\). Thus
\(\Omega(n)=\sum e_i\le11073094\). Using \(2e\le2^e\) proves the
stated probability bound. Even the square-root improvement of ideal
amplitude amplification would leave an exponential cost.

## Other linear relations

For \(L=\alpha a+\beta b\bmod n\) assume
\(\gcd(\alpha,\beta,n)=1\). The probability law splits by CRT with
unit rescalings. At \(q^e\), let \(F(r)=\mathbb E e_{q^e}(rL)\).
Orthogonality gives a sum over pairs
\(w-v=r\alpha,\ w^{-1}-v^{-1}=r\beta\bmod q^e\)
weighted by signs and divided by \(\varphi(q^e)\).
For \(r\ne0\) write \(r=q^{e-h}u\), \(q\nmid u\). The two
differences have equal valuation. Unless both coefficients are
units there are no such pairs. Otherwise \(|F(r)|\) is at most the
number of solutions of
\[
             (2v+r\alpha)^2=(r\alpha)^2-4\alpha/\beta\bmod q^h
\]
divided by \(\varphi(q^h)\), allowing for all lifts of \(v\).
For \(h<e\) the right side is a unit, giving at most two solutions.
At \(h=e\), extend the root count to all \(r\), including nonunits.
There are exactly \(\varphi(q^e)\) solutions in \((x,r)\) to
\((x-r\alpha)(x+r\alpha)=-4\alpha/\beta\). Choose the first factor
as any unit. This fixes the second factor and then both variables.
Thus the unit frequencies contribute at most one in total, giving
\[
       \sum_r |F(r)|\le 1+2(e-1)+1=2e\le2^e .
\]
Fourier inversion and CRT bound every single value's probability
by \(2^{\Omega(n)}/n\), including values chosen separately for each
candidate.

A further bound concerns reading a whole linear projection. For
\(e=1\) each nonzero frequency has magnitude at most \(2/(q-1)\),
and their total magnitude is at most one by the factorization above.
Thus \(\sum_{r\ne0}|F(r)|^2\le2/(q-1)\). For \(e\ge2\)
the terms with \(h<e\) contribute at most \(4q/(q-1)^2\).
The sum of squared root counts over all right sides modulo \(q^e\)
counts solutions to \(x^2=y^2\), equivalently pairs with zero product
after the invertible map \((x-y,x+y)\). Counting by valuation gives
\(q^{e-1}(q+e(q-1))\). Each right side in the displayed square
equation occurs for at most two unit frequencies, by lifting the two
possible unit square roots. Thus the unit frequencies contribute at most
\(2q^{e-1}(q+e(q-1))/\varphi(q^e)^2\le6/(q-1)^2\).
Writing \(a=1/(q-1)\), the local total including zero is bounded
by \((1+2a+3a^2)^e\) since for \(e\ge2\) this covers
\(1+4a+10a^2\). By CRT and Parseval, for \(P_L\) the projection law,
\[
 n\sum_l P_L(l)^2
 \le \prod_{q^e\parallel n}\left(1+\frac2{q-1}+\frac{3}{(q-1)^2}\right)^e
 \le \exp\left(11073094\left(\frac2{2^{30}}+\frac3{2^{60}}\right)\right).
\]
Cauchy–Schwarz bounds total variation from uniform by
\(\tfrac12\sqrt{n\sum_l P_L(l)^2-1}<0.073\).
The single-value bound is the relevant one for selecting a specified
line. Nonlinear processing of both registers has separate constraints.

## Replay

The one-dimensional Fourier calculation matched all 18,796 unit
frequencies at 41 moduli \(17\bmod24\) below 1,000 and another 4,484
unit frequencies at 11 inputs with repeated factors. It checked the
normalization and conditional mean separately. Direct two-dimensional
transforms checked the point-mass and squared-norm bounds on 8,712
primitive projections over nine small moduli. The numerical tolerance
for the individual squared readings was \(10^{-8}\).

    rtk proxy nice -n 19 python3 -B proth_projection.py
