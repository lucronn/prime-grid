# A short character sum at the first trace reduction

## Scope

The [first reduced pair](prime_trace_feature.md) has prefix length
28. Every raw signed pair sum or difference there has magnitude
below \(2^{447000000}\), even with the zero sentinel or the larger
neighbor. Its Jacobi symbol modulo a label equals the symbol of
its Euclidean remainder. A single numerator of this size goes
beyond the [completion estimate](prime_trace_characters.md).

Use \(K=2^{166096853}\), \({\rm e}(x)=\exp(2\pi\mathrm i x)\).
Let \(c\) be squarefree, supported on primes above 1129, with
\[
             2^{300000000}<c<2^{447000000}.
\]
Write \(\chi_c\) for the product of the Legendre symbols at its
prime divisors, with the usual value zero at a nonunit. For any
interval \(I\) of at most \(K\) consecutive integers, any integer
\(\beta,h\), and \(1\le Q\le 2^{200000}\),
\[
 \left|\sum_{j\in I}\chi_c(j+\beta){\rm e}(hj/Q)\right|
                   <K\,2^{-1337094}.                         \tag{1}
\]
The phase denominator can share factors with \(c\). The argument
is an explicit fourth-order Burgess amplification. It uses the
standard [prime-field multiplicative Weil bound](splits.md).
All other estimates below are elementary.

## A complete eighth moment

Put \(A=2^{122200000},\ B=2^{42400000}\) and \(w=\omega(c)\).
In increasing order the prime divisors exceed \(2i\) at position
\(i\), so \(c\ge 2^w w!\ge(2w/\mathrm e)^w\), with
\(\mathrm e=\exp(1)\) here. Thus \(w<19000000\), since
\(38000000/3>2^{23}(3/2)\) and \((3/2)^{12}>2^7\).
In particular
\[
     \sum_{p\mid c}p^{-1/2}\le 2\sqrt w<8800 .
\]
For any \(|z_b|=1\), the moment
\[
  M_8=\sum_{x\bmod c}\left|\sum_{b=1}^B z_b\chi_c(x+b)\right|^8
\]
satisfies
\[
 M_8\le 4^8 cB^4+
 8\cdot7^w\sqrt c\, B^8
           \left(\prod_{p\mid c}(1+p^{-1/2})\right)^7
                  <2^{616600017}.                           \tag{2}
\]

Indeed expand the eighth power and take the absolute value of
the complete sum for each tuple. A tuple with no value occurring
exactly once uses at most four values. There are at most
\(4^8 B^4\) such tuples. Otherwise designate one of eight singleton
positions, calling its value \(b_1\). Put
\(\Delta=\prod_{i=2}^8(b_i-b_1)\ne0\). At \(p\nmid\Delta\) the
polynomial \(\prod_i(x+b_i)\) has a simple root. Keeping its \(k\)
distinct odd-multiplicity roots gives a squarefree polynomial with
Weil bound \((k-1)\sqrt p\). Restoring any missing zeros costs at
most \((8-k)/2\), so the bound is at most \(7\sqrt p\). At
\(p\mid\Delta\) use \(p\). CRT thus bounds the complete sum by
\(7^w\sqrt c\sqrt{(c,\Delta)}\).

The last square root is bounded by the product of
\(\sqrt{(c,b_i-b_1)}\) for \(i=2,\ldots,8\). For each fixed
\(b_1\),
\[
 \sum_{\substack{1\le b\le B\\b\ne b_1}}\sqrt{(c,b-b_1)}
 \le \sum_{d\mid c}\sqrt d
 \left(\left\lfloor\frac{b_1-1}d\right\rfloor+
       \left\lfloor\frac{B-b_1}d\right\rfloor\right)
 \le B\prod_{p\mid c}(1+p^{-1/2}).
\]
Together these prove the first inequality in (2). For the second,
\(7^{16}<2^{45}\), and \(\exp(7\cdot8800)<2^{90000}\).
The two terms are below \(2^{616600016}\) and
\(2^{616227503}\), respectively.

## Counting the shifted arguments

Translate \(I\) to absorb \(\beta\), costing a constant phase.
Use all \(1\le u\le A\) coprime to \(c\). Their number \(U\)
is at least
\[
     A\varphi(c)/c-2^w\ge A/(w+1)-2^w>A2^{-26}.
\]
The first inequality is inclusion-exclusion, the second follows
by bounding the \(i\)-th inverse Euler factor by \((i+1)/i\).
For \(x\bmod c,\ t\bmod Q\), let \(\nu(x,t)\) count pairs
\((j,u)\) with \(j\in I,\ j\equiv ux\bmod c,\ u\equiv t\bmod Q\).
Then
\[
 \sum_{x,t}\nu(x,t)\le UK,\qquad
 \sum_{x,t}\nu(x,t)^2\le 2^{28}AK.                            \tag{3}
\]
For the second inequality drop the agreement modulo \(Q\).
For fixed \(u,v\) the resulting relation is
\(jv-j'u\equiv0\bmod c\). As \(j,j'\) run over the interval
the left side varies over a range shorter than \(2AK<c\),
so at most one multiple of \(c\) is possible, even on a translated
interval. For each such value, solutions in the box number at
most \(1+K(u,v)/\max(u,v)\) by the step of the integer solutions.
The total is at most
\[
 A^2+2K\sum_{v\le A}\frac1v\sum_{u\le v}(u,v)
 \le A^2+2K\sum_{v\le A}\sum_{d\mid v}1
 \le AK(3+2\log A)<2^{28}AK .
\]

Average the original sum after shifting by each \(ub\),
\(1\le b\le B\). The error at either end totals at most
\(2AB\), including when the interval is shorter than the shift.
Since \(\chi_c(j+ub)=\chi_c(u)\chi_c(x+b)\), taking absolute
values after summing over \(b\) bounds the averaged sum by
\[
 \frac1{UB}\sum_{x,t}\nu(x,t)
             \left|\sum_{b=1}^B{\rm e}(htb/Q)\chi_c(x+b)\right|.
\]
Hölder with exponents \(4/3,8,8\) applied to
\(\nu^{3/4},\nu^{1/4}\) and the absolute inner sum bounds its
eighth power, **after normalization by \(K\)**, by
\[
 \frac{(UK)^6(2^{28}AK)\,Q\,2^{616600017}}{(UBK)^8}
 \le\frac{2^{80+200000+616600017}}{AK B^8}
 =2^{-10696756}.
\]
Here \(\log_2(AKB^8)=627496853\). The eighth root contributes
\(2^{-1337094.5}\). The endpoint error is at most
\(2AB/K=2^{-1496852}\). This proves (1).

## Repeated powers and one Jacobi observation

On one fixed [prefix interval](prime_trace_characters.md) let
\(N_e=A_e+ma\) and let a nonzero signed numerator \(T\) have
\(|T|<2^{447000000}\). By reciprocity the symbol \((T/N_e)\)
is a fixed sign times the character from primes above 1129
occurring to odd exponent, times unit indicators for primes
above 1129 occurring to positive even exponent. Denote their
respective squarefree products by \(c,M\). The sign at \(-1,2\)
and wheel primes is fixed. For \(T=0\) the answer is constant.

Consider a nonconstant sieve phase \({\rm e}(ha/Q)\) in lowest
terms with \(1<Q\le2^{200000}\) and \((Q,mcM)=1\). In the mask
expansion, \(d\mid M\) fixes one residue \(a=a_0+dj\) since
\((d,m)=1\). The character then has the form in (1) up to a
constant sign, because \(md\) is a unit modulo \(c\). The rational
phase retains its denominator. If \(1\le c\le 2^{300000000}\),
the [completion estimate](prime_trace_characters.md) instead gives
at most \(\sqrt c(Q+2+\log c)<K2^{-1337094}\), also for \(c=1\).

Every term is bounded both by \(K2^{-1337094}\) and by its
length \(K/d+1\). The smaller bound is at most
\(K2^{-668547}/\sqrt d+1\). Consequently the whole twisted sum
for the symbol is at most
\[
 K2^{-668547}\prod_{p\mid M}(1+p^{-1/2})+2^{\omega(M)}
                  <K\,2^{-655800},                           \tag{4}
\]
using \(\exp(8800)<2^{12700}\). The square of the symbol has
only masks, and obeys the same estimate with \(c=1\) and mask
support \(cM\). The constant function obeys it as well.
For one ternary answer the three indicator expansions
\(1-x^2,(x^2+x)/2,(x^2-x)/2\) have total absolute weight four.
This argument never enumerates the prime divisors in an actual
search. Multiple unrelated large numerators are outside (4).

For example, permit one such answer per draw, all prefix-29
indices, and at most \(2^{400000}\) independent draws under the
[same selection and feedback restrictions](prime_trace_characters.md).
With \(z=100000\) the sieve has absolute coefficient sum at most
\(2^{200000}\). The inverse product through \(2^{28}\) used
there, times \(\exp(447000000/(28\cdot2^{28}))\), is below 38.
On each leaf charge the sieve constant against the true leaf
mass. For a fixed output position those masses sum to at most
one across the winning draws, by fixing the other independent
anchors in turn. The absolute errors pay for every draw, every
prefix interval and the three answer expansions. Thus the chance
of a prime in six proposals is at most
\[
       6\left(\frac{38}{100000\log2}
                  +2^{400000+54+2+200000-655800}\right)<.0033 .
\]
This is a probability ceiling with all observations and proof
work granted free. It uses no production timing or sample of
prime labels.
