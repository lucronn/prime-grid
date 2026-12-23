# One collision product for an entire Proth progression

The [unit parity](proth_unit.md) can be recovered for every member
of the [screened list](paired_band.md) using a single integer \(W\).
The exponents defining it depend only on the common scale and the
upper bound on multipliers. For each input \(n\),
\[
 \#\{x:n/6<x<n/3,\ \gcd(x,n)=1\}\bmod 2
   = [\gcd(n,W)=1] = [n\text{ is prime}].
\]
The construction adapts the Lehman approximation and the baby-step /
giant-step method in [Harvey's deterministic factorisation algorithm](https://arxiv.org/abs/2010.05450).
It still takes more than \(2^{66\,438\,613}\) giant slots here.
Even one dense residue modulo the product of all 7,826,559 inputs
occupies about 325 decimal TB. This approach gives no time saving
over direct Proth tests. [Reproduction](proth_shared.py)

## The common exponents

Use \(B=v2^m\), \(n=1+Bu\), \(1\le u\le U\), where \(m\ge3\),
\(v\) is odd, \(B\equiv1\bmod3\), \(u\equiv1\bmod6\) and
\(vU<2^m\). The prize list uses \(v=5^{24}\), \(m=332\,192\,752\)
and \(U=6\cdot2^{27}-5\). Write \(X=1+BU\). Choose an integer \(M\)
with
\[
 M^5\ge XU^3,\qquad M\ge\max(8,U),\qquad
 B\ge4M^2,\qquad M^2<2^m,\qquad
 2\sqrt{2MB}+M^{3/2}/4+2M<2^m.                              \tag{1}
\]
Define \(F(Z)=\prod_{s=0}^{M-1}(Z-3^s)\). Use both of these lists of
giant exponents \(E\), retaining repetitions.

* Take \(E=jM\) for \(1\le j\le M\).
* For all positive \(c,b\) with \(r=cb\le2M\), set
  \[
   L_0=\lfloor2\sqrt{rB}\rfloor-\lceil\sqrt M\rceil,\qquad
   J=\left\lceil\tfrac14\sqrt{M/r}\right\rceil .
  \]
  For \(0\le j\le J\) take \(L=L_0+jM\) and \(E=cB+b-L\).

Set \(W=\prod_E F(3^E)\). The second list uses the index \(c\) to
absorb the unknown multiplier \(u\). In particular every candidate
is exposed even to the exponents with \(u\nmid c\). Prime safety
for all those extra exponents is essential.

## Why primes survive

Each \(n\equiv17\bmod24\). If \(n\) is prime, Euler's criterion gives
\(3^{(n-1)/2}\equiv-1\bmod n\), since \((3/n)=-1\).
Thus \(2^m\mid\operatorname{ord}_n(3)\). For the first list
\(1\le E-s\le M^2<2^m\). For the second list, (1) gives
\[
 L_0\ge \lfloor2\sqrt B\rfloor-\lceil\sqrt M\rceil>2M\ge b,
 \qquad
 L+s < 2\sqrt{2MB}+M^{3/2}/4+2M<2^m .
\]
Hence \(E-s=cB-(L+s-b)>0\) is never a multiple of \(2^m\).
Every factor \(3^E-3^s\) is nonzero modulo the prime.

## Why composites collide

Let \(p\) be the smallest prime divisor of a composite input. If
\(p\le M^2\), write \(p-1=jM-s\) with \(1\le j\le M\) and
\(0\le s<M\). Fermat's theorem gives \(p\mid3^{jM}-3^s\).

Otherwise \(n=pq\) with \(p<q\) prime, since \(M^6>X\) and
\(n\equiv2\bmod3\) excludes squares. Put
\[
 R=q/p,\qquad A=\left\lfloor\sqrt{M/(uR)}\right\rfloor .
\]
Here \(uR\le UX/M^4\le M\), so \(A\ge1\).
The \(A+1\) fractional parts of \(0,R,\ldots,AR\) on a circle
have a gap at most \(1/(A+1)\). This yields integers \(1\le a\le A\)
and \(b\ge1\) with \(|aR-b|\le1/(A+1)\). Take \(c=au\). Then
\[
 ab\le a^2R+a/(A+1)<M/u+1,\qquad r=cb<M+u\le2M .
\]
For \(T=aq+bp\),
\[
\begin{aligned}
 0\le T-2\sqrt{abn}
 &=\frac{(aq-bp)^2}{T+2\sqrt{abn}}\\
 &\le\frac{p^2}{4(A+1)^2\sqrt{abn}}
 <\frac{u\sqrt n}{4M\sqrt{ab}}
 \le\frac M4\sqrt{\frac M{cb}} \le JM.
\end{aligned}
\]
The last estimate uses \(u^3 n\le M^5\). Replacing \(abn\) by
\(rB\) inside the square root costs less than one in the center,
since
\[
 0<2\sqrt{abn}-2\sqrt{rB}
 =\frac{2ab}{\sqrt{abn}+\sqrt{rB}}
 <\sqrt{\frac{ab}{uB}}<1 .
\]
Now \(a\le\sqrt M\) and \(\lceil\sqrt M\rceil+2<M\), so
\(0\le T-a-L_0<(J+1)M\). Divide by \(M\) to get a listed
\(j\) and remainder \(s=T-a-L\) with \(0\le s<M\).
The corresponding difference satisfies
\[
 E-s=an+b-T=(p-1)(aq-b).
\]
This gives \(p\mid3^E-3^s\), completing the proof. A gcd equal to
all of \(n\) works just as well here as a proper divisor.

## Cost of the product

For a subset of the progression form \(P=\prod n\) and work in
\((\mathbb Z/P\mathbb Z)[Z]\). Build \(F\) by a product tree and
evaluate it in blocks of \(M\) points by monic remainder trees.
The divisions are valid over a composite modulus, including at repeated
points. Multiply the results modulo \(P\) and use gcds with the
individual inputs. Coprimality among inputs is unnecessary.

Let \(H=\sum_{c\le2M}1/c\) and \(D=\sum_{c\le2M}\lfloor2M/c\rfloor\).
Counting the listed giant slots with multiplicity gives
\[
 G=M+\sum_{cb\le2M}\left(1+\left\lceil\tfrac14\sqrt{M/(cb)}\right\rceil\right),
 \qquad M(4H-3)\le G<M(1+5H).
\]
Indeed \(2M(H-1)\le D\le 2MH\), and
\(\sum_{cb\le2M}(cb)^{-1/2}\le2\sqrt{2M}\,H\) by summing over \(b\)
first. Fast polynomial arithmetic therefore takes
\(\widetilde O(M)\) ring operations, hiding logarithms of \(X\)
including the cost of powering. Each ring element still scales in
width with the total input size.

For the prize scale, strip \(2^m\) from \(XU^3\) to get
\(vU^4+U^3/2^m\), strictly between \(vU^4\) and \(vU^4+1\).
The fifth root has base-two logarithm about \(66\,438\,585.2132\).
Rounding the width up to a power of two gives \(M=2^{66\,438\,586}\),
which satisfies (1). The bounds \(\ln(2M)\le H\le1+\ln(2M)\) give
\[
             2^{66\,438\,613}<G<2^{66\,438\,614}.
\]
The shared list eliminates separate exponent schedules. It leaves
exponential work in the input bit length. Even the direct construction
of \(3^{cB}\) via \(3^{B/2}\) already passes a point at which raising
the common residue to each \(u\) modulo its own \(n\) settles the
[Proth congruence](proth_unit.md).

## Checks

Three blind calculations passed only \(P,B,M\) into the product
routine, followed by individual gcds. All eight results agreed with
FLINT primality checks and the base-three Proth congruence. The first
batch also checked every polynomial evaluation by direct multiplication
and counted coprime integers in each interval.

| \(m\) | \(v\) | Multipliers | \(M\) | Giant slots | Primes |
|---:|---:|:---|---:|---:|---:|
| 16 | 1 | 1, 7, 13 | 72 | 1,573 | 1 |
| 20 | 1 | 1, 7, 13 | 125 | 2,984 | 2 |
| 32 | 3,193 | 1, 7 | 2,012 | 70,853 | 1 |

In the third batch the first list gave gcd one for both candidates.
The second gave gcd one for the prime \(13\,713\,830\,576\,129\)
and the entire composite \(95\,996\,814\,032\,897
=4\,321\,483\cdot22\,213\,859\) for its partner.
An explicit collision modulo the smaller factor uses
\(c=49\), \(b=36\), \(j=0\), \(L=311\,070\,346\) and \(s=48\).

A separate factor-assisted check constructed explicit witnesses
on the two multipliers \(1,7\) for 3,000 values of \(v\equiv1\bmod6\)
at each of \(m=32,38\). Of 12,000 entries, 1,159 were prime,
10,742 had a small-factor witness and 99 used the semiprime
construction. Seven of the latter used \(j>0\). This second check
generated only the required witnesses.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_shared.py
