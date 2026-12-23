# The signed square root at the end of the common power

For an odd slope \(s\), choose \(z=s\) or \(-s\) so that \(z\equiv3\bmod4\).
The single equality
\[
                    2z\,2^{E/2}\equiv M\pmod{n_s}
\]
is equivalent to primality in the [common radix family](proth_binary_radix.md).
It saves one of the 332,192,876 binary squarings. On a large randomized
extension of the family this is the exact limit for a specified class of
terminal modular equality checks. A separate reduction puts the signed
test in two shared 46-bit sums. Computing those sums cheaply is still open.

[Replay](proth_binary_signed.py) · [Original order proof](proth_binary_phase.md)
· [Unsigned sums and decoder](proth_binary_syndrome.md)

## Fixed input and sign

Let \(m=125000000,\ k=41096440,\ N=10^7,\ H=2(m+k-1)=332192878\).
Use the odd lcm \(L_N\), the least eligible odd \(x_0\ge2^k\) and the
11,665,336 eligible positive odd smooth \(s<200000000\) of the radix
family. For \(x=x_0\) or the extended inputs below write
\[
 W=1+2^{m-2}x,\quad M=2W-1,\quad E=W(W-1),\quad
 X=4s^2,\quad Y=M^2,\quad A=1+X,\quad d=Y+X,\quad n=d/A=1+4E/A.
\]
Here \(A\mid W\), \(n\) passes every prime through \(N\), and
\(\gcd(M,2s)=1\). Thus \(M,2s\) are units modulo \(n\). In both families
\(0\le x/2^k-1<2^{-74}\), so \(0<d/2^H-1<2^{-71}\) and
\(2^{H-58}<n<2^H\).

Suppose \(n\) is prime. The primary Gaussian prime
\[
 \pi=\frac{M-2si}{1+2si}=a+ci,\qquad
 a=2W/A-1,\quad c=-4sW/A
\]
has norm \(n\). Modulo \(\pi\), \(i\) maps to \(M/(2s)\), since the
norm \(A\) of the denominator is invertible. The classical supplementary
law for quartic reciprocity, in the convention
\((\alpha/\pi)_4\equiv\alpha^{(n-1)/4}\bmod\pi\), gives
\[
 \left(\frac{1+i}{\pi}\right)_4=i^{(a-1-c-c^2)/4}.
\]
Indeed the primary convention here is \(a\) odd, \(c\) even and
\(a+c\equiv1\bmod4\). As \(W\equiv1,\ A\equiv5\bmod16\), one has
\(W/A\equiv13\bmod16\). Thus the exponent is \(2+s\equiv-s\bmod4\).
By \((1+i)^2=2i\) and \(32\mid n-1\), the left side reduces to
\(2^{(n-1)/8}\). Raising to \(A\equiv1\bmod4\) gives
\[
 2^{E/2}\equiv i^{-s}=(z/s)i,\qquad
 2z\,2^{E/2}\equiv M,\qquad V=M2^{E/2}\equiv-2z\pmod n.
\]
At a composite the order proof gives \(\gcd(2^E+1,n)=1\).
Squaring either proposed congruence at a common prime divisor would give
\(2^E=-1\), since \(M^2\equiv-4s^2\). Hence both differences are units
at composites. The individual proof \(2^{(n-1)/4}\equiv-1\bmod n\)
remains available for a separate check.

## Separation before the final power

Put \(r=\lceil H/3\rceil=110730960,\ B=2^r,\ h=m-1-r=14269039\).
No composite label has a prime divisor congruent to 1 modulo \(B\).
Otherwise write \(n=(1+Bu)(1+Bv)\) with \(u,v\ge1\), obtaining
\[
 A(u+v)+ABuv=2^{m-r}x+B\,2^{2m-2-2r}x^2.
\]
The first term on the right is below \(B\), and
\(2^{2m-2-2r}x^2+A<B\) since \(H-2r=r-2\). Integrality gives
\(Auv\le2^{2m-2-2r}x^2\), so \(A(u+v)\le A(uv+1)<B\). Reduction
modulo \(B\) gives \(A(u+v)=2^{m-r}x\), impossible since \(A>1\) is odd
and coprime to \(x\).

For \(1\le t\le h\) put \(U_t=2^{E/2^t}\bmod n\). At a prime its order
is exactly \(2^{t+1}\). At a composite its order is odd, since each
prime factor has \(v_2(p-1)\le r-1\), lifting to prime powers adds only
odd factors, and \(v_2(E/2^t)\ge r-1\). This separates the two cases
abstractly. The remaining cost is recognizing which case occurs.

## Varying the input while keeping every label

Let \(R\) be the product of the maximal powers through \(N\) of
primes \(p\equiv1\bmod4\). Every \(A\mid R\). Set \(b_0=65536\),
\(\Delta=2R L_{b_0},\ P_0=L_N/L_{b_0}\). Choose
\[
 x=x_0+\Delta j,\qquad 0\le j<P_0\,2^{19461300}.
\]
The replay gives bit lengths 7,304,677 for \(\Delta\), 14,330,389 for
\(P_0\), 21,635,065 for their product and 28,849,657 for the spacing of
the original \(x_0\) solutions. These imply the claimed \(x\) bound.
Every \(W\) is divisible by \(R L_{b_0}\), so \(W/A\) is integral and
every prime up to \(b_0\) is excluded.

Condition \(j\) on the following local restrictions for \(b_0<p\le N\).

* At \(p\equiv1\bmod4\), \(p\mid W\). Only \(p\mid A\) can allow
  \(p\mid n\). In that case \(v_p(A)=v_p(R)=1\), so \(W/A\) is affine
  with nonzero slope in \(j\bmod p\). Exclude the one residue where
  \(4W/A\equiv1\bmod p\) for each such label. There are at most
  \(200000000/p+2\) relevant odd \(s\), from two classes modulo \(2p\).
* At \(p\equiv3\bmod4\), exclude \(M=0\bmod p\). Its slope is a unit.
  Then \(M^2+4s^2\) cannot be zero modulo \(p\).

This also ensures \(\gcd(M,s)=1\) since \(s\) is smooth. All the primes
in this range divide \(P_0\), so the residue choices are independent
before conditioning. The excluded fraction at each is at most
\(\delta_p=200000000/p^2+2/p<1/20\). By
\(-\log_2(1-\delta_p)\le2\delta_p\) and integral comparison the total
loss is less than \(2(200000000/b_0+2\ln(N/b_0))<6200\) bits. Thus
there are more than \(2^{33785488}\) eligible inputs. Draw uniformly
from this set for the following depth claim. The fixed \(x_0\) remains
an eligible choice.

## Exact terminal depth in a modular equality model

For each label and cut \(1\le t\le h\), allow a predeclared family of
at most \(2^{5100000}\) arithmetic programs with inputs \(x,U_t\).
One may select among these programs after seeing the input. The only
free gates for multiplicative depth are at most \(2^{40}\) affine gates
\(a u+b v+c\) with fixed integer coefficients of at most \(2^{40}\)
bits each. Constant inputs obey the same bit limit.
Every other gate is a product and adds one level, including
products used to build larger constants. Arithmetic is modulo \(n\).
The output polynomial \(F(x,U)\) is tested for
equality to zero. A nontrivial check must retain a nonzero polynomial
after the substitution \(x=(2si-1)/2^{m-1}\). A zero polynomial there
vanishes for all \(U\) at every label of this slope, since \(M/(2s)\)
represents a square root of \(-1\) even at composites.

**Claim.** Except on a set of draws of probability less than
\(2^{-147300}\), simultaneously at every prime label and cut, each
nontrivial accepting equality of depth at most \(t-1\) is a scalar
multiple after substitution of
\[
                  U^{2^{t-1}}-(z/s)i.
\]
Consequently depth \(t-1\) is necessary and sufficient in this model.
The sign test uses \(t-1\) squarings and an affine comparison. The
exception bound concerns the joint event of a prime and a shorter or
different relation. It uses no prime-density hypothesis.

For the proof let \(d_0=t-1\). Total degree is at most \(2^{d_0}\).
At each multiplicative layer, products at most double the binary log
of the maximum coefficient 1-norm. An affine gate adds at most
\(2^{40}+2\) to this log with the maximum taken over inputs and 1.
Even charging all the affine gates to every layer adds below \(2^{81}\)
per layer. The resulting log bound is \(2^{d_0+83}\).
Substitute for \(x\) and clear the denominator by \(2^{(m-1)2^{d_0}}\).
The log of the Gaussian coefficient 1-norm is below \(2^{d_0+84}\)
because \(2s+1<2^{29}\).

Reduce in the indeterminate \(U\) modulo the displayed signed polynomial.
This folds coefficients with unit multipliers, preserving the upper bound.
If the remainder is nonzero, multiply it by its coefficient conjugate
to obtain a nonzero integer polynomial \(Q(U)\) of degree below \(2^t\)
and log 1-norm below \(2^{d_0+85}\). The cyclotomic polynomial
\(U^{2^t}+1\) is irreducible over the rationals. Its resultant with \(Q\)
is a nonzero integer of log magnitude below \(2^{t+d_0+85}\), using
the product over roots on the unit circle. At any accepting prime
the resultant must vanish modulo \(n\).

For fixed \(s\) the integer \(n\) increases strictly with \(x\), and
\(\log_2 n>2^{28}\). Thus each resultant covers fewer than
\(2^{t+d_0+85-28}\) prime inputs. Union over fewer than \(2^{24}\)
labels, \(2^{27}\) cuts and the lists of programs gives exponent
\[
 24+27+5100000+h+(h-1)+85-28-33785488=-147303.
\]
Outside this event the remainder vanishes identically. The degree bound
then gives the claimed scalar multiple. The argument also covers an
adaptive choice among listed accepting equations. It leaves arbitrary
bit readouts, unconstrained input-dependent advice, rejection by other
predicates, shared aggregates and exceptional fixed inputs open.

## Two common parity sums at the signed exponent

The target \(-2z\) varies with the slope. Two small-degree polynomials
align these targets. Take \(b=192,\ a=96\) and define \(P,Q\) by
\[
 \prod_{j=0}^{a-1}(u+1-4j)=2^{a-1}\{P(4u^2)+uQ(4u^2)\}.
\]
Their degrees are 48 and 47. Both have denominators dividing
\(2^{2a-1}\). At \(u=z\equiv3\bmod4\) the product is divisible by
\(4^a a!\), as its scaled factors are consecutive integers. At
\(u=-z\) its two-adic valuation is exactly \(a\). Adding and subtracting
shows \(P(X)\) and \(zQ(X)\) are odd integers. Since \(Q(X)\) is dyadic
and \(z\) odd, \(Q(X)\) is also an odd integer. Moreover
\[
          2P(X)+2zQ(X)\equiv0\bmod 2^b
\]
since \(a+2+v_2(a!)=192\). Both local magnitudes are below \(2^{2688}\)
by bounding each factor by \(2^{28}\).

### Optimal degree for this alignment

The two degrees are sharp among rational polynomials satisfying the
displayed 192-bit alignment with \(Q(4)\) odd. Write
\(F(u)=P(4u^2)+uQ(4u^2)\). For \(0\le j\le96\) every
\(s=|4j-1|\) is in the batch, since \(s\le383\) and \(1+4s^2<N\).
Thus \(F(4j-1)\) has two-adic valuation at least 191. Suppose
\(\deg F\le96\) and expand by forward differences
\[
                  F(4v-1)=\sum_{j=0}^{96} c_j\binom vj .
\]
Every \(c_j\) has valuation at least 191. At \(v=1/2\), \(F(1)\)
has valuation exactly 1 since \(F(1)-F(-1)=2Q(4)\). But
\(v_2\binom{1/2}j=-j-v_2(j!)\). Through \(j=95\) each term has
valuation at least \(191-95-89=7\). Consequently \(c_{96}\) has
valuation exactly 191, since \(96+v_2(96!)=190\).

The leading coefficients of \(4^{96}96!F(u)\) at powers 96 and 95
are \(c_{96}\) and \(96(-189c_{96}+4c_{95})\), of valuations 191
and 196. Both are nonzero, forcing degrees 48 and 47 respectively.
This rules out shortening the product by reducing either degree while
keeping the other within its current bound.

In fact all 97 monomials of \(F\) are necessary at degree 96.
Normalize to \(G=4^{96}96!F/2^{191}\). Each lower Newton term
contains a factor \(4\cdot96\), divisible by 128. Thus modulo 128
\(G\) equals an odd multiple of \(\prod_{j=0}^{95}(u+1-4j)\).
With \(w=u+1\), this product is
\(w^{96}-4(4560)w^{95}\bmod128\). The second elementary symmetric
sum of \(0,\ldots,95\) has valuation 3 by the sum of squares formula.
The third is even since \(\binom{48}3\) is even, and higher terms
carry at least \(4^4\). For \(k<96\) the correction at \(u^k\) has
valuation \(6+v_2\binom{95}k\), strictly above
\(v_2\binom{96}k\) by the ratio \((96-k)/96\).
The latter valuations are all at most 6, as checked by direct integer
arithmetic. Every coefficient therefore survives modulo 128. This
concerns monomial support, leaving factored evaluation available.

### Common numerator

Draw \(q\) uniformly among 96-bit primes and \(U\) uniformly from
\(1,\ldots,q-1\). Independently draw \(j\) uniformly modulo \(2^b\),
using the least nonnegative representative. Let
\[
 t_0=\lfloor 2^{H-126}U/q\rfloor,\quad D=2^{H-33},\qquad
 I=(Y-1)\left[t_0 V+\frac j{2^b}\{2P(-Y)-Q(-Y)V\}\right].
\]
Here \(I\) is an integer since \(2^m\mid Y-1\). Use the XOR of the
[parity sums](proth_binary_syndrome.md) at \(I-D,I+D\) for the first
8,388,607 labels. Use mathematical floors even for signed inputs.

For a frequency \(\ell\), let \(c\) be the centered representative of
\(\ell V\bmod n\). Since \(Y-1=A(n-1)\) and \(Y+X=d=An\),
\[
 \ell I/d\equiv-\frac{c t_0}{n}+
 \frac j{2^b}(1-1/n)\{2\ell P(X)-cQ(X)\}\pmod1 .
\]
Indeed replacing either polynomial at \(-Y\) by its value at \(X\)
changes it by \(d\) times a dyadic number of denominator at most
\(2^{191}\). The factor \(n-1\) clears all the powers of two. Replacing
\(\ell V\) by \(c\) then costs an integer. This identity lets the
replay compare one joint power with an independent small-polynomial
calculation at each denominator.

At a prime use \(\ell=1\) and \(c=-2z\). The bracket is divisible by
\(2^b\). The first term has magnitude below \(2^{-39}\), the remaining
fractional correction below \(2^{-500000}\). Thus the two endpoints
straddle an integer since \(D/d\) is within a relative \(2^{-71}\)
of \(2^{-33}\). Even absolute errors up to \(2^{-36}\) before flooring
preserve a prime and require \(\|I/d\|<2^{-32}\) for any hit.

At a composite take \(1\le\ell<2^{46}\).

* When \(|c|\ge2^{191}\), \(2^{H-126}|c|/n>2^{65}\). The
  [compact Fourier estimate](proth_binary_compact.md) for \(t_0\)
  applies to \(c/n\) at this frequency with the same bias bound.
  Its geometric sum argument uses only that scaled lower bound and an
  upper bound on the scale. The independent \(j\) factor has modulus one.
* Otherwise \(2\ell P(X)-cQ(X)\) cannot be zero modulo \(2^b\).
  That would give \(c+2\ell z\equiv0\bmod 2^b\), hence equality by
  \(|c|+2\ell |z|<2^{192}\). This would force \(n\mid\ell(V+2z)\),
  impossible because \(V+2z\) is a unit and \(\ell<n\).
  Averaging over \(j\) gives zero after dropping the \(1/n\) correction.
  This changes the complex mean by less than \(2\pi\,2^{-500000}\).

The same Fejér bound gives less than \(4.742\cdot10^{-10}\) per
composite, or **0.003977878** for any composite near-hit in the whole
batch. There is no seed rejection step. Combining this with the
earlier modeled 0.5525731377 lower bound for one or two primes leaves
over 0.54859 under that model. Only the random-seed error bound applies
to the actual fixed candidates without density assumptions.

## Independent checks and cost

* Of 8,553 scaled inputs, FLINT certified 531 primes with negative sign,
  55 with positive sign and 7,967 composites. Both signed gcd tests
  and the separate quarter-power check agreed on all of them. A
  deliberately out-of-family control at \(m=13,x=17,s=3\) shows why
  the unit assumption matters. Its signed difference has gcd 3.
* The local sieve checked 10,431 congruences, excluding 22 residue
  classes. At three small primes, 63 shorter relations deliberately
  encoding an input gave nonzero FLINT resultants divisible by that prime.
* Four scaled batches at \(m=390\) gave exact hit sets in all 64 tests
  using the full 192-bit mask and 33-bit window, including the two
  extreme mask values. The deliberately coarse eight-bit version gave
  506 exact sets and six extra hits in 512 runs. The deterministic
  examples test arithmetic. The probability calculation uses fresh seeds.

A dense evaluation of the degree-48 polynomial at \(-Y\) alone is
roughly 2 GB. The local formula avoids that allocation but still needs
\(2^{E/2}\bmod n\) at every label. The common modulus retains the
[storage barrier](proth_binary_radix.md#size-of-a-shared-state).
The experiments establish the signed reduction and a limit on doing
the last part of a single power faster. The 110,000-fold target still
requires a different way to obtain the shared sums or select candidates.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_binary_signed.py
~~~
