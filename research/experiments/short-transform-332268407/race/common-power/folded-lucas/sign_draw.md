# Four blinded labels from six shared products

For one draw across the [Riesel list](paired_band.md), compute six
long products once. Each candidate then needs 30 passes multiplying
by a 31-bit integer, four short scalar multiplications and four final
reductions. The prepared digit arrays require **1,494,867,744 bytes**
at prize size, excluding seeds, arithmetic workspace and outputs.
The [native implementation](sign_draw.cpp) passed 2,360 direct
label checks at smaller widths. Prize-size timings remain unmeasured.

## Seeds and challenges

Let \(Q=2^m,\ n=kQ-1,\ m=332192808\), \(2^{30}<k<2^{31}\).
Draw independent uniform integers \(A,B,V,W\) of \(2m+222\) bits
each, shared over the active candidates in this round. Define
\[
 t=k^2 A,\quad u=kB,\quad v=kV,\quad w=k^2W,\quad
 t'=aw^2t\pmod n .
\]
These powers of \(k\) are units since \(kQ=1\bmod n\).
For signed candidate-specific \(a,d,d'\) of magnitude below \(2^{128}\),
the two questions use the canonical labels
\[
 (X,Z)=(u(t^2+d),ut),\qquad
 (X',Z')=(v(t'^2+d'),vt')\pmod n.
\]
The predictor for each question receives its modulus, its own signed
shift and its own pair of labels. The seeds, the other pair, the twist
\(a\) and the intermediate products belong to the scorer.

Form the shared products in this order, reusing the first product
on each side.
\[
 P=AB,\quad R=AP,\quad W^2,\quad Y=AW^2,\quad T=VY,\quad S=TY .
\]
Direct substitution gives
\[
 X=k^5R+d\,kB,\quad Z=k^3P,\qquad
 X'=a^2 k^{13}S+d'\,kV,\quad Z'=a k^7T \pmod n .
\]
A single candidate thus multiplies full-width values only by \(k\)
and by short scalars \(d,a^2,d',a\). The latter take at most
\(2+4+2+2=10\) 64-bit limbs together.

## Tiled evaluation

For a term \(k^j C\) expand the shared integer
\(C=\sum_{i=0}^j C_i Q^i+C_* Q^{j+1}\) in base \(Q\).
As in the [shared square](crt_draw.md), the congruent value
\[
                 \sum_{i=0}^j k^{j-i} C_i + Q C_*
\]
takes \(j\) Horner steps. The six degrees for \(B,P,R,V,T,S\)
are \(1,3,5,1,7,13\). Each term is a product of \((j+1)/2\) seed
words, so \(C_*<2^{111(j+1)}\), at most 1,554 bits. The digit
tables contain \(36\lceil m/64\rceil\) limbs. Bit offsets through
\(14m\) require more than 32 bits.

The engine evaluates every Horner level on one tile of 512 limbs
before moving to the next, carrying the overflow of each level
separately. It includes the high coefficient and combines the terms
with their signed scalars before reduction. Each term before scaling
has magnitude less than \(Q(2k^j+2^{111(j+1)})\). The magnitude of
any combined expression is therefore below \(Q2^{1812}\).
For the tested range \(m\ge2048\), write the magnitude as
\(L+Q(qk+r)\) with \(L<Q,\ 0\le r<k\). Replace it by \(L+q+rQ\).
Here \(q<Q\), so at most one subtraction of \(n\) is necessary.
Finally restore a negative sign modulo \(n\), keeping zero canonical.

For a short nonzero signed scalar \(x\), remove its powers of two
and let \(l\) be the remaining positive odd part. As \(n=7\bmod8\),
quadratic reciprocity gives
\[
 \left(\frac{x}{n}\right)=
 (-1)^{[x<0]+(l-1)/2}
 \left(\frac{(k2^m-1)\bmod l}{l}\right).
\]
For \(l=1\) the last symbol is one. For \(x=0\) return zero.
The [driver](sign_draw.py) computes this symbol using only short
arithmetic and checks it against a direct Jacobi symbol.

## Replay and draw law

The [controls](sign_draw.json) compared the native output to direct
Python products and remainders in 59 batches over nine even widths
from 2,048 to 65,576. They included limb boundaries, signed and zero
inputs, maximal seed words and candidate multipliers near both ends.
All 590 cases and 1,770 symbol checks passed. A further 52,048 local
checks exercised the involution below at \(3,5,3^3,5^3\) with every
mask, including zero. The run took 2.624 seconds excluding compilation
on one low-priority thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B sign_draw.py

The reproducible random stream exercises arithmetic. The distribution
calculation assumes uniform independent seed words. For two distinct
survivors let \(M=n_i n_j<2^{2m+62}\). Their coprimality follows from
the [sieve](proof.md). For a word of range \(D=2^{2m+222}\),
put \(r=D\bmod M\). The [CRT calculation](crt_cost.md) gives total
variation \(r(M-r)/(MD)\le M/(4D)<2^{-162}\) from independent uniform
residues. Unit scalings preserve this bound. For four words the
joint variation is below \(2^{-160}\) per candidate pair per round.
This permits an additional \(2^{-159}\) in the expectation of a
score in \([-1,1]\).

## Allowing nonunits

Use the [quadratic twist assumptions](twist_bias.md) with bias
\(\delta\) for each nonprincipal quadratic character on the units.
For this calculation let \(t,u,v,w\) be independent uniform residues
of the **whole ring**. Take \(a=\sigma s\) for an independent fair
sign \(\sigma\) and an independent short prime twist \(s\).
For \(d,d'\) use separate independent copies of \(\chi(s)s\),
where \(\chi\) is the Jacobi character. All short primes are units.
Let \(S\) be the support of \(\chi\), the primes occurring to odd
exponent in \(n\), and assume \(|S|\ge2\).

Condition on the valuations of \(t,w\) truncated at the prime-power
exponents of \(n\). Then \(t=t_0g,\ w=w_0h\) for independent uniform
units \(g,h\) and fixed representatives \(t_0,w_0\). Average each
bounded predictor over its mask and signed shift, obtaining functions
\(F_1(g),F_2(g)\) on units with root arguments \(t_0g\) and
\(t_0w_0^2g\), respectively. The conditional score is
\[
           \mathbb E[F_1(g)F_2(agh^2)\chi(a)] .
\]
Fourier expansion on the units and averaging over \(h\) retain only
quadratic characters \(\psi\), including the principal one. For
\(\psi\ne\chi\), the factor \(\mathbb E(\psi\chi)(a)\) has magnitude
at most \(\delta\). Their total contribution is at most \(\delta\)
by Cauchy–Schwarz and Parseval.

If any \(q\in S\) satisfies \(q\nmid tw\), fix such a component
from the valuations. For either predictor let \(x\) be its root
argument, \(b\) its mask and \(d\) its signed shift. Locally at
\(q^{v_q(n)}\) replace
\[
                   (x,b)\mapsto(d/x,bx^2/d).
\]
This preserves both labels and permutes the root and mask samples,
including nonunit masks. All other components stay fixed. It changes
\(\chi(g)\) by the factor \((d/q)\), so a negative sign forces that
conditional Fourier coefficient to vanish. Since \(|S|\ge2\), the
local sign is a nonprincipal character of the original twist, either
the singleton or its complement in \(S\). Each predictor's
\(\chi\)-coefficient therefore has magnitude at most
\((1+\delta)/2\).

The probability that every support prime divides \(tw\) is
\(\prod_{q\in S}(2/q-1/q^2)<2^{-29|S|}\) by CRT and the sieve.
Thus the ideal mean score is bounded above by
\[
          ((1+\delta)/2)^2+\delta+2^{-58}<0.250000002
          \quad\text{when }\delta\le2^{-30}.
\]
The stated 128-bit prime-twist bias is conditional on the GRH
assumptions in the linked estimate. If any support prime occurs
to exponent one, the exceptional pattern has zero
\(\chi\)-coefficient for \(F_2\) because that root component vanishes.
The case \(|S|=1\), which includes a prime times a square, needs a
separate bound.
