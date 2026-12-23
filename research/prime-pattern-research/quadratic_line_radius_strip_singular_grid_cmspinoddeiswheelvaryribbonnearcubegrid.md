# One geometric low factor for the 24-shift cube

## Protocol and result · 2026-12-19

Use the same [cube labels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md),
[wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) and
[half-cube comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md).
Replace the squared denominator and independent
perturbation by a prime denominator with a restricted
remainder. Require a transfer loss below \(2^{-40}\)
for selection from one or two ordinary marks. Permit
adding numerator terms only when their paired ordinary
coefficient is proved zero. Account for the number
of added terms and the common digits on **all** the
resulting requests.

The restricted sampler uses 200 accepted bits per
shift. The selection loss is below \(2^{-50}\).
The entire 48-bit word distribution moves by less
than \(2^{-28}\) in total variation. The low factor
is one finite geometric series independent of the
individual numerators given the primes. Its product
with the high mask has rank one across the long
middle before the ordinary series is applied.

## Draw and exact small description

Write
\[
 k=166096404,\quad X=2^{2k},\quad D=2^{k-2047},\quad
 m=2DW,\quad K=2^{k+300},\quad Y=2^{k+180}.
\]
Use the odd primorial \(W\) through 1,129 and
the same \(A_0\). Draw one uniform integer \(0\le a<K\).
Choose 24 distinct primes \(r_j=5\bmod6\) in
\((2^{102},2^{103})\), uniformly without replacement,
independently of the anchor. For each \(0\le j<24\)
independently conditional on those primes, set
\[
 \begin{split}
  R_j&=\lfloor r_j/64\rfloor,\qquad
          \rho_j\ {\rm uniform\ in}\ \{1,\ldots,R_j\},\\
  b_j&=\rho_jY^{-1}\bmod r_j,\qquad
  \Delta_j=(b_jY-\rho_j)/r_j=\lfloor b_jY/r_j\rfloor .
 \end{split}                                                \tag{1}
\]
The inverse exists since \(Y\) is dyadic. The
numerator is in \([1,r_j-1]\) and the shift is
in \([0,Y)\). Compute \(Y\bmod r_j\) by a small
modular power. Storing \(r_j,\rho_j\) takes at
most \(103+97=200\) bits. Including the anchor,
the accepted description uses
\[
                   166096704+24\cdot200=166101504
\]
bits. The quotient in (1) can be omitted from
the scaled numerator construction.

For \(S\subseteq\{0,\ldots,23\}\) use the original
labels \(N_S=A_0+m(a+\sum_{j\in S}\Delta_j)\) and
tags \(\zeta^{\sum_{j\in S}2^j}\) where \(\zeta\)
has order \(2^{24}+1\) in the 48-bit field. The
comparison law has 24 independent uniform integer
shifts below \(Y\).

## Fourier estimate without a perturbation

First allow independent primes sampled with
replacement. Under Dirichlet GRH, the same
[two-endpoint prime bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
gives the following slightly stronger pool size:
\[
   |\mathcal P|\ \ge\
   \frac{2^{102}}{206\log 2}-2^{60}
       >\frac74\,2^{94}.
\]
The main lower follows by using the upper logarithm
in the integral and \(\varphi(6)=2\).
Write \(\mu\) for the resulting one-shift law,
\(\nu\) for uniform on \([0,Y)\), and
\({\rm e}(x)=\exp(2\pi i x)\).

### Cyclic frequencies

Fix a nonzero centered integer \(f\bmod Y\), with
\(0<|f|\le Y/2\). For a selected prime \(r\), let
\(h_r\) be the centered representative of
\(fY^{-1}\bmod r\). Formula (1) gives exactly
\[
     {\rm e}(f\Delta/Y)
       ={\rm e}\big((h_r-f/Y)\rho/r\big).
\]
In particular \(|h_r-f/Y|\le r/2\).
For a fixed integer \(h\) with \(|h|<2^{102}\),
the condition \(h_r=h\) implies \(r\mid f-hY\).
This integer is nonzero and has absolute value
below \(2^{103}Y\). Fewer than
\[
      \frac{\log_2 Y+103}{102}<\frac{25}{16}\,2^{20}
\]
eligible primes can divide it. Thus
\(\Pr(h_r=h)<(25/28)2^{-74}\).

The conditional geometric average over \(\rho\)
has modulus at most one and, for \(h_r\ne0\), at
most
\[
   \frac{r}{2\lfloor r/64\rfloor\,|h_r-f/Y|}
          \le \frac{33}{|h_r|-1/2}.
\]
Sum the first 33 positive and negative indices
trivially and integrate the remaining decreasing
tail. The total of the bounds for all \(h\) is at most
\[
       1+2\cdot33+66\log(2^{102}/32.5)
          <67+66\cdot97\log 2<4550 .
\]
Consequently every nonzero cyclic bias is below
\(4550(25/28)2^{-74}<2^{-62}\). The zero-frequency
difference vanishes. The argument uses the small
remainder itself as the uniformly sampled variable.

### Real frequencies

For any real \(\xi\) write \(\xi Y=f+\alpha\)
with integral \(f\) and \(|\alpha|\le1/2\).
On representatives \(0\le t<Y\) put
\(g(t)={\rm e}(\alpha t/Y)\). Average cyclically
over \(t,t+1,\ldots,t+h-1\) with \(h=Y/2^{77}\).
The [smoothing calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md)
bounds the normalized Fourier \(\ell^1\) norm of
this average by \(4+78\log 2<59\). Multiplication
by the integer character of frequency \(f\) only
permutes the coefficients.

The pointwise change is at most
\(\pi h/(2Y)+2[t\ge Y-h]\). Conditional on \(r\),
at most \(rh/Y+1\) of **all** numerators can be
in the last interval, by the grid spacing. The
restricted sample is injective in the numerator
and has size \(R=\lfloor r/64\rfloor>r/65\).
Its endpoint mass is therefore below
\(65(h/Y+1/r)\). Adding the uniform endpoint and
both smooth errors costs less than \(136\cdot2^{-77}\).
This gives
\[
  \boxed{\displaystyle
  \sup_{\xi\in\mathbb R}
    |(\mathbb E_\mu-\mathbb E_\nu){\rm e}(\xi t)|
       <59\cdot2^{-62}+136\cdot2^{-77}<2^{-56}.}             \tag{2}
\]

## Transfer and sampling costs

First hybridize the independent draws. At a single
replacement freeze the other 23 shifts. The two
half-cubes use \(a\) and \(a+\Delta_j\), allowing
arbitrary fixed tests on each half of the original
labels. On a cyclic domain of length \(2K\) the
two supports have lengths at most \(K,K+Y\).
Equation (2) and Parseval bound the error of a
unit-norm product test by
\(\beta=2^{-56}\sqrt{1+Y/K}\). In particular every
character of an additive output factors this way.
Use \(b_0=24\beta\) for the 24 replacements.

Couple the independent primes to draws without
replacement by retaining the sample whenever
there are no collisions. The additional loss
for any event or credit in \([0,1]\) is at most
\[
            \gamma=\binom{24}2/|\mathcal P|<2^{-86}.
\]
The timing of this step matters. Conditioning on
other sampled primes during the Fourier argument
would change the individual grid laws. The
[output comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md)
now gives the following prices.

* One specified additive word costs at most
  \(b_0+\gamma<2^{-51}\). The full 48-bit word
  has total variation at most \(2^{23}b_0+\gamma
  <2^{-28}\), covering all events on this word.
* Any subset of the total counts zero, one and
  two costs at most \(\sqrt3 b_0+\gamma<2^{-50}\).
  The chance of choosing a true prime uniformly
  among one or two ordinary marks costs at most
  \(3b_0/2+\gamma<2^{-50}\). This is the bounded
  credit with values \(1,1/2,1\) at the three
  nonzero pairs of total count and prime count.
* Even the colored slot pattern through two visits,
  with overflow grouped, costs at most
  \((2.5+2^{11})b_0+\gamma<2^{-40}\) in total
  variation. Each marked slot can be labeled prime
  or false. These are tests of the original labels.

To implement the draw, reject already used primes
as well as wrong residues and composites. Even
after 23 previous choices, acceptance among the
\(2^{101}\) odd numbers is above \(2^{-7}\).
A cap of \(2^{17}\) proposals per prime costs at
most \(24e^{-1024}\). A uniform 97-bit integer
below \(R_j\), incremented by one after rejection,
has acceptance at least one half. A 512-proposal
cap per remainder adds at most \(24\cdot2^{-512}\).
These charges assume exact prime selection. The
[alternative strong-test coupling](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md)
adds at most \(24\cdot2^{17-256}\) and
\(24\cdot2^{17}\cdot128\cdot2^{-512}\) for uniform
base rejection under its stated caps. All of these
losses fit the slack of the displayed rounded bounds.

## A rank-one mask with all added terms killed

Define
\[
 \begin{gathered}
  P=\prod_{j=0}^{23}r_j,\qquad Q=P^2,\qquad
  h_j=(P/r_j)b_j,\qquad l_j=(P/r_j)\rho_j,\\
             Q\Delta_j=P(Y h_j-l_j).
 \end{gathered}
\]
Write \(h_S,l_S\) for sums over \(S\) and \(h_*\)
for the sum over all 24 indices. Then
\[
     2^{2448}<P<2^{2472},\qquad
     B=2^{\lfloor\log_2P\rfloor},\qquad
          0\le l_S<3P/8<B<P,\qquad Y h_S=l_S\bmod P.         \tag{3}
\]
The strict bound follows since \(\rho_j<r_j/64\).
Each \(h_j\) is a unit modulo \(r_j\) and is zero
modulo the other primes. The \(2^{24}\) high sums
are therefore distinct even modulo \(P\). Since
\(Y>P\), their differences cannot be canceled
by the low sums in (3). Every physical label in
this draw is distinct.

Use the [ordinary inert-square dilation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
\(O(QN)=O(N)\). In the positive Eisenstein norm
each \(r_j=5\bmod6\) is inert, so divisibility by
\(r_j\) forces both coordinates divisible by \(r_j\).
This proves the dilation by successive divisions
and also proves that a norm with valuation one
at any \(r_j\) has zero representations.

Set \(r_0=QA_0\bmod m\),
\(J=(QA_0-r_0)/m+Qa\),
\(F_{r_0}(x)=\sum_{i\ge0}O(r_0+mi)x^i\).
Use \(G_B(v)=\sum_{z=0}^{B-1}v^z\) and any common
nonnegative shift \(\eta\). The exact tag sum is
\[
 \boxed{\displaystyle
 [x^{J+\eta+PY h_*}]\,x^\eta F_{r_0}(x)
     G_B(x^P)\prod_{j=0}^{23}(x^{PY h_j}+\zeta^{2^j}) .}     \tag{4}
\]
Choose the tagged terms at the indices in \(S\)
and the low exponent \(Pz\). The requested label
in the unshifted section is
\[
              Q(A_0+ma)+mP(Yh_S-z).                         \tag{5}
\]
There is exactly one \(z\in[0,B)\) congruent to
\(Yh_S\bmod P\), namely \(l_S\) by (3). This
gives \(QN_S\). For every other \(z\), the
squarefree product \(P\) has a prime divisor
\(r_j\) with \(Yh_S-z\ne0\bmod r_j\).
Since \(\gcd(m,P)=1\), (5) then has valuation
exactly one at \(r_j\). Its ordinary coefficient
vanishes. This handles all added terms, including
when the original label is a composite divisible
by a selected prime.

In particular the low part can first be allowed to
choose a subset independently via
\(\prod_j(1+x^{Pl_j})\). A mismatch at bit \(j\)
forces valuation one at that same prime. Enlarging
to the entire geometric interval in (4) has the
same effect, with a low factor depending only on
\(P\). In characteristic two
\[
            G_B(x^P)=(1+x^P)^{B-1}
               =\frac{1+x^{PB}}{1+x^P}.
\]
The finite endpoint is essential for the uniqueness
in (3).

## Common middle and price of extraction

Every expanded numerator exponent is \(PYh+Pz\)
with \(Pz<PB<Q<2^{4944}\). Splitting exponents
at \(Y\), the coefficient array in the high and
low parts is the outer product of the tagged high
list and the same geometric low list. Both lists
are nonempty and all pairs give different monomials.
The rank is one and the expanded support is exactly
\(2^{24}B\), at least \(2^{2472}\). Only one of
the \(B\) low terms per high choice can survive
the inert test.

For a fixed-origin implementation of the requests,
take \(C=2^{4944}\) and
\[
                   \eta=(-J+P(B-1))\bmod C .
\]
The target and every requested shifted-series
address have the form
\[
       (J+\eta-P(B-1))+PYh_S+P(B-1-z),
           \qquad 0\le z<B .
\]
The first term is a multiple of \(C\), the middle
term a multiple of \(Y\), and the last belongs
to \([0,C)\). This gives **166,091,640 common
middle bits** between 4,944 low bits and at most
5,221 top bits. For the top bound use
\(m\ge2^{k-457}\), \(N_S<7X/8\), and
\(QX/(mY)<2^{4944+457-180}\). The gap to the
upper endpoint absorbs the translation and the
extra low terms of magnitude below \(Q\).

The geometric factor takes one finite prefix
difference at step \(P\). Computing such a prefix
directly would inspect \(B\) terms per high choice.
Using (3) and (5) to skip all forced zeros recovers
the original single coefficient per subset. The
rank statement concerns the mask before this
pairing. A faster evaluator must charge the
wheel section, the remaining high coefficient
extraction and decoding, as well as the 24 draws,
validation, proof and independent replay. This
paper calculation has no measured speedup.
