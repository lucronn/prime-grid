# Separating the two ends of every shift

## Protocol · 2026-12-19

Test whether a change to the [24 grids](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md)
allows the two ends of every binomial to be read
independently. Keep the full square dilation. Use
a prime denominator for the grid itself. Require
distinct inert primes with nonzero numerators.
Between the two independently chosen masks, a
mismatched bit should leave exactly one factor of
its own inert prime in the queried integer, killing
the unwanted coefficient. This would let a single
product of high and low polynomials replace a
rank-\(2^{24}\) mask at the long binary cut. Check
the law, including the cost of the exceptional seeds,
before crediting the original success bound.

* In dimensions two through five, use distinct
  primes from \(11,17,23,29,41\), steps coprime
  to those primes, small anchors and several binary
  cut lengths. Check every ordered pair of masks
  by exact valuations and every diagonal address.
  Compare the binary ranks of the original and
  completed supports. Check negative low parts,
  positive low parts, and nontrivial carries.
* For the smallest two-prime example compare all
  mismatches by independent ordinary norm enumeration
  on the actual scaled labels, and recover the exact
  tagged word from each product. Compare zero
  numerators, repeated primes, split primes, a wheel
  sharing a factor and the former square denominators
  as controls. Require at least one live mismatch
  for each control or explain the degeneracy.
* Bound the real and cyclic Fourier errors, decoder
  success, bit widths, proof, independent replay
  and time left. Test whether the *paired series*
  still has full rank for a suitable panel of
  anchors after the mask has become separable.
  Any acquisition claim must include the low
  and high reads, not just forming the factors.
  No production powers or large arrays.

## Second protocol before arithmetic

The prime-researcher suggested restricting the
numerator via the remainder \(\rho_j=b_jY\bmod r_j\)
to \(1,\ldots,\lfloor r_j/64\rfloor\) and dropping
the perturbations. Test a stronger form without any
inert dilation. For \(P=\prod r_j\) put
\(B=2^{\lfloor\log_2P\rfloor}\). Stretch the original
progression series by \(P\) and repeat each coefficient
for exactly \(B\) consecutive positions. Ask whether
one common binary section now suffices for the
remaining 24 high factors. Check all terms by literal
multiplication on two small primes, then on three and
four primes by the quotient and residue maps. Compare
unrestricted remainders and a shortened interval.
Measure the number of still-distinct original inputs
and test the same identity on arbitrary binary tapes.
Independently bound the rounded frequency losses
and the remaining low and high address widths.

## Final exact-marker control before replay

Use the stretched formula on positive primitive
norm counts as well as the ordinary bit. Work at
\(d=7,9\) with \(D=2^d\), a small progression
modulo \(6D\), labels seven modulo 24 and
\(N<(D-1)^3\) for the exact prime implication.
Take \(r_1=67,r_2=71,Y=256\), thus both remainders
one. Check the literal degree after bypassing
the wheel section, modulo the stretch, for every
low term. Compare the finite tag word with trial
prime labels. Count any read that would change
with ordinary rather than primitive parity. Also
check a small replicated fold of sign-normalized
coordinates and exact block-prefix extraction on
the preceding near-square family.

## Crossing the binary cut using independent factors

First use the [cube progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md) and its
original 80-bit perturbations. Draw the prime
\(r_j=5\bmod6,\ 2^{102}<r_j<2^{103}\) as before,
but require distinct primes and use denominator
\(r_j\) itself with numerator \(0<b_j<r_j\).
Write \(P=\prod r_j,\ Q=P^2\) and
\[
 \begin{split}
 \Delta_j&=\lfloor b_jY/r_j\rfloor+u_j,\qquad
 H_j=(Q/r_j)b_j,\\
 L_j&=Q u_j-(Q/r_j)(b_jY\bmod r_j),\qquad
 Q\Delta_j=YH_j+L_j .
 \end{split}
\]
As in the [square-grid proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md), let
\(s=QA_0\bmod m,\ J=(QA_0-s)/m+Qa\), and let
\(F_s\) be the series of ordinary bits at \(s+mi\).
Keep the exact target and the shift in its equation
(5). Replace each of the original paired binomials by
\[
       (T^{YH_j}+z^{2^j}) (T^{L_j^+}+T^{L_j^-}) .
\]
If \(L_j=L_j^+-L_j^-\), the high tag choices \(e\)
and the choices \(f\) of the second low term query
the norm
\[
         Q(A_0+ma)+m\sum_j(e_jYH_j+f_jL_j).
\]
When \(e_j\ne f_j\) this is
\(m(e_j-f_j)YH_j\bmod r_j^2\), a multiple of \(r_j\)
but not \(r_j^2\). All other summands vanish in this
congruence. The prime \(r_j\) is inert in the
Eisenstein norm, so the coefficient is zero. On
the diagonal the label is \(Q N_e\) and the ordinary
bit equals the one at \(N_e\). The proof gives a
rank-one completion of the mask on the long cut.
The paired version has a distinct high and low sum
for every subset by reduction modulo each \(r_j^2\).
The completion has \(2^{48}\) terms. The cost of
evaluating an expanded product would increase.

For the sampling comparison first allow all
numerators and replacement. The [grid prime
count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md) bounds the chance that the
drawn prime divides any fixed nonzero centered
frequency by \((25/28)2^{-74}\). This replaces the
square-divisibility estimate with the same rounded
bound. The perturbation and the smoothing proof
still give real bias below \(2^{-68}\). Rejecting
repeat primes and zero numerators costs less than
\(2^{-85}\) by coupling. The retained triples
use 286 bits each. The same sampler caps apply.

## Dropping the dilation and the wheel extraction

The [restricted remainder sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md)
improves this separation. Use 24 distinct primes
from the same interval and
\[
 \begin{gathered}
  1\le\rho_j\le\lfloor r_j/64\rfloor,\qquad
  b_j=\rho_jY^{-1}\bmod r_j,\qquad
  \Delta_j=(b_jY-\rho_j)/r_j,\\
  h_j=(P/r_j)b_j,\quad l_j=(P/r_j)\rho_j,\quad
  B=2^{\lfloor\log_2 P\rfloor},\qquad G_B(T)=\sum_{v<B}T^v .
 \end{gathered}
\]
Write \(h_e=\sum e_jh_j,\ l_e=\sum e_jl_j\),
\(h_*=\sum h_j\). The new identity needs just
\[
             Yh_e=P\sum e_j\Delta_j+l_e,\qquad
                0\le l_e<3P/8<B<P .                         \tag{1}
\]
The high sums are distinct modulo \(P\) since
only \(h_j\) is nonzero modulo \(r_j\). The
inequality \(Y>P\) and (1) give distinct original
labels. All 24 shifts are specified by 4,800
accepted bits. With the anchor this is **166,101,504
bits or 20,762,688 bytes**.

Let \(A(N)\) be any scalar sequence over the tag
field, \(U(x)=\sum_{N\ge0} A(N)x^N\) and
\(F(T)=\sum_{i\ge0} A(A_0+mi)T^i\). The desired
word is exactly
\[
 \begin{split}
 \sum_e z^{I(e)}A(N_e)
  &= [T^{Pa+Yh_*}] F(T^P)\,G_B(T)
            \prod_j(T^{Yh_j}+z^{2^j})\\
  &= [x^{P(A_0+ma)+mYh_*}]U(x^P)\,G_B(x^m)
            \prod_j(x^{mYh_j}+z^{2^j}).                      \tag{2}
 \end{split}
\]
In the first line a high choice leaves exponent
\(Pa+Yh_e-v\). This is divisible by \(P\) for
exactly one \(0\le v<B\), namely \(l_e\).
In the second line the same test works since
\((m,P)=1\). It yields the desired *original*
integer on division by \(P\). This second formula
avoids having to construct the progression section
as a separate intermediate. Only substitution
\(x\mapsto x^P\) is used. The algebra holds for
split as well as inert primes, though the sampler
analysis still uses its stated prime pool.

**Only one binary section.** Work in the first
line, put \(c=Pa\bmod Y,\ t=\lfloor Pa/Y\rfloor\),
and define
\[
 C_c(v)=
  \begin{cases}
   A(A_0+m\lfloor(c+Yv)/P\rfloor),
                   &(c+Yv)\bmod P<B,\\
   0,&\text{otherwise}.
  \end{cases}
\]
Then (2) is the coefficient at \(t+h_*\) of
\[
 \left(\sum_{v\ge0} C_c(v)T^v\right)
               \prod_j(T^{h_j}+z^{2^j}) .                    \tag{3}
\]
The entire shorter series is a single residue
section of \(F(T^P)G_B(T)\) modulo \(Y\).
The upper target fits 2,593 bits since
\(Pa/Y<P2^{120},\ h_*<24P,\ P<2^{2472}\).
For the expanded numerator in (2), all degrees
have zero bits from 2,472 through \(\log_2Y-1\),
a run of **166,094,112**. The common translation
\(\eta=(-Pa+B-1)\bmod 2^{2472}\), applied to the
series and target together, equalizes those middle
bits in the requests as well, including every
added low term. In characteristic two
\(G_B(T)=(1+T)^{B-1}\). No table of length \(B\)
is needed to specify or address (3).

## Exact primitive option

For the ordinary bit take \(U=\mathcal X^7\).
For an exact marker take \(A(N)\) to be the parity
of the positive primitive \(x^2+3y^2=N\) count.
This is the prime indicator at every target by
the [odd prime power argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearorbit.md).
In particular the qualifying labels are seven
modulo 24, \(N=-1\bmod D\), and \((D-1)^3>X\).
A primitive marker need not be invariant under
inert square scaling, since in (2) its input is
always divided back to \(N_e\) before evaluation.

For independent uniform integer shifts, the
[degree-five bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md) exceeds .52835792603.
The restricted grids cost less than \(2^{-50}\)
in the one-or-two event by the [Fourier and
sampling proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md). Even including
the sampler caps and proof distance exception
the debit fits \(2^{-49}\). With .002002 assumed
execution loss and \(w_0\) prior labels, the
resulting conditional floor is
\[
       \Pr(\text{discovery and proof})>
               .52635592602-2^{24}w_0/K .
\]
The ordinary version still exceeds .52607592602
after the .00028 charge. Both use Dirichlet GRH,
the same draw and the same assumed execution
envelope. An exact primitive coefficient may be
more costly to acquire.

The [proof, replay and time allowances](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
apply unchanged to the original label. They leave
16,720,764–18,381,740 T4 seconds for the full
acquisition beyond the two setup hours, including
generation, memory, all extraction work, checks,
retries and any overruns. None of (1)–(3) supplies
this timing. Given only black-box scalar access
to an *arbitrary* \(A\), all \(2^{24}\) selected
entries must be queried to return the exact word.
Any unread input can be flipped independently,
changing the word by its nonzero tag. The next
test needs an identity for the actual norm series
that combines these terms before separate reads.

## Controls

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.py) verified the expected
valuation at every prime for 35,100 off-diagonal and
1,620 diagonal pairs. It included 42 negative and
84 positive individual low parts. Direct norm
enumeration matched all 48 small scaled reads and
all three nonempty words. Removing the nonzero
numerator, distinct-prime, inertness, coprimality or
prime-denominator condition respectively gave live
off-diagonal examples at 244783, 6427399, 10780567,
189077383 and 8290543.

The arbitrary-tape test used 504 reads, including
the unrestricted controls. It recovered all 27
restricted words. Either unrestricted remainders
or shortening the interval by 64 invalidated 225
of the respective 252 indices. Literal polynomial
products gave 49,152 terms across three small
targets. The primitive test verified 32,768 low
terms and 64 words on 256 visits with 68 primes.
Ordinary parity changed nine of these words.

As a separate [fold check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearfold.md), all six
signed near-square labels gave the same six
points in total by the two coordinate scans.
Each was primitive. All 1,620 block prefixes with
zero, repeated and wrapped indices matched direct
enumeration. The toy labels are arithmetic checks
only. The transfer and discovery bound use the
analytic estimates at the physical dimensions.
