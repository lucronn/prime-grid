# Whole frequency classes in the guarded prime search

## Test plan · 2026-12-20

The [single frequency bound](prime_norm_window_shell.md) leaves
open a sum of infinitely many terms evaluated together. On
the [guarded draw](prime_norm_window_binary.md), try selecting
entire residue classes of the squared frequency. Test whether
these sums can locate an odd count in the three rows while
avoiding individual lattice visits. Compare with the 16,226,733
seconds available for acquisition and recovery after the existing
allowances. Use only small, offline, low-priority CPU controls.

* Evaluate the rational phases by translations of the radial
  function. Track both coordinates, numerator reduction, every
  power of two and the ordinary zero frequency. Give an exact
  formula for wider profiles including fractional offsets. Test
  against direct finite transforms, a rapidly converging infinite
  Fourier series with its own error bound, and signed compact
  profiles. Include deliberate mistakes in the phase, omission
  of fractional offsets and failure to reduce the period.
* Ask what happens when the only possible offset is zero. Test
  whether dilating the argument, subtracting integral translations
  or combining different denominators can give an independent
  equation. Use a common period and include repeated factors,
  nonunit labels and represented and unrepresented labels. Test
  the local weights of every frequency residue against a direct
  transform on small lattices. Check the largest mass and the
  smallest period that attains its proposed constant. Compare
  with arbitrary vector residues when there are no split primes.
* Preserve the original candidate selection, proof, replay,
  supply and price assumptions. A known multiple of an unknown
  count gives a speedup only with an independent way of evaluating
  the multiple. Separate conclusions about these transformations
  from the cost of other algorithms.

## Result

For the narrow test, **every whole frequency class returns a
known multiple of the same unknown integer**. In particular,
on all labels coprime to the period, the multipliers are the
same at every position in the three rows. Selecting classes,
subtracting the integral translations, or combining periods
cannot supply an independent measurement by this identity.
The exact law below also gives a sharp concentration bound.
For wider profiles the transform introduces values between the
guarded sites. Ignoring them failed on 1,984 of 2,112 small
tests. The calculation leaves open a fast independent way of
evaluating a grouped sum.

## Translations and the period

For one label put \(F(x)=f(|x|^2-M)\) for a smooth compactly
supported profile with \(f(0)=1\), and use the negative sign
in the Fourier transform. Write \(e(v)=\exp(2\pi i v)\).
Let \(a/b\) be a reduced fraction, including \(0/1\), and set
\[
 S(a/b)=\sum_{n\in\mathbb Z^2}
                  e(a|n|^2/b)\widehat F(n).
\]
Square-integrable second derivatives of the periodization
suffice for absolute convergence here. Fourier inversion of
the finite multiplier, then Poisson summation, gives
\[
 S(a/b)=\sum_{z\in\mathbb Z^2}F(z/b)
   \prod_{j=1}^2\left(\frac1b\sum_{h\bmod b}
                         e((ah^2-hz_j)/b)\right).
\]
This includes every translation of the lattice by a residue
pair divided by \(b\). Using a larger period \(B=L b\) gives
zero unless both coordinates of the translated numerator are
multiples of \(L\). This follows by shifting \(h\) by \(b\).
For a surviving pair, divide the numerator by \(L\).
Thus using all representations at radius squared \(B^2 M\)
with the reduced coefficient can overcount.

Put \(d=|z|^2-b^2M\), and denote the product of the two
finite coefficients by \(g_b(a,d)\). Use \(\chi(c)=(-1)^{(c-1)/2}\)
at odd \(c\), and inverses in the denominator of the indicated
phase. For modulus one use phase one. The full result is
\[
\begin{array}{lll}
 b \text{ odd}
 &\displaystyle g_b=\frac{\chi(b)}b
                e\big(-\overline{4a}\,d/b\big) & \text{all }d,\\[3pt]
 4\mid b
 &\displaystyle g_b=\frac{2i^a}b
             e\big(-\bar a(d/4)/b\big) &4\mid d,\\[3pt]
 b=2c,\ c \text{ odd}
 &\displaystyle g_b=\frac{\chi(c)}c
                e\big(-\overline{8a}\,d/c\big) &d=2\bmod4.
\end{array}
\]
Other entries vanish. For odd \(b\), complete the square
and square the usual quadratic Gauss sum, giving \(\chi(b)b\)
before normalization. When \(4\mid b\), shifting by \(b/2\)
forces even coordinates. Complete the square with \(z_j/2\),
use \(G_b(a,0)^2=2bi^a\), and use \(b\mid b^2M/4\).
For \(b=2c\) with \(c\) odd the same shift forces both
coordinates odd. Divide the even polynomial \(ah^2-hz_j\)
by two modulo \(c\), then apply the odd formula at \(a/2\)
and \(z_j/2\) modulo \(c\). In each case the coordinate
restriction is determined by the norm modulo four.

With \(r_2\) counting all signed ordered pairs, including
one at zero, the exact grouping is
\[
 S(a/b)=\sum_{d\ge-b^2M} f(d/b^2)\,
                 g_b(a,d)\,r_2(b^2M+d).                  \tag{1}
\]
For a fixed denominator and any signed combination of unit
numerators the combined coefficient at zero repeats at every
multiple of \(b\) for odd \(b\), and every multiple of \(4b\)
for \(4\mid b\). The third row of the table has zero center.
This repetition applies before multiplying by the profile and
representation count.

### What the guards remove

At \(d=b^2j\) within the original guards, a missing two-square
representation at \(M+j\) also implies a missing one at
\(b^2(M+j)\). Indeed twice any prime valuation leaves its
parity unchanged when added to an existing valuation. At a
fractional shift \(u/v\) in lowest terms the argument instead
has the following form. Define
\[
 l=\prod_{p^t\parallel v}p^{\lceil t/2\rceil},
 \qquad N=l^2(M+u/v).
\]
It occurs only when \(l\mid b\), and its count is at
\((b/l)^2 N\). Different denominators for the same shift
can be combined by the dilation law below. The original
integer gaps alone give no general vanishing rule here.
For example \(M=13\) has \(r_2(12)=r_2(14)=0\). At
\(a/b=1/2\), the offset \(-1/2\) contributes
\(f(-1/2)r_2(50)=12f(-1/2)\). The integral translation has
coefficient zero. This example checks the local implication
only. The physical wheel has additional congruences.

### Isolated center

For one or several periods dividing \(B\), use support
\(|s|<1/B^2\), or simply require zeros at all the nonzero
sampled offsets. Then (1) has the single possible term
\[
 S(a/b)=g_b(a,0)D_b(M) r_2(M),\qquad
 D_b(M)=\prod_{\substack{p^t\parallel b\\p=1\bmod4}}
                 \frac{1+v_p(M)+2t}{1+v_p(M)}.             \tag{2}
\]
This follows from the two-square count for a positive integer.
An odd valuation at an inert prime makes both counts zero.
Otherwise each split prime contributes one plus its valuation,
and the four units cancel in the ratio. The same law applies
to the positive \(N\) above. The multiplier needs only local
data at primes of the chosen period. At unit \(M\bmod B\) it
is independent of \(M\). This is automatic for periods supported
on wheel primes and for any prime label larger than \(B\).

Integral translations \(b\mid z_1,z_2\) alone contribute
\(g_b(a,0)r_2(M)\). Subtraction changes \(D_b\) to \(D_b-1\).
For periods with no split prime, even arbitrary **vector**
frequency residue classes have the same sum \(r_2(M)/B^2\).
Indeed the \(r_2(M)\) integral sites already account for
every representation at \(B^2M\). The finite transform of
a single occupied translation residue gives this uniform law.

## Exact weights for whole radial classes

For \(\gcd(M,B)=1\), let \(W_B(r)\) be the coefficient of
\(r_2(M)\) in the complete sum on \(|n|^2=r\bmod B\).
Define it by Fourier inversion of (2) even at zero counts.
It includes the zero Fourier mode for \(r=0\). Removing that
mode subtracts \(\widehat F(0)=\pi\int_{-M}^{\infty} f(s)\,ds\)
from this class. The law is
\[
 W_B(r)=\frac1B\prod_{p^e\parallel B} L_{p,e}(r).
\]
To see the product, expand each local class indicator by
additive characters. For coprime denominators the reduced
product character has a center coefficient equal to the
product of the local ones. This follows from finite summation
at zero and CRT. The dilation factors multiply as well.
For odd \(p\), with \(c_q(r)=\sum_{a\bmod q}^*e(ar/q)\),
\[
 L_{p,e}(r)=1+\sum_{t=1}^e
         \frac{\chi(p)^t D_{p^t}(1)}{p^t}\,c_{p^t}(r).
\]
At two the denominator-two term is zero, giving
\[
 L_{2,e}(r)=1+\sum_{t=2}^e
        2^{1-t}c_{2^t}(r-2^{t-2}).
\]
Put \(h=\min(v_p(r),e)\) with \(h=e\) at zero.
Using \(c_{p^t}(r)=p^t[\,p^t\mid r\,]-p^{t-1}[\,p^{t-1}\mid r\,]\)
gives the following values.

* For \(p=1\bmod4\), the value is
  \((h+1)((h+1)-(h+3)/p)\) at \(h<e\), and
  \((e+1)^2-e(e+2)/p\) at \(h=e\).
* For \(p=3\bmod4\) and \(h<e\), it is \(1+1/p\) at
  even \(h\) and zero at odd \(h\). For \(h=e\) it is
  one at even \(e\) and \(1/p\) at odd \(e\).
* At two it is one for \(h\ge e-1\). Otherwise only
  \(t=h+2\) contributes to the correction, giving two
  for \(r/2^h=1\bmod4\) and zero for the other odd class.

These are nonnegative, and the weights sum to one by Fourier
inversion. The zero cases are exactly the local obstructions
to representing the residue by two squares. For necessity at
an inert prime, both coordinates must be divisible by that
prime when the norm is. At two, divide out powers of two using
\((x,y)\mapsto((x+y)/2,(x-y)/2)\) when the norm is even.
The remaining odd norm is one modulo four. For sufficiency
on positive-weight classes apply the identity at \(M=1\):
an empty frequency class would have zero sum. This last
argument uses only the narrow profile and \(r_2(1)=4\).

### Sharp largest mass

For any \(B\) and residue,
\[
             W_B(r)\le \frac{833}{65\sqrt{65B}}.
\]
At two and at inert primes each local value divided by
\(p^{e/2}\) is at most one. At split primes the maximum
is at \(h=e\). For \(p\ge17\) use \((e+1)^2\le4^e\).
At 5 and 13 the maximum ratio is at \(e=1\). Indeed the
ratio of successive maxima before dividing by \(p^{e/2}\)
is at most \(((e+2)/(e+1))^2\), by writing the maximum as
\((1-1/p)(e+1)^2+1/p\). This suffices from \(e=1\) for 13
and from \(e=2\) for 5. At 5 compare \(17/(5\sqrt5)>37/25\).
The two exceptional factors are \(17/(5\sqrt5)\) and
\(49/(13\sqrt{13})\). Both are attained at \(B=65,\ r=0\).
This bound is also attained for \(B=260\) at suitable residues.

For example, at \(B\ge2^{160}\) a union of \(2^{67}\)
whole classes captures less than \(2^{-12}\) of the count.
At a binary period \(B\ge2^{80}\) it captures at most
\(2^{-12}\) by the exact local rule. These statements refer
to unscaled sums of complete classes. One could divide by
the known mass if one such sum were independently available.
Neither concentration nor (2) bounds the cost of an unrelated
way to obtain that scalar. Even where the support shrinks
with \(B\), the grouping proof uses no uniform derivative
bound from the [single-shell estimate](prime_norm_window_shell.md).

## Replay and decision

Run the [translation and class tests](prime_norm_window_twist.py)
on one low-priority thread from the project directory.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_twist.py
~~~

* For \(F(x)=\exp(-1.25\pi |x|^2)\), compare (1) with the
  two separable Gaussian series on the frequency side.
  Use coordinate bounds six on both sides in physical units.
  The discarded absolute mass on either side is below
  \(10^{-34}\). For instance each one-dimensional tail is
  bounded by twice the grid density times the integral beyond
  six of \(\exp(-0.8\pi x^2)\), and the other axis by one
  plus twice the grid density. The density is at most 20 and
  \(|g_b|\le1\). All 128 reduced phases matched within
  \(10^{-12}\), with 126 wrong answers under conjugation.
* The signed test uses \(f(s)=(1-s^2)^3(1+s-9s^2)\)
  for \(|s|<1\), zero elsewhere. A full-period discrete
  transform of every translated point matched the grouped
  formula in all 2,112 comparisons through period 32.
  Of these, 816 required period reduction. Keeping the
  unreduced radius with the reduced central coefficient gave
  60 errors. Omitting fractional offsets gave 1,984 errors.
* For periods through 96, the support check covered 4,656
  residues, including 516 absent classes. A direct transform
  at six miniature labels checked 27,936 phases, with zero
  after integral subtraction in 19,976 cases. The unit law
  matched 22,131 classes. Using it without the coprimality
  check broke 76 of 117 nonunit panels. The vector test
  matched 977,262 entries. These are floating-point controls.
* An independent integer implementation used the eightfold
  symmetries at \(M=29,41,77,221\). For each residue it
  summed the phase histogram as a polynomial, subtracted the
  predicted integer \(B^2 W_B(r)r_2(M)\), and reduced modulo
  the cyclotomic polynomial of order \(B\). All 2,539 exact
  remainders vanished, with positive powers present in 840
  input histograms. A separate analytic review checked the
  signs, both even cases, CRT weights and sharp constant.
* Two timed M4 invocations including the earlier numerical
  pass consumed 1.45 CPU seconds, 1.55 summed wall seconds
  and 78,315,520 bytes peak RSS. No Colab, GPU, predictive
  holdout or production search.

For the [original three-row budget](prime_norm_window_shell.md)
the shortlist contains 8,388,605 positions. Under Dirichlet
GRH there are over \(2^{171999973}\) prime starts per slot
and spacing with zero prior exclusions. The modeled success
floor above .5137469 requires all flags and addresses on time.
Primary proof and replay allowances are 652,514,127 and
664,385,680 T4 square equivalents at .0066899224 seconds
each. Including 75 reserve days, three hours setup, 120
input seconds and .001 seconds per slot leaves 16,226,733
seconds. The grouped identities still require the unknown
count or an independent read. They give no measured gain
against the direct [independent](prime_near_stream_order.md)
or [clustered](prime_near_affine_trials.md) models.

**Next test.** Try several wide signed profiles at once.
For every fractional shift combine all coincident rational
arguments using its minimal grid denominator \(l\) before
applying the CRT exclusions. Measure how many distinct
surviving counts can be replaced by ordinary low-frequency
integrals with a certified remainder. Require an actual
evaluation of a nonzero target coefficient independent of
the original count, including the expense of constructing
the profiles and reading the selected position.
