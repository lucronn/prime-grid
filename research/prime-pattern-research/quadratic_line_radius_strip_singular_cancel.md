# Can one geometric denominator be shortened?

## Protocol · 2026-12-19

Test adaptive circle tags in the
[two-start coefficient](quadratic_line_radius_strip_singular_homogeneous_iid.md).
Keep \(n=2^{22},\ R=2^{24}+1,\ W=m/24,\ s=S/m\)
and \(d=|u-v|\). After the common section the rational
factor, up to a field scalar, is
\((1+\alpha^c z^d)/(1+\alpha z^s)\), with the larger
start assigned first. For disjoint intervals require
\(n\le c\le R-n\). Let the algorithm see both starts
and the stride. Predict a cancellation at about half
of independent draws if the offset is chosen after
the draw, around one in \(R\) with a fixed offset.
Compare the exact maximum canceled degree before and
after the common section, the minimal order of a
recurrence valid through the actual input degree,
and the price of expanding the new denominator.
Test a cutoff of \(2^{80}\) for the projected gcd.

Also test a guaranteed-cancellation schedule. Give
the stride residue one modulo \(R\). Draw two distinct
colors uniformly from \(0,n,2n,3n\) and draw starts
independently on those two residue classes modulo
\(R\). Use the negative colors as tag offsets.
Expect more than .53 conditional probability after
the full composite debit at width \(2^{22}\), with
the common wheel, same centered proof and one replay.
Compare widths 3,730,190 and 3,090,206, two colors,
and extra common powers \(2^{228}\). Predict that the
large canceled factor disappears under the prior common
section. Account for the shift dependence of the prime
laws using a three-type mixture and all pure assignments.
Allow nonidentical conditional means. Test a larger
affine correction against the extremizers.

* In \(\mathbb F_{2^8}\), use the order-17 circle and
  width four. Compare polynomial gcd by division and
  the exact finite recurrence by elimination or
  Berlekamp–Massey for every legal offset, every
  \(0\le d<s\), \(s=2,\ldots,13\), then fresh
  \(s=14,\ldots,21\). Check scales one, two and three
  for the common section. Test the reduced numerator
  and denominator directly including inseparability.
* Use the same field and miniature \(a=9,11\) then
  fresh \(13,15\), wheel through five and the four
  colors. Use two draws per color and two strides.
  Compare the reduced twisted recurrence against
  direct divisor parity at each label, the proof
  ladders and centered gap against trial primality,
  and recovery of every support through two.
  Check distinct-color credit on all pure assignments
  at unequal means and an example of missing the
  probability target if the starts coincide.
* Keep the test offline on one low-priority thread,
  omitting production-size powers and dense original
  Euler series. No training or extrapolation from
  reduced prime frequencies.

## Exact answer for unchanged draws

Use \(J=2^{166098000},\ B=2^{166097000},\ X=2^{332192807}\),
\(D=2^{117510945},\ m=3D P_{25},\ W=m/24\) and the
[original draw and marker](quadratic_line_radius_strip_singular_homogeneous_iid.md).
Thus \(S=T+mb=ms,\ s>2^{166107700}\) and
\(d=|u-v|<J\). The two endpoints differ by \(Wd\)
in the Euler variable. The [common section](quadratic_line_radius_strip_singular_homogeneous_margin.md)
selects the fixed class of \((C-7)/24\bmod W\) in
\(E(q)^7\), giving a binary series \(G(z)\).
It divides the geometric stride and both numerator
indices by \(W\).

For \(d=0\) the numerator is a nonzero scalar.
Otherwise write \(g=(d,s),\ k=d/g,\ l=s/g\).
A common factor exists exactly when
\[
                    c l=k\bmod R,\qquad R=2^{24}+1 .
\]
This follows by raising the two equations at a
common root to powers \(l,k\), respectively. Since
\((l,k)=1\), the equation requires \((l,R)=1\).
Then \(c=k l^{-1}\bmod R\) is the only possible
offset. Set \(\gamma=\alpha^{l^{-1}\bmod R}\),
\(y=\gamma z^g\). The two binomials are now
\(1+y^k,1+y^l\), with gcd \(1+y\) by Euclidean
division, including in characteristic two. After
substitution its degree is **exactly \(g\)**.
This includes all root multiplicities. Before the
common section the gcd degree is \(Wg\).
An independent [interlacing argument](quadratic_line_radius_strip_singular_cancel_draw.md)
gives the same criterion.

If legal, the maximum relative cancellation is
\(g/s\le d/s<2^{-9700}\) for every noncoincident
original draw. Moreover
\[
 \Pr(d>0,\ g\ge H)
 \le\sum_{h=H}^{J-1}(1/h+1/B)/h
 \le1/(H-1)+(1+\log J)/B .
\]
For fixed \(u\) there are at most \(\lfloor(J-1)/h\rfloor\)
other starts congruent to it. Thus at \(H=2^{80}\)
the probability is below \(2^{-79}\).
The reduced numerator has \(k\) terms and denominator
\(l\) terms. Even the deterministic bound gives
\(l>2^{9700}\), exceeding the annual budget at one
explicit visit per term. A geometric sum may still
be encoded in logarithmic size.

### How often can the tags force a common factor?

The [replay](quadratic_line_radius_strip_singular_cancel.py)
gives the following probabilities within \(2^{-500}\)
before decimal rounding.

| Offset choice | Probability |
| --- | ---: |
| Fixed admissible offset | .000000058680569737 |
| Adaptive with disjoint tag intervals | .492248414099 |
| Some offset, ignoring overlap | .984496652156 |

Indeed \(R=97\cdot257\cdot673\) is squarefree.
For each \(p\mid R\), remove the common \(p\)-power
from \(s,u-v\). The resulting residues are uniform
among the \(p^2-1\) nonzero vectors in the uniform
local model. There are \(p-1\) vectors per prescribed
finite slope. Thus the probability for each specified
\(c\) is \(\prod_{p\mid R}1/(p+1)\) and the adaptive
case has \(R-2n+1\) disjoint choices. Multiplication
by units from the other common divisors preserves
the slope.

For the finite distribution reduce all three draws
modulo \(R^{40}\). Except with probability at most
\(\sum_{p\mid R}p^{-80}\) in the uniform residue
model, every needed local slope is decided. The
residue error is bounded by a constant times
\(R^{40}/B\). For absolute differences with an
offset fixed relative to the larger start, partition
the two start intervals into full periods and a
remainder. Only a remainder or two starts in the
same period can disturb independence of the sign
and residues. These additional cases are also below
\(2^{-600}\) together with the stride error. This
justifies the quoted precision, including coincident
starts.

### Finite recurrence price

For the projected rational kernel alone the shortest
homogeneous recurrence fitting its first \(2s\)
coefficients has order \(s-g\) in the cancellation
case and \(s\) otherwise. In fact a recurrence of
smaller order \(h\) from index \(h\) would produce
a rational approximation with denominator degree at
most \(h\), constant term one and numerator degree
below \(h\). Clearing denominators gives a polynomial
of degree below \(s+h\) vanishing through degree
\(2s-1\). Equality of the fractions contradicts
minimality of the reduced denominator. The same proof
applies before projection with all degrees multiplied
by \(W\). The actual endpoint exceeds these comparison
lengths since \(n>3\). This is a bound on generating
the entire impulse response. Directly visiting just
the \(2n\) nonzero impulses still requires the
corresponding marker bits. A single arbitrary
contraction with \(G\) has no runtime bound from
this argument.

## Forcing cancellation while retaining a half chance

For \(H_0=2^e,\ e=0\) or 228, take distinct colors
uniformly without replacement from
\(\{0,n,2n,3n\}\) or the first two of these.
Write \(s_0\) for the first integer above
\(2X/(mH_0)\) congruent to one modulo \(R\).
Draw a common \(b'\) of \(166097000-25-e\) bits
and an independent \(v_j\) of \(166098000-25-e\)
bits per selected color. Use
\[
 S=mH_0(s_0+Rb'),\qquad
 N_{ji}=C+mH_0(j+Rv_j)+iS .
\]
The color is \(j\) itself. Assign tag
\(\alpha^{-j+n-1-i}\). The tag intervals are
disjoint because \(4n\le R\). The larger start
and smaller start have relative tag offset equal
to their normalized difference modulo \(R\).
The normalized stride equals one modulo \(R\).
Its gcd with the difference is coprime to \(R\),
so cancellation is guaranteed. Projecting by
\(WH_0\) removes exactly the extra common scale
in the gcd. The residual stride and degree remain
exponential in the bit length of the input.

A binary form of this calculation is useful for
checking it. After the common projection let the
endpoints be \(A_1,A_2\) and the larger endpoint
\(A_*\), at color \(j_*\). Denote the corresponding
projected Euler series by \(G\), the normalized
difference by \(d\), stride by \(s\) and \(g=(d,s)\).
The requested value is
\[
 \alpha^{A_*-j_*}[z^{A_*}]G(\alpha^{-1}z)
 \frac{\sum_{i=0}^{d/g-1}z^{ig}}{\sum_{i=0}^{s/g-1}z^{ig}}.
\]
Thus the rational multiplier can have binary
coefficients. The phase information has moved to
the sampled Euler series.

### Nonidentical prime count laws

The new step in the random variables is \(mH_0R\).
All added primes already divide \(m\). The original
[GRH estimates](quadratic_line_radius_strip_singular_homogeneous_margin.md)
therefore use the same \(\ell,h,\epsilon\).
Even at \(e=228\), the free stride length has
166,096,747 bits in its exponent, exceeding the
endpoint error exponent by 301. The free start
has 1,000 more bits. Replace the start exponent
in the marked-composite debit to obtain
\(e_f<2.569\cdot10^{-15}\) per visit.
At a fixed stride let the conditional mean \(x_i\)
for color \(i\) lie in \([l,H]=[n\ell,nh]\).
Writing \(K_i\) for the count in a color, take
\(c_*=\binom n2(h^2+\epsilon)\), an upper bound
on \(\mathbb E\binom{K_i}{2}\) averaged over strides.

For each color put
\(a_i=\Pr(K_i=2)+\mathbb E[K_i;K_i\ge3]\)
conditionally. Move the tail to mass
\(\mathbb E[K_i;K_i\ge3]/3\) at three, removing the
extra probability from zero. This can only reduce
the credited hit probability. The law is now a
mixture of three types \(j=0,1,2\) with count
\(j+1\) at probability \(x_i/(j+1)\) and zero
otherwise. The mixture weights are the original
mean contributions from counts one, two and the
tail divided by \(x_i\). In particular
\(a_i=x_i\mathbb E[j]/2\).

Draw types independently given the stride. For
a pair of distinct colors with realized types
\(j,k\), the hit probability is
\[
 x_i+x_{i'}-x_ix_{i'}-(j x_i+kx_{i'})/2+
                x_ix_{i'} R_{jk},\qquad
 R=\tfrac16\begin{pmatrix}0&0&4\\0&3&5\\4&5&6\end{pmatrix}.
\]
Here the matrix is local to this display.
For four colors let \(z\) be the sum of the four
type indices. Enumeration of the 81 assignments
gives minima for 72 times the pair-average matrix
entry of \(0,0,6,18,34,48,58,66,72\), respectively.
The convex lower envelope is
\[
   F_4(z)=\max(0,(z-1)/12,(11z-16)/72).
\]
For two colors use \(F_2(z)=\max(0,(z-1)/3)\).
An independent prime-researcher checked the
nonidentical means and the envelope.

Let \(A\) be the average of \(a_i\) over colors
and strides. Then \(A\le c_*\) and
\(\mathbb E z\ge 2r A/H\) for \(r\) available
colors. Jensen's inequality gives at least
\(2l-H^2-2A+l^2 F_r(2rA/H)-2ne_f\).
The largest possible slope of the positive term
is below two, so substitute \(A=c_*\).

| Width per chosen color | Two available | Four available |
| ---: | ---: | ---: |
| 3,090,206 | .485281368402 | .494672902791 |
| 3,730,190 | .499999940188 | .520832867566 |
| 4,194,304 | .505368610047 | .530616052239 |

These rounded-down bounds apply to both extra scales.
Draw an unordered pair from six using three random
bits per try, rejecting six and seven. A cap of 64
tries costs at most 192 more bits and adds failure
\(2^{-128}\), absorbed by the displayed rounding.
The actual two-start and stride draws consume
498,292,925 or 498,292,241 bits. At the dyadic
width charge 75 days for setup and checks, 1 ms
per visit, and 84.69–108.65 modeled T4-days for a
[proof and independent replay](quadratic_line_radius_strip_singular_riesel_window.md).
The answer still needs to be produced in
15,660,524–17,730,512 seconds. No method of obtaining
the projected inputs has met this allowance.

## Reduced checks

The [control](quadratic_line_radius_strip_singular_cancel.py)
checked 6,900 gcds and finite recurrence lengths.
All 378 nontrivial reductions agreed, including
190 with repeated roots. All 36 unequal-mean
cases passed. Increasing the last affine slope
to \((12z-18)/72\) failed at the all-tail vertex.
A law with probabilities .6, .3 and .1 at counts
zero, one and two gives .57 under independent
draws and .3 when exactly duplicating one draw.

For the four-color checks take \(C=8m+D(2D^{-1}\bmod15)-1\)
and \(S=52m,69m\). Compare the explicitly divided
binary rational multiplier using the full sampled
addresses with direct divisor marks.

| Heights | Draws | Visits | Distinct labels | Primes | Extra marks | Decoded through two |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 9, 11 | 96 | 768 | 104 | 24 | 1 | 61 |
| 13, 15 | 96 | 768 | 104 | 19 | 3 | 71 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cancel.py
~~~

The full M4 run and a schedule-only repeat charging
the capped pair selection used .59 CPU seconds, .84
summed wall seconds and 33,914,880 bytes peak RSS.
No production powers or accelerator use.
