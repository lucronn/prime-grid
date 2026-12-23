# The prime sieve on every coarse signed slice

## Protocol · 2026-12-19

Apply the [primitive fraction](quadratic_line_radius_strip_singular_grid_cmspinmass.md)
to the actual divisibility condition on \(N=2^{2K+3}-z^2\).
Set \(K=166490646\), fix \(s\le128\) final signs, and prescribe
\(Y=y\bmod2^m\) for \(5^Y=z\), \(2\le m\le K/3-5000\).
For \(2\le Z\le 2^{45}\) let \(A_Z\) mean that \(N\) has no
prime divisor through \(Z\). Predict the uniform estimate
\[
  \left|\Pr(c=1,\ A_Z\mid Y=y\bmod2^m)-C W(Z)\right|<2^{-80},
 \qquad W(Z)=\prod_{\substack{p\le Z\\
          (2/p)=(-10/p)=1}}\left(1-\frac4{p+2}\right)
\]
with \(C\) as in the primitive fraction and \(c\) the content.
The product is over odd primes and no even candidate occurs.
Use actual uniform words, including every representation of
the same signed position. Compare with the unsieved, coprime
and raw divisibility probabilities. Charge all intersections
at once before applying the truncation.

Check the two local event counts on all eligible primes through
47 and then 127, including inert primes, and use the exact
79th and 80th Bonferroni bounds at the physical endpoints.
Test direct divisibility, the shell action, and the truncated
inclusion-exclusion against positive primitive representations
at all signed positions on small trees \(K=5,\ldots,9\), then
10 through 13. Include all suffixes of lengths zero through two
and all occupied three-digit slices. Check multiple prime
events and shared square factors. Drop the primitive test,
remove just the axes, and use a one-prime subtraction as controls.
Reject identities at one mismatch. Separate weighted survivor
mass from distinct candidate count and the cost of parity.

### After the local checks

A screen that retains only a few percent of the inputs could
concentrate on exactly the exceptions to the [fixed-mask
obstruction](quadratic_line_radius_strip_singular_grid_cmspinbands.md).
Test, for every fixed mask \(D\) on the free prefix, the response
\(F=Y(w\mathbin{\rm xor}D)-Y(w)\bmod8\). Predict independence of
each of its eight events from primitive survival through \(Z\),
up to \(2^{-80}\) additive error in the joint probability after
conditioning on \(Y=y\bmod 2^m\). For characters of order at
least eight use the same adjacent-block orthogonality with an
extra phase on each word. For the other four characters bound
arbitrarily signed averages on each 16-letter interval on the
nonconstant shell subspace by \(0.76\). Check that the
unconstrained tensor-square estimate is valid on all matrix
coefficient blocks. A fixed sign at every seventeenth position
should separate the low-order phases.

Test every added phase at orders two through five in the
log modulus exponent, checking adjacent short and full blocks
and the cutoff between the two arguments. Include an artificial
interaction at distance two as a negative control. Check the
operator constants at all physical endpoints. Distinguish
errors on screened inputs from the parity of an entire address.

## Two events on the same shell

For \(K=166490646,\ r=K-s,\ 1\le s\le128\), condition on
the fixed suffix and on \(Y=y\bmod2^m\), with
\(2\le m\le55491882\). All probabilities below use uniform
words in that slice. Put \(H=2K+3\) and let \(c\) be the
gcd of the two pure coordinates. With \(C\) the
[primitive constant](quadratic_line_radius_strip_singular_grid_cmspinmass.md),
the prediction holds uniformly for all cutoffs through TF45.
In fact for any fixed mask \(D\) of the free prefix and
\(F=Y(w\mathbin{\rm xor}D)-Y(w)\bmod8\), both estimates hold:
\[
 \begin{split}
 |\Pr(c=1,A_Z)-C W(Z)|&<2^{-85},\\
 |\Pr(F=j,c=1,A_Z)-\Pr(F=j)C W(Z)|&<2^{-85}.
 \end{split}                                                  \tag{1}
\]
For no fixed suffix, averaging the two length-one suffix
slices proves the first statement. The second as written
uses a nonempty suffix, held fixed by the mask.

The [normalized shell](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
at each active prime \(p=\pm1\bmod8\) has \(p(p+\epsilon_p)\)
points where \(\epsilon_p=(-10/p)\). Under antipodal identification,
the content axis gives one point. For the event \(p\mid N\)
we have \(x^2=8\) and \(12u^2-8uv+3v^2=0\).
The latter has discriminant \(-80\), with character
\(\epsilon_p\) since \(2\) is a square. The zero set consists
of two intersecting lines when split, or their origin alone
when inert. The two choices of \(x\) are exchanged on negating
all three coordinates. Thus the numbers of points of the
divisibility event on the quotient are \(2p-1\) or one
respectively. Its uniform probability is
\[
 a_p=\begin{cases}
 (4p-2)/(p(p+1))&\epsilon_p=1,\\
 2/(p(p-1))&\epsilon_p=-1.
 \end{cases}
\]
The axis has probability \(\beta_p=2/(p(p+\epsilon_p))\).
In particular \((1-a_p)/(1-\beta_p)\) is
\((p-2)/(p+2)\) or one. Inactive primes cannot divide \(N\)
by the odd exponent and the signed form of the label.

## Carrying the mask through the walk

First prove a joint estimate on any product of active antipodal
shells. For a subset \(E\) of size \(J\) let \(\nu(E)\) be its
uniform mass. Then with \(\mathcal F\) either the whole slice
or \(F=j\), the error is
\[
  |\Pr(E,\mathcal F)-\nu(E)\Pr(\mathcal F)|
                       \le4\sqrt J\,2^{-7436}.                \tag{2}
\]
Center the indicator of \(E\) by subtracting its mean, giving
norm at most \(\sqrt J\) for counting measure. It suffices to
bound the operator on mean-zero functions for every character
of \(F\), then average those eight estimates by inversion.
Use the [signed phase](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
formula. In \(F\bmod8\) the distance-two quadratic terms
cancel on subtraction. The remaining interactions are linear
and adjacent quadratic.

For a character of \(Y\) of exact order \(2^d,\ d\ge3\),
the [panel proof](quadratic_line_radius_strip_singular_grid_cmspinpanels.md)
works unchanged with the extra phase. Indeed all nonadjacent
block interactions still vanish. When comparing two rows
the paired input flip is at distance at least \(d-1\ge2\)
from every differing output sign. The mixed difference
of \(F\) therefore vanishes at the pairing. The norm cost
summed over these frequencies is below
\(2^{(3m-r)/2}\le2^{-7436}\).

For the remaining four frequencies of \(Y\), their phases
also have only individual and adjacent terms. Fix every
seventeenth sign and any leftover signs to obtain at least
\(\lfloor r/17\rfloor\) independent intervals of 16 free
signs. On each such interval allow **any** complex weight of
modulus one depending on its signs. We claim that its weighted
average operator on the mean-zero space has norm below .76.

Use the extension \(\widetilde G\) from the
[regular walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md).
Its subgroup \(G_0\), a product of the perfect groups
\(\mathrm{PSL}_2(\mathbb F_p)\), is transitive on the product
shell and hence on its quotient. A one-dimensional character
is trivial on \(G_0\), so the mean-zero space contains none.
In an irreducible unitary block \(\rho\) of dimension \(a\ge2\)
take unit vectors \(v,w\). For the unweighted length-16
walk on \(g\), use the regular estimate on
\(\rho\otimes\bar\rho\) after removing the invariant vectors.
This estimate passes to all nontrivial irreducibles since
each occurs in the regular representation. The invariant
part gives the uniform group average \(1/a\) by Schur
orthogonality. Thus
\[
     \mathbb E|\langle v,\rho(g)w\rangle|^2
                   \le 1/a+17/256 < .76^2 .
\]
Cauchy–Schwarz proves the weighted claim independently
of the phase. Apply this bound on all free intervals, then
average over the fixed signs. Since \(.76^3<1/2\), the
four frequencies together cost below \(4\cdot2^{-3200000}\).
Dividing by the normalized target mass, which lies within
\(2^{-7436}\) of one by the scalar estimate, proves (2).
This avoids assuming independent walks at the different primes.

## Taking the two sieve sums

Truncate the Möbius sum on \(c\) at \(R=2^{288}\).
The [divisor tail](quadratic_line_radius_strip_singular_grid_cmspintail.md)
bounds its absolute mean error, also after imposing either
event \(\mathcal F\) and \(A_Z\), by
\(2^{-86}+2^{-4814}+2^{-1000000}\). A divisor \(q\mid c\)
with any prime factor at most \(Z\) is incompatible with
\(A_Z\). Use only squarefree \(q\le R\) with all prime
factors above \(Z\). For each such \(q\) separately, bound
the indicator of \(A_Z\) by inclusion-exclusion through
orders 79 and 80 on the events \(p\mid N,\ p\le Z\).
Applying both bounds before multiplying by \(\mu(q)\)
handles either sign.

In a term with small-prime product \(d\le2^{3600}\),
the modulus \(qd\) is squarefree. Its joint event in (2)
has size at most \(2^{80}d\): one axis at each prime of
\(q\), and at most \(2p\) points for every prime of \(d\).
There are at most \(2^{288+3600}\) terms in either sum.
The full discrepancy is bounded by
\[
             2^{288+3600+1840+2-7436}=2^{-1706}.
\]
At TF40 and TF42 the corresponding exponents are
\(-2306,-2066\).

The uniform model has \(\sum_{p\le Z}a_p<9\). In fact,
using \(\sigma=1+1/180\), the positive logarithm coefficients
of the [four-character product](quadratic_line_radius_strip_singular_grid_cmspintail.md)
give
\[
  \sum_{p\le Z}a_p
  \le 2^{1/4}\log(4\cdot181)+
             \sum_{n\ge7}\frac{2}{n(n-1)}<9 .
\]
For split active primes use \(a_p<4/p\) and
\(p^{\sigma-1}\le2^{1/4}\). For the rest the last sum
suffices. Thus the gap between the two model bounds is at
most \(9^{80}/80!<2^{-140}\), times \(\prod_{p\mid q}\beta_p\).
Summing these weights costs less than eight even before
restricting \(q\). The ideal-model tail beyond \(R\) is
less than \(2^{-141}\), both by the
[weighted Euler bound](quadratic_line_radius_strip_singular_grid_cmspinmass.md).
The limiting product is
\[
  \prod_{p>Z}(1-\beta_p)\prod_{p\le Z}(1-a_p)=C W(Z),
\]
over the active primes. The summed errors give (1).

### Effect on a sign-changing rule

For the scalar Fourier inversion with the mask phase, the
four low frequencies give exactly
\(4\Pr_{\rm raw}(F=j,Y=y\bmod4)\) before normalization.
All higher frequencies cost less than \(2^{-7436}\).
Here the raw distribution is uniform before fixing the low
target, with the suffix still fixed. Applying the same scalar
estimate to the denominator shows that the conditional
distribution of \(F\) differs from its two-digit version by
less than \(2^{-7433}\) per atom. This transfers the
[fixed-mask bound](quadratic_line_radius_strip_singular_grid_cmspinbands.md)
at \(m=2\) through the entire range of this note. It also
transfers the sharper [two-digit estimate](quadratic_line_radius_strip_singular_grid_cmspinresponse.md).

For \(Z\le2^{45}\), (1) and the [product enclosures](quadratic_line_radius_strip_singular_grid_cmspinroughprice.md)
give \(\Pr(c=1,A_Z)>.054\). Conditioning on those survivors
changes each response probability by less than
\(2\cdot2^{-85}/.054<2^{-79}\). Therefore every prescribed
response for a nonzero mask has conditional probability
**below \(1/2+2^{-78}\)** by the two-digit estimate. The
half main term is sharp because an exceptional mask has at
most two possible responses even on the surviving subset.
Only the original input is required to survive. These rates
measure failures on individual inputs. Parity error after
summing them would require a separate analysis.

## Physical cutoffs and checks

The following bounds round outwards, using (1) with its
explicit error. The second column divides by the separately
controlled primitive mass, and the third uses all raw words
in the same signed slice.

| Cutoff | Fraction of primitive words surviving | Fraction of all words primitive and surviving |
|---|---:|---:|
| TF40 | .06416687–.07035599 | .06074595–.06660511 |
| TF42 | .06124197–.06685685 | .05797698–.06329251 |
| TF45 | .05732150–.06221634 | .05426552–.05889940 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinrough.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinrough.py)
checked both local events at fourteen active primes through
127, seven of each kind. The 16,352 words gave 3,650 with
overlapping events, and 858 were imprimitive. Direct tree
and spin tests matched on 1,461 occupied slice and cutoff
combinations. A separate integer progression sieve checked
23,125 signed labels using the primitive representation
formula. Through 127, the 5,383 surviving primitive words
represented 4,110 distinct positions, 2,901 of them prime.
These small labels include primes below the cutoff, which
are removed under the stated roughness definition.
Dropping the gcd changed 202 word and cutoff tests,
removing just the axes changed 25,313, and first-order
subtraction alone changed 4,364.

All 8,784 high-frequency phase comparisons passed. At order
four the extra mask phase broke four pairings. An added
nonlocal term at distance two broke 40 pairings at order
eight. Independent review verified the tensor estimate,
the scalar transfer and the two sieve orders. The two runs
used **.52 M4 CPU seconds**, .56 summed wall, peak RSS
24,379,392 bytes. No physical production sieve, trained
predictor or accelerator was used. A prime contributes once
in this selection, but composite positions can have many
primitive representations. The screened word fractions
therefore cannot be used as prime probabilities or as
unweighted counts of the actual short start progression.

### Direct-search control at the actual start resolution

For TF40 and TF42 also price a different experiment. Fix an
admitted slot, choose a uniform start, reject on the ordinary
trial factors and repeat with fresh uniform starts until one
candidate survives. Combine the [finite-start prime ceilings](quadratic_line_radius_strip_singular_grid_cmspinupper.md)
with the [direct wheel](quadratic_line_radius_strip_singular_grid_shortscan.md).
Require a lower bound on trials to reach half odds even if
the direct sieve were free. Allow fresh independent screened
draws and also test the weaker bound assuming only those
marginals. Price one proof path per attempt, an independent
replay on a success and the existing 75-day reserve at the
projected rates. This control should require far more than
a year even at the most favorable probabilities permitted by
the finite-start upper sieve. Do not extend a uniform bound
to an adaptive choice using the sieve pattern.

### What a direct uniform draw can achieve

Here \(v\) is uniform on the \(2^{W-75}\) starts for an
admitted \(j\) and the [alternate length](quadratic_line_radius_strip_singular_grid_cmlength.md).
The probability measure in this calculation is on those
starts, with one trial per accepted draw. Each active prime
rules out two residues, since the slope in \(v\) is invertible.
The [TF26 census and finite-interval comparison](quadratic_line_radius_strip_singular_grid_shortscan.md)
give the lower bound at TF\(b\), \(b=40,42\),
\[
 P_b > .115273116\,(26/b)(1-E)-10^{-29},\qquad
 E=\frac{12(2.072)}{8192\cdot26\log2}
  +\frac1{40}\left(\frac1u-\frac1v+\frac2{u^2}\right)
  +\frac2{2^{26}-2}<.0005 ,
\]
where in this formula only \(u=36\log2,\ v=42\log2\).
Use the [two split classes](quadratic_line_triple_sum.md)
above the census, applying the second partial summation range
through 42 for both cutoffs. The final term covers higher
powers in the logarithm. The finite-start loss uses the
order-39 lower polynomial with error at most
\(2.77^{40}/40!+2^{-159}<10^{-29}\), since both populations
are longer than the earlier \(2^{2040}\) interval.

All actual labels exceed the physical cutoff. Divide the
[unconditional fixed-slot prime bounds](quadratic_line_radius_strip_singular_grid_cmspinupper.md)
by the survivor floors. The independent-trial column in the
table is a **necessary minimum** from applying the half-odds
formula at the upper bound \(p_*\). The marginal column
uses only the union bound with the same per-draw ceiling.

| Sieve | Survivor floor | Per-survivor prime ceiling | Minimum independent trials | Minimum with marginals only |
|---|---:|---:|---:|---:|
| TF40 | .07480 | \(4.04\cdot10^{-6}/.07480\) | 12,834 | 9,258 |
| TF42 | .07125 | \(9.42\cdot10^{-6}/.07125\) | 5,243 | 3,782 |

The [replay](quadratic_line_radius_strip_singular_grid_cmspinrough.py)
verified the independent crossings by integer powers on
both sides of one half. Under the [fixed full-path
charges](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
use one path per attempt, one independent replay, 75 reserve
days and optimistically free generation and sieving.
At 6.6899224 ms per square and 0 or 1 ms per linear operation
with the stated size multiplier, the resulting minimum
independent-trial budgets are **960.93 or 1,118.01 single-T4
years** for TF40, **380.46 or 439.66** for TF42. An annual
budget fits nine or eight attempts. Even nine give probability
below .04861% or .11899% respectively by the marginal bound.

The time figures depend on charging every attempt the
specified path duration. They bound the budget required
for this uniform-draw strategy, including the successful
path and its replay. An informative choice of the slot or
start after observing additional data needs its own
conditional analysis. The separate TF45 cost projection
uses a different population. The final run including the
two earlier sets of checks took **.27 M4 CPU seconds**,
.29 wall, peak RSS 24,936,448 bytes.
