# Direct jumps in the two Euler exponents

## Protocol · 2026-12-19

Keep the [two geometric address words](prime_norm_half_tags.md).
Try two exact shortcuts to evaluating \(E^7\) at the
requested slot indices.

* Condition on the dyadic class of the signed first
  coordinate in \(4x^2+3y^2\) using
  [signed parameter blocks](prime_norm_blocks.md).
  Project to \(N=31\bmod96\) first. Group equal high
  continuations after removing the known carry, or
  obtain all continuations as scalar linear combinations
  of a small common list. Predict full rank already at
  precision \(12M\) for \(M=2^p\), even after binary
  cancellations. Also test retaining the carry and
  aggregating actual weighted slots before grouping.
  Reject the rank claim on a single dependence.
* For a late jump replace both signed exponents by
  integer quadratics that permute every dyadic ring.
  For fixed first coordinate the second is then
  unique modulo \(2^b\). Try secants on low residue
  classes and sum an entire clipped interval at once
  by floor differences. Compare with one choice per
  input and with arbitrary affine formulas assigned
  to inputs after seeing them. Test the extra bit
  from the secant instead of a tangent.
* Use every binary residue through \(M=64\). Recover
  the rank over the binary field and check the complete
  sum of continuations against a signed or positive
  norm census through \(16M^2\) in the normalized
  exponent. Stress an insufficient prefix and dropped
  carries. For the affine formula test all residues
  modulo \(2^b\) through 128. Exhaust all possible
  individual affine maps through modulus 16 and compare
  with the coverage lower bound on consecutive domains
  of every length. Check a dyadic tangent failure.
* Test all four-slot rows \(N_i=127+480(a+i\Delta)\)
  with \(0\le a<8,\ 9\le\Delta<13\). Compare
  each final high jump on its full signed coordinate
  box with direct positive counts, Euler parity and
  the geometric field answer. Check earlier jumps
  against the actual box residues, including wrapping
  and negative endpoints. Use aligned two-row examples
  with separated and coincident leading positions.
  Reject any route whose mandatory explicit terms or
  patches alone exceed annual traffic at one bit per
  term and 320 decimal GB/s. No production labels,
  model fitting, accelerator or holdout consumption.

## Signed classes and their high continuations

The [Euler rule](prime_norm_prefix.md) on \(N=31\bmod96\)
gives the parity of the positive solutions of
\(4x^2+3y^2=N\). Both coordinates must be odd,
\(3\nmid x\), and \(y^2=9\bmod32\). Take each sign
uniquely by \(x=1\bmod4,\ y=3\bmod16\). Then
\[
 R=(N-31)/96=e(x)+f(y),\qquad
 e(x)=(x^2-1)/24,\quad f(y)=(y^2-9)/32 .
\]
The original Euler degree is \(4R+1\), and every
physical stride is divisible by 96. Projecting to this
degree class keeps the requested geometric answers.

Fix \(M=2^p,\ p\ge1\), and the target residue
\(\rho=R\bmod M\). Choose all \(2M\) representatives
\(x\) in \((-6M,6M)\) with \(x=1\bmod4,\ 3\nmid x\).
For each take the unique \(y=3\bmod16\) in
\((-8M,8M)\) with \(f(y)=\rho-e(x)\bmod M\).
Indeed \(f(3+16v)=8v^2+3v\) is a permutation
modulo \(M\) since each difference is the input
difference times an odd integer.

The unrestricted signed lifts are \(x+12Mu,y+16Mv\).
Set \(c_x=(e(x)+f(y)-\rho)/M\), so
\(0\le c_x<4M\). The contribution to the section
retaining indices \(\rho+Mj\) at degrees \(j\) is
\[
 z^{c_x}P_x,\qquad P_x=\Theta_{6M,x}\Theta_{8M,y},
 \qquad \Theta_{A,a}=\sum_{u\in\mathbb Z} z^{Au^2+au}.
\]

**After removing the known carries, the \(2M\) products
\(P_x\) are linearly independent through degrees below
\(12M\)** over every binary extension field. For
\(|u|\ge2\), the first exponent is at least
\(24M-2|x|>12M\). Likewise the second exponent is
above \(16M\) for \(|v|\ge2\). The only nonconstant
terms from the individual factors in range have odd
degrees \(6M\pm x\) or \(8M\pm y\). Every product of
two of these has even degree.

Suppose a vanishing linear combination uses \(s>0\)
nonzero scalars. The first coordinates give exactly
\(2s\) distinct odd sites, since no two representatives
are negatives. All must be hit by the second coordinates.
There are at most \(2s\) such hits. This forces every
one to occur in range, once per site, with no overlap
between second-coordinate hits. But the first set of
degrees sums to \(12Ms\) and the second to \(16Ms\).
This proves the rank claim even after all cancellations
in the binary products.

**Keeping the carries** still gives rank above
\(2^{p/2-8}\) through degrees below \(16M\). Distinct
leading degrees give independent series. A fixed carry
fixes the norm \(N=31+96(\rho+Mc_x)<336M^2\).
There are at most \(6\tau(N)\) signed representations
by the [Eisenstein integer count](prime_norm_concentration.md).
Here \(N\) is coprime to six. Every prime \(l\ge16\)
has \(a+1\le l^{a/4}\) at exponent \(a\), and for each
of 5, 7, 11, 13 use \(a+1\le2l^{a/4}\). The latter
follows by checking \(a=0,1,2\), then bounding the
ratio of consecutive fourth powers by \((4/3)^4<5\).
Thus \(6\tau(N)\le96N^{1/4}<2^9\sqrt M\).
Divide the \(2M\) branches by this multiplicity.

## Alignment of all rows

For a [group of eight](prime_norm_half_tags.md)
align all nonzero-weight slot series at the maximal
target \(R_*\) among those slots. The first row's
zero endpoint is omitted. The aligned series is the
sum of the signed norm series shifted by
\(R_*-R_i\) with coefficient equal to each slot tag.
The physical anchor is below its step, so the finite
and geometric forms agree through \(R_*\). Group all
these terms at the same centered first coordinate \(x\)
before testing the high continuations.

Take \(k=166096420,\ X=2^{2k}\), and \(p_*=k-72\).
At all cuts through \(p_*\) the maximum slot is
separated from its own neighbors by more than
\(16M^2\) since the projected stride exceeds
\(X/(96\cdot2^{26})\). The target itself exceeds
\(16M^2\). In comparing different rows only the
largest active slot of each can achieve the group
maximum. Freeze all slopes and one of the two
independent anchor words. The other is uniform on
\(K=2^{k+400}\) positions with projected step
\(m/96\) and \(mK>2^{2k-58}\). The chance the two
largest active indices differ by at most
\(16\cdot2^{2p_*}\) is at most
\[
        \frac{32\cdot96\cdot2^{2p_*}}{mK}+\frac1K .
\]
Across the 56 row pairs in the two groups the total
is below \(2^{-68}\). On the complementary event
the first \(16M\) terms of each high continuation
come exclusively from the maximal slot, at every
\(p\le p_*\). The common tag there is nonzero.
The first \(12M\) degrees after removing its carry
therefore have the full normalized rank. The earlier
rank bound with carries also holds simultaneously.

Consequently a scheme forming all branch continuations
from common scalar linear combinations of a stored
basis needs at least \(2^{p+1}\) basis members in
the normalized version and more than \(2^{p/2-8}\)
with the carries retained. At \(p=150\) even the
latter exceeds \(2^{67}\). This concerns recovering
the individual high profiles in this encoding.
A computation of the final sum alone or a representation
allowing arbitrary polynomial multipliers could avoid
the basis cost.

## Jumping directly to a high modulus

For an individual label write \(x=1+4r,\ y=3+16s\).
Use
\[
 A=(N-31)/32,\qquad G(r)=2r^2+r,\quad H(s)=24s^2+9s .
\]
The desired sum is \(G(r)+H(s)=A\).
The exact equality forces \(3\nmid x\), since \(A\)
is divisible by three. Early congruences may include
additional pairs. Both polynomials permute every
dyadic ring by the odd difference-quotient test.
For \(q=2^b\) let \(F(r)\) be the unique residue
\(s\) with \(H(s)=A-G(r)\bmod q\). The odd derivative
of \(H\) permits precision doubling at an individual
input. Also \(\gcd(F(r)-F(r'),q)=\gcd(r-r',q)\).

The minimum number of affine maps modulo \(q\) that
cover this graph at every input of a consecutive
interval of length \(L\) is exactly
\[
             \min(2^\ell,\lceil L/2\rceil),
                      \qquad \ell=\lfloor (b-1)/2\rfloor .
\]
The map assigned to an input can be chosen arbitrarily.
For the upper bound use the secant through the first
two inputs of each residue class modulo \(D=2^\ell\).
The slope exists by the gcd identity. For
\(P(r)=G(r)+H(ar+c)-A\) the quadratic coefficient
is \(2+24a^2\), of valuation one. Along that class the
error relative to the first two values at displacement
\(jD\) is \((2+24a^2)D^2 j(j-1)\). Its valuation
is at least \(2+2\ell\ge b\). For shorter lists one
can simply pair the inputs. This applies the
[secant principle](quadratic_line_radius_analytic.md)
directly to the signed norm graph.

For the lower bound, restrict to the first
\(\min(L,2^{\ell+1})\) consecutive inputs. Three
matches on one affine map would give three roots of
\(P\). Let \(d\) be the smallest valuation of a
pair difference. Relabel so \(r_0\) is isolated
modulo \(2^{d+1}\) and the distances to \(r_1,r_2\)
both have valuation \(d\). The remaining distance
has valuation at least \(d+1\) and at most \(\ell\).
The two divided differences of \(P\) at \(r_0\)
are zero modulo \(2^{b-d}\). Subtract them to obtain
\((2+24a^2)(r_1-r_2)=0\bmod2^{b-d}\).
This requires \(b\le1+d+\ell\le2\ell\), impossible.
Every affine map covers at most two of these inputs.

### Exact clipping and cost

In the signed box \(0\le G(r),H(s)\le A\) let the
second coordinate range from \(s_0\) to \(s_1\).
On an affine patch with residues \(v+jw\bmod q\)
the exact number of admissible pairs is
\[
 \sum_{0\le j<n}
 \left(\left\lfloor\frac{s_1-v-jw}{q}\right\rfloor
      -\left\lfloor\frac{s_0-1-v-jw}{q}\right\rfloor\right).
\]
This takes two [Euclidean floor sums](pell.py) per
patch. With \(q>A\) the only possible sum in
\([0,2A]\) congruent to \(A\) is \(A\) itself.
At the full physical width choose \(b=2k-5\).
Then \(\ell=k-3\). The first coordinate interval
contains every \(|r|\le2^{k-18}\), since
\(A>2^{2k-33}\). Even an optimal affine cover of
this interval needs more than \(2^{k-18}\) maps.
At one bit of explicit traffic per map and 320 GB/s
this exceeds \(2^{166096335}\) years on one slot.
This bounds a complete graph cover, including the
patches later returning zero. Finding a compressed
description of only the occupied inputs is open.

The [fixed-wheel proof budget](prime_norm_half_words.md)
under Dirichlet GRH assumes zero prior exclusions and
over \(2^{k+377}\) eligible prime anchors per slot at
every slope. It leaves 16,181,565–17,718,301 seconds
including the remaining work to obtain both words,
after public TF28 work, input, setup, 75 days reserve,
one deterministic T4 primary and independent signed
replay. Neither explicit procedure fits. The
.5020640268 conditional reduction still requires a
working reader. The [direct model](prime_near_precision.md)
continues to project 139,017–159,354 years for 50%
on one M4 thread and one T4.

## Replay and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_jump.py
~~~

The [replay](prime_norm_half_jump.py) found all 126
full ranks and verified 87,360 shifted coefficients
by direct positive representations. Reducing the
prefix to \(2M\) lost rank on every panel. Dropping
the carries changed every panel. All 56 separated
two-slot alignments retained the full rank. Equal
targets with equal weights canceled on 14 examples,
while distinct weights retained rank in all 14.
These controls use individual leading terms to
exercise the separation argument.

All 21,844 secant comparisons passed. Tangents
failed 2,184 times. The exhaustive lower-bound
comparison covered 4,680 affine maps. All 340 short
intervals attained the covering number. The 128
positions and 128 field words matched the independent
norm and Euler calculations. Among 4,691 floor-sum
patches, 2,769 were empty. Early modulus cuts gave
784 excess counts and 402 parity errors. These were
arithmetic checks on overlapping labels, without
training or prime-density inference. Two low-priority
runs used .51 M4 CPU seconds, .58 summed wall seconds
and 36,896,768 bytes peak RSS. No GPU or cloud work.
