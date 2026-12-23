# All adaptive masks on the same translated positions

## Protocol · 2026-12-19

The [first section obstruction](prime_norm_half_fiber.md)
treats one fixed mask on each group. A common wheel
residue and a longer interval of possible origins can
move the last depth covered much closer to the final
degree. Allow arbitrary changes to the aligned masks.
Test whether the size of a vector basis replaces the
number of possible subset choices in the sparse
prefix bound.

* Use the [three common-slope rows](prime_norm_half_mix.md)
with a single extra random shift and the
[accepted residue law](prime_norm_split.md). Conditional
on these extra draws, require the same prime supply,
single and pair bounds, independent anchors, composite
mark charge and signed proof budget. The new origin
can exceed a stride. Use finite masks with correct
endpoints. Explicitly price generation, rejected
residues, alignment and extra geometric terms. Keep
the fixed-origin control and test the limitation on
transferring improved bounds back to it.
* Use the complete list of translated target vectors
on each residue. Take greedy bases in chronological
order, removing the accepted positions after each
pass. Ask whether the first \(R\) layers capture every
position whose own linear projection can be a nonzero
answer with at most \(R\) nonzeros on its prefix.
Allow the projection to depend on that very position.
Compare dimension one, the 45 mixed bits and the
full space of position weights. At \(R=2^{67}\)
aim for depth \(H-160\) with exceptional probability
below \(2^{-60}\). Test the same argument on zero
answers and give the correct decision-tree scope.
* Exhaust every list of five two-bit vectors and
  every list of four three-bit vectors, all binary
  projections and \(R=1,2,3\). Compare exact sparse
  targets and greedy layers, test sharpness, allow
  dependent inputs and a zero functional, and try
  dropping one pass. Include a rank-one case where
  the whole series has small support after applying
  a recurrence.
* For miniature translations take \(D=16,\ W'=7\),
  \(m=30DW'\), base 127, shared residue modulo
  seven and common block shifts 0 through 7.
  Use row lengths four, two and two. Check small
  anchor patterns with a shared step, compare actual
  Euler parities and direct positive representations,
  count targets in all dyadic residues and test every
  binary mask at each depth through 14. Include
  overlapping labels and coincident anchors. No
  physical search, data fitting or accelerator work.

### Residue correction before the toy replay

Use \(D=128\) at base 127 so that \((127+1)/D=1\)
is odd. The earlier proposed 16 gives an even quotient.
Take shared slope multipliers 1 and 3, anchor patterns
\((0,0,0),(0,1,2),(3,1,0)\). Check the step
valuation at this corrected modulus.

### Stronger selector after the first tests

The independent prime-researcher suggested also giving
the selector every sparse list of absolute indices and
values, and overflow flags. This includes evidence
from zero answers. Give it the target residue at the
deepest permitted cut. Test the full adaptive transcript
as a function of the remaining unknown high target,
including earlier residues and a second copy after
clearing a fixed common denominator. Exclude the
high target and lengths or relative offsets that give
it away. Keep these restrictions explicit.

Test a short/long split at \(2^{180}\) translated
positions per interval and a refinement by a concave
majorant for the Brun–Titchmarsh count. Include both
the randomized shift and the original fixed wheel.
Use all \(2^{23}\) directions as a conservative
dimension cap, and compare dimension 45. Confirm the
smallest integer suffix length giving a sub-half bound
with directed arithmetic. Test constant-response
runs exhaustively on short tapes including overflow,
current coefficient and zero output. Include a case
where releasing distance from a hit to the endpoint
creates more intervals than the argument permits.

## Results

For the [three common-slope rows](prime_norm_half_mix.md)
with one additional common shift, **every linear
combination of the raw slot series** giving a nonzero
answer has more than \(2^{67}\) nonzeros in the
section prefix through the target, simultaneously
through depth **332,192,680**, except on probability
below \(2^{-60}\). This allows choosing the weights
after seeing the actual input. For the space generated
by the 45 answer bits the depth is 332,192,697.
A full prefix would take over 667 days even at one
bit per nonzero and 320 GB/s. The proof uses neither
prime independence nor GRH.

A separate selector bound includes the information
from sparse zero answers. Even with **every absolute
sparse list and overflow flag** and all the lower target
bits, the chance of picking a prime is below .498236
through depth 332,192,534, with the remaining high
target hidden. It includes adaptive use of the data.
This second assertion concerns a specified information
model. An evaluator given the full target can use
other arithmetic.

### Adding a shared translation

Take \(X=2^H,\ H=332192840=2k,\ K=2^{k+400}\),
\(J=K/2^{32}\), the same \(D=2^d,\ d\ge117521799\),
odd wheel \(W\), \(m=2DW\), \(W'=W/15\) as in the
[wheel sampler](prime_norm_split.md). Let \(c_*\)
be odd in \((0,30)\) with \(Dc_*-1=7\bmod15\).
Let \(n=4194303\) be the largest width. Use
\[
 \begin{aligned}
 A_0&=m\lceil X/(2^{27}m)\rceil+Dc_*-1,\qquad
 Z=\lfloor .97X/m\rfloor,\\
 A_i&=A_0+m a_i+30D(r+W'z),\\
 \Delta&=\lfloor X/(64nm)\rfloor+b',\qquad s=m\Delta .
 \end{aligned}
\]
Independently draw the three \(a_i\) uniformly below
\(K\), the common \(b'\) below \(J\), the common
\(z\) below \(Z\), and the common \(r\) uniformly
below \(W'\) subject to \(\gcd(A_0+30Dr,W')=1\).
Only the small residue word \(r\) needs the gcd test.
The acceptance share among the \(W'\) residues is
\[
 \eta=\varphi(W')/W'=15\rho/4,\qquad
 \rho=\varphi(m)/m>.03240017066179 .
\]
There are \(Z\varphi(W')\) equally likely translations.
The effective mass after restoring the dyadic part
of the Euler step is
\[
        2^{d-2} Z\varphi(W')=\rho m Z/32
            >.969\rho X/32>1.0046\,2^{H-10}.
\]

Because \(mK<X/2^{56}\) and \(mJ<X/2^{88}\),
we have \(X/2^{27}<A_i<.971X,\ s>X/2^{29}\),
\(ns<X/64+X/2^{66}\) and each label is below
\(511X/512\). The [GRH count](prime_norm_prefix.md)
needs these label bounds, the same prime support of
\(m(j-i)\), and \(nJ<K\). All hold uniformly at
each fixed \(r,z\). Thus the conditional single,
averaged pair, composite mark, distance and prime
supply statements of the [mixed selector](prime_norm_half_mix.md)
apply, including over \(2^{k+377}\) eligible prime
anchors per slot and slope. The larger origins require
the two endpoints of each finite geometric mask.
For gap \(g=s/24\) replace each
\(1/(1+\alpha u^g)\) by
\((1+(\alpha u^g)^{n_i})/(1+\alpha u^g)\).
Use all five contributions with their own lengths.
This gives the same .50336160 conditional floor
up to the following sampling allowance.

Draw each shared value with the smallest enclosing
binary word. Using \(\rho>1/31\), the residue
acceptance probability exceeds \(15/248\) per try,
and the block acceptance is at least one half.
Cap at 1,024 and 128 attempts respectively. The
combined failure probability is below \(2^{-80}\).
Using at most 48,574,160 bits per residue attempt
and \(k+458\) bits per block attempt costs at most
224,959,223 packed bytes in expectation and 8,958,090,934
at the cap, including the original three anchors and
slope. One can stream attempts. Charging a further
2–10 seconds per 20,762,103 extra random bytes even
at the cap takes at most 855–4,275 seconds. After
the earlier setup, raw inputs, 75 days reserve,
deterministic primary and independent signed replay,
the residual is **16,192,834–17,719,388 seconds**.
At ten separate endpoint evaluations this leaves
18.74–20.51 days each, including all other arithmetic,
gcd and wheel work, retry, cancellation and decoding.
Neither this timing assumption nor a fast reader has
been established at full size.

### Greedy layers

Fix the independent anchor words and common slope
before varying the translation. Align every raw
slot at \(I=\max_j I_j\), \(I_j=(N_j-7)/24\).
The vector-valued series has components
\(u^{I-I_j}E(u)^7\), one per slot. It is fixed on
this family of translations. Any fixed linear map
of the vector, such as the 45-bit mixed answer, can
be used as the starting series. The remaining number
of coordinates is denoted \(D_0\). The coefficient
index advances by \(5\cdot2^{d-2}\) per unit of
\(t=r+W'z\). Distinct translations give distinct
indices.

On an ordered list of vectors, scan once, accepting
each vector outside the span of the previously
accepted vectors. Remove the accepted positions and
repeat with a fresh basis. At most \(D_0 R\) positions
are selected in \(R\) passes. If a vector survives
all passes then it was in the span of the earlier
members of each of \(R\) disjoint bases. Each linear
functional nonzero on it must be nonzero on at least
one earlier vector in **each** pass. Its prefix count
including the target exceeds \(R\). This argument
allows a different functional at every target and
applies over any field. The bound is sharp for \(R\)
successive copies of a basis. A vector-valued reply
nonzero at the target has a nonzero scalar coordinate.

At depth \(b\), partition the translated targets by
their residue modulo \(2^b\). The count of possible
residues is at most \(2^{\max(0,b-d+2)}\). Apply
the lemma to each list of target vectors, which
is a sublist of the full section prefix. For
\(b\ge d-2\) the exceptional probability is at most
\[
      \frac{D_0 R\, 2^b}{2^{d-2}Z\varphi(W')}.
\]
On any one input the deeper prefix for a particular
projection is a subset of the earlier one. The union
is already over all projections, so the same bound
covers any chosen cut through \(b\). No independence
between continuation coefficients is needed.

| Coordinate space | Dimension cap | Depth | Fraction of \(2^{-60}\) used |
|---|---:|---:|---:|
| One fixed scalar | 1 | 332,192,703 | .995358 |
| Mixed projections | 45 | 332,192,697 | .699861 |
| All actual positions | 7,986,469 | 332,192,680 | .947642 |
| Padded positions | 8,388,608 | 332,192,680 | .995358 |

The same ceilings with the remaining slack apply to
clearing the three fixed residual denominators. As
in the [denominator argument](prime_norm_half_fiber.md),
for \(j\le d-2+158\) each factor expands support by
at most \(2^{30}\), since \(I/g<2^{29}\).
A numerator with \(R\) entries forces support at
most \(R2^{90}\) at that early endpoint. Even the
old anchor count \(K\) alone suffices for an error
below \(2^{-150}\) using simultaneous translation
of the three original anchors, or use
\(Z\varphi(W')\ge K\) directly. At later cuts all
three residual gaps exceed the target except for
\(\nu_2(\Delta)\ge128\), of probability \(2^{-128}\).
This argument covers the fixed product and its
subproducts. A target-specific polynomial capable of
annihilating a long run falls outside this step.

For the original fixed residue, the count of
translations cannot in general be enlarged this way.
On one earlier line the synthetic sparse polynomial
\(\sum_{j<K}u^{I_0+j m/24}\) gives a nonzero answer
at every listed target, yet all its residues are
distinct at \(b=d-2+\log_2 K\). This controls what
the translation argument alone can prove.

## Giving the selector the sparse zero answers too

The preceding count allows arbitrary weights, but a
zero can itself be informative. Now grant a selector
the fixed independent anchors and slope, the deepest
residue \(I\bmod2^B\), independent coins, and the
following data for **all** projections and depths
\(j\le B\) at once.

* If the section through the target has at most \(R\)
  nonzeros, give the complete absolute coefficient
  indices, values and the value at the current target.
* Otherwise give a dense flag. Include a second copy
  of these data after multiplication by the common
  residual denominator product at each cut.

The only private variable in this comparison is the
remaining high translation. The list omits the absolute
endpoint itself, trailing zero counts, distances to the
endpoint and input-dependent timing. Any of these can
encode the hidden target. The selector may use any
decision rule on the specified record and make one
final proposal. For the original fixed-residue version
give the anchor **differences** instead of the anchors,
leaving the minimum anchor hidden.

Fix a deepest residue and let the target increase.
The full and denominator-cleared vector tapes at every
shallower depth are fixed. A list can acquire a new
point or change to dense only when some functional
sees one of its first \(R+1\) hits. The greedy bound
on the **full** section gives at most \(D_0(R+1)\)
such sites per tape, simultaneously over the forms.
An instantaneous nonzero target value can require
one additional boundary per site. In total the
entire response is constant on at most
\[
                C_B=1+4(B+1)D_0(R+1)
\]
intervals per deepest residue. This also covers
observing the transcript only at a subsequence of
targets. Each interval fixes a single proposed slot.

### From intervals to prime probability

For the randomized shift, first include all raw
\(0\le t<ZW'\), even rejected residues. After fixing
the deepest residue the candidate labels on each
interval form an arithmetic progression of step
\(q=30D\cdot 2^{B-(d-2)}=120\cdot2^B\), so
\(q/\varphi(q)=15/4\). A nonunit progression contains
no prime of this size. On a unit interval of length
\(l>1\), the [Brun–Titchmarsh inequality](prime_norm_public_sieve.md)
bounds the prime count by \(2(q/\varphi(q))l/\log l\),
using an interval of length \(ql\). Count on the
whole raw interval before dividing by the actual
accepted share \(\eta\). This is an upper bound even
if some of the rejected translations would give
a different set of feasible choices.

For \(D_0\le2^{23}, B=H-320\), \(C_B<2^{122}\).
Intervals of at least \(2^{180}\) have combined
probability at most \(2/(\rho\,180\log 2)\).
Shorter intervals cost at most
\(2^{122+180+10-320}=1/256\). Together these give
an upper below .498661.

For the refinement take \(f(l)=l/\log\max(l,8)\).
The scaled function \(2(q/\varphi(q))f(l)\) also
bounds the trivial short counts in both present
progressions. The function is linear below eight,
has a downward derivative jump there and is concave
afterwards. With \(M\) observations in at most \(C\)
intervals, Jensen bounds \(\sum f(l)\le C f(M/C)\),
padding with empty intervals. Here the average length
over all residue classes and intervals is at least
\[
       \bar l=\frac{.969\,2^{H-B}}{120 C_B}.
\]
Indeed there are at most \(2^{B-d+2}C_B\) intervals
and \(ZW'=Zm/(30D)\) raw translations. Thus the
prime-selection upper bound is
\(2/(\rho\log\bar l)\).

For the original sampler, decompose the three anchor
words into at most \(3K^2\) lines by subtracting their
minimum. The progression step at fixed residue is now
\(m\,2^{B-d+2}\), with ratio \(1/\rho\).
Across all lines and residues the mean length is at
least \(2^{117521797+\log_2 K-B}/(3C_B)\).
Apply the same concavity inequality to all lengths
at once. These bounds are unconditional on GRH.

| Origins | Dimensions | Last certified depth \(B\) | Upper | Same bound at \(B+1\) |
|---|---:|---:|---:|---:|
| Shared translation | \(2^{23}\) | 332,192,534 | .498236 | .501039 |
| Shared translation | 45 | 332,192,552 | .499611 | .502429 |
| Original | \(2^{23}\) | 283,618,317 | .499367 | .502182 |
| Original | 45 | 283,618,334 | .497948 | .500747 |

The last column is rounded for comparison. The
calculation checks the sign on each side with
directed natural logarithms. These are crossings of
an upper bound. They leave open selection with more
knowledge of the high target.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_bases.py
~~~

The [replay](prime_norm_half_bases.py) verified 15,360
finite greedy comparisons, with 222 strict containments,
3,786 sharp bounds and 9,862 failures on dropping a pass.
On 288 actual translated targets and 1,554 residue lists
it checked 292,258 projected prefixes against aligned
Euler coefficients and positive norm counts. It also
tested 2,048 collective transcripts with 6,699 changes.
A relative-distance control disclosed all 64 endpoints
from a single early nonzero. The independent
prime-researcher audit confirmed the translation
mass and greedy argument, supplied the sparse-zero
interval method and checked 2,048 small cases separately.
The first adjacent-depth assertion on the fixed sampler
used the larger \(H\) in an estimate of \(C_B\).
Using the actual depth recovered one extra bit there.
Including that check and the corrected price replay
used 1.33 M4 CPU seconds, 1.44 wall seconds and
45,268,992 bytes peak RSS. No GPU or cloud.
