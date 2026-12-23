# Priority gates on independent backup progressions

## Frozen test · 2026-12-18

Use independent raw affine layers at the [repair period](quadratic_line_radius_strip_repair.md)
for five words of \(n=2^{20}\) slots. At each slot take
the first sieve survivor. Focus on the first backup only.
Allow the algorithm to ignore every struck backup coefficient,
and even to choose all its other coefficients outside the
tested core positions freely. Include both signs, arbitrary
steps, cancellation, sharing and all pre-existing sieve data.

* At a prime \(p>n\) predict that a singleton strike lands
  uniformly, independently across primes. Use these strikes
  to give a uniform fixed-size subproblem at each backup,
  with at least \(\lfloor.117n\rfloor\) active and
  \(\lfloor.585n\rfloor\) inactive coordinates. Retain
  \(\lfloor.765n\rfloor\) backup survivors per word.
  Bound \(\sum_{p\mid P}2n/p^2<.070\) with a short census
  through \(2^{24}\) and a bound for the rest.
* Predict that with probability above .9999 over all five
  draws, 42,000 arbitrary geometric pieces of length at
  most \(n\) cannot meet these constraints. Test 75,000
  pieces when the ratio follows the prescribed slot tags.
  Count all possible supports algebraically. Price the
  exact coefficient identity, the composite allowance
  and the raw independent alternative.
* At width four and primes 5 and 7 with forbidden classes
  \(1,-1\), enumerate every pair of affine draws and
  compare conditional strike subsets after exposing
  nonsingletons. Check singleton placement and truncated
  variances on all coordinate subsets. At period 37 and
  width four check every progression against a fixed
  normalized line, including reflections. At width five
  over the field of four elements exhaust two geometric
  pieces, including repeated geometries and cancellation.
  Compare observed fixed-size supports against the
  polynomial bound. Include a counterexample to a single
  weighted whole backup. One small local thread and no
  new labels, training or cloud.

## Result and scope

The first backup already requires **more than 42,000**
geometric pieces, or **more than 75,000** pieces with
the prescribed slot weights. The joint exception bound
is .000002579. A piece may have any start and stride
modulo \(Q\), up to \(n\) consecutive terms and weights
\(x r^t\) over the 64-bit field. Different pieces can
overlap and cancel. The slot-weight case uses a constant
multiple of \(\alpha^i\) on each arithmetic progression
of slot indices \(i\). Ordinary unions of such progressions
are covered by the same count. The proof allows the
entire sieve transcript to be known before picking pieces.

This bound concerns exact synthesis of the weighted
theta polynomial, or an identity required to work on
arbitrary marker bits at surviving core sites. Nonlinear
decoding, approximations and searches using hits outside
the priority gate remain open.

Use \(Q=PH\), where \(P\) includes the split primes
\(n<p\le2^{26}\), as in the [digit sampler](quadratic_line_radius_strip_repair.md).
The streamed bounds give
\[
 s=\prod_{p\mid P}(1-2/p)\in[.76936,.76937],\qquad
 \lambda=\sum_{p\mid P}2/p<.265.
\]
Each word and layer draws its own uniform independent
\(a,b\bmod Q\) and uses \(j_i=a+bi\bmod Q\). Let \(S_{\ell i}\)
indicate sieve survival at layer \(\ell\), with primary
layer zero. The desired contribution at layer one is
\[
        \sum_{i<n} \alpha^i(1-S_{0i})S_{1i}\,c(j_{1i}) .
\]
Later layers contribute only if all previous layers
were struck. The event that any of the \(M=5n\) indices
needs over 30 layers costs at most \(M(1-s)^{30}\).
One can expose 30 whole layers in the proof even if
an implementation skips unused ones. The probability
of any signed collision among these positions is at
most \(2\binom{30M}{2}/Q\) by pairwise uniformity.

For the [high coefficient](quadratic_line_radius_strip_pieces.md),
the term at signed \(y=1+2j\bmod 2Q\) has address
\(T(Ly)=((Ly)^2-1)/8\). On the core, addresses coincide
exactly at opposite or equal signed arguments. On the
collision-free event every first-backup survivor in
the core requires weight \(\alpha^i\) if the primary
was struck and zero otherwise. This also holds in the
sum of all five outputs, so sharing a geometric query
with a vector of scalar multipliers between words cannot
evade the test. We impose **no constraints** at any
other positions.

## A mask with many uniform unseen coordinates

At \(p\mid P\), the unwrapped \(j_i\bmod p\) suffices.
There are exactly two forbidden residues. Since \(p>n\),
a nonconstant affine line strikes at most twice. Given
one fixed index and one forbidden residue there, each
of the other \(n-1\) indices excludes a different nonzero
stride leading to the second forbidden residue. Thus
\[
 \Pr(\text{sole strike at }i)=2(p-n)/p^2,\qquad
 \Pr(i\text{ struck with another})=2n/p^2.
\]
The second includes the constant all-hit line. Singleton
locations conditional on their occurrence are uniform.
They are independent across primes and words by CRT.
The [integer census](quadratic_line_radius_strip_backup_mask.py)
rounds \(2n/p^2\) down on the \(2^{-56}\) grid and adds
one grid unit per prime. For \(p>2^{24}\) use \(n/p<1/16\)
and the [lower sum through 24 bits](quadratic_line_radius_strip_gaps.md).
This gives
\[
 \eta=\sum_{p\mid P}2n/p^2
 <.063891849+(.265-.18215)/16 < .070 .
\]

Expose the first-backup lines. In each, take the first
\(m=\lfloor.765n\rfloor=802160\) surviving core indices,
when available. Independently, disclose for each primary
prime whether it has a singleton strike, leaving its
index hidden. Disclose all other prime strike sets.
Remove from the \(m\) indices those covered by any
nonsingleton primary hit. Within the remaining set,
conditional on the number of distinct singleton-covered
positions, that subset is **uniform**, since independent
uniform throws are invariant under every permutation
of the remaining sites. We can give the evaluator any
additional information, since the count below permits
all possible representations of each realized subset.

### Ensuring enough active and inactive sites

Exclude the all-hit digits across these ten lines at
cost \(10\sum_p2/p^2\le10\lambda/n\). For concentration,
use independent prime masks with any all-hit mask replaced
by zero. This gives a coupling without conditioning the
remaining moment bounds. The new single-site survival
\(\tilde s\) lies in \([s,s+\lambda/n]\).

For a fixed set of \(m_0\) positions, reveal these
prime masks sequentially. On a currently untouched
subset \(U\), the original number \(Z\) of new hits has
variance \(|U|x(1-x)\) for \(x=2/p\), by pairwise
independence. Replacing the mass \(w=2/p^2\) at \(|U|\)
by zero decreases the variance by
\(|U|^2w(1-2x+w)\). The conditional mean increment
for the final hit count is the centered truncated count
times the remaining survival product. Its magnitude is
at most two and the sum of conditional variances is at
most \(m_0\lambda\). Use the [exponential bound](quadratic_line_radius_strip_pieces.md)
in each direction with
\[
              L(t,v)=\exp[-t^2/(2(v+2t/3))].
\]
For one primary–backup pair the following estimates apply.

* Fewer than \(m+100\) backup survivors costs at most
  \(L(.76936n-m-100,n\lambda)<3.43\cdot10^{-16}\).
  By the signed period rounding bound, 100 or more
  noncore positions cost at most
  \(\binom n2(2^{-27}+2^{-100})^2/\binom{100}2
  <6.166\cdot10^{-9}\). This supplies the \(m\) sites.
* Conditional on those sites, the primary hit count
  \(A\) among them differs from \(m(1-\tilde s)\) by
  at most \(.003n\) except with probability
  \(2L(.003n,m\lambda)<1.956\cdot10^{-10}\).
* The number \(J\) of nonsingleton primary hits there
  counted with multiplicity is a sum of independent
  variables in \([0,2]\), of total mean at most \(m\eta\)
  and variance at most \(2m\eta\). Thus
  \(J\le .070m+.002n\) except with probability
  \(L(.002n,.14m)<3.986\cdot10^{-9}\).

These events give at least \(a=\lfloor.117n\rfloor=122683\)
active sites from \(A-J\), and at least
\(b=\lfloor.585n\rfloor=613416\) inactive sites from
\(m-A\), within each remaining set. Randomly retain
exactly \(a\) active and \(b\) inactive sites uniformly
within their classes. Reveal the union of the retained
sites. Given that union, the active subset is still
uniform by permutation symmetry. The bounds on \(A,J\)
used above depend only on counts and exposed nonsingletons.
Additional failure events such as signed collisions are
charged by union bound, without conditioning on them.
Across the five words this gives
\[
               \mathcal N=\binom{a+b}{a}^5>2^{2392304}.
\]
For the lower estimate, the mode of a binomial with
\(a+b\) trials and probability \(a/(a+b)\) is \(a\),
and its mass is at least \(1/(a+b+1)\).

## Pulling arbitrary pieces back to backup indices

Consider a candidate piece at \(u+dt\bmod Q\) with
\(0\le t<\ell\le n\). Compare to **all** first-backup
slots, before imposing the core or sieve. A zero step
can contribute to at most one site. A nonzero step
is injective on these times because their differences
are units modulo \(Q\).

As in the [signed incidence argument](quadratic_line_radius_strip_pieces.md),
for any three matched times let their odd coordinates be
\(\epsilon_j(2a_{r_j}+1+2b_{r_j}i_j)\bmod Q\), with signs
\(\epsilon_j=\pm1\). Their affine determinant in the
times must vanish. If the three matches span different
words or use mixed signs in one word, some intercept
has unit coefficient, even if a slot is matched at
both signs. The union cost is \(8M^3n^3/Q\).
Exclude additive order at most \(R=2n^2\) for any
backup step at cost \(5R(R+1)/(2Q)\). Hence three
or more matches must all be on **one line at one sign**.
The integer determinant of their times and slot indices
is zero since it has magnitude below \(R\) and is
annihilated modulo \(Q\) by twice that line's step.

Consequently the matches lie on a straight integer line
in the time–index rectangle. They fill every lattice
point of its primitive progression in that rectangle.
Indeed the gap vector between two matches is a positive
multiple less than \(n\) of the primitive step, so the
congruence at the two matches extends across the primitive
step by division by a unit. Reindexing the weights gives
one geometric sequence in the slot progression. A reversed
sequence uses the inverse ratio, and a zero ratio is a
singleton. With at most two matched times, allow any
pair of sites across words and any two weights. Repeated
matches of a single site can be combined. Restricting
to the retained coordinates now only projects these
vectors onto a fixed subset.

## Counting geometric sums, including cancellation

The resulting list of shapes consists of \(M\) singletons,
all \(\binom M2\) pairs and all progressions of length
\(\ell\ge3\) within a word. The latter number is at most
\(5n^2/(2(\ell-1))\) by integrating the decreasing
function \((n-(\ell-1)d)_+\) over positive steps.
Since \(\log n<14\), summing yields bounds for the
number and the sum of lengths of the shapes,
\[
              C<48n^2,\qquad H_1=\sum_g \ell_g<3n^3 .
\]

Fix a multiset of \(r\) shapes, allowing unused pieces
with zero amplitude. A coordinate value is a polynomial
in amplitude–ratio pairs \((x_j,z_j)\), each contribution
of the form \(x_j z_j^t,\ 0\le t<\ell_j\). For each
realizable active support \(U\) of size \(D=5a\) on
the retained sites, multiply its \(D\) coordinate
polynomials. These products are linearly independent.
Evaluating at a parameter choice for one support gives
a nonzero value on its own product and zero on every
other one of the same size. This uses only the nonzero
pattern, so even freely chosen nonzero target weights
cannot improve the following count.

For amplitude exponents \(e_1+\cdots+e_r=D\), the
corresponding ratio exponents have at most
\(\prod_j(1+(\ell_j-1)e_j)\le\prod_j\ell_j(1+e_j)\)
choices. The sum of \(\prod_j(1+e_j)\) is
\([t^D]\, (1-t)^{-2r}=\binom{D+2r-1}{2r-1}\).
Summing over shape multisets, let \(h_r\) be their
total product-of-lengths weight. Removing one occurrence
with multiplicity gives
\[
     rh_r=\sum_{|m|=r-1}\Big(\prod_g\ell_g^{m_g}\Big)
                          \sum_g(m_g+1)\ell_g
          \le (H_1+(r-1)n)h_{r-1}.
\]
Thus \(h_r\le(e(H_1+rn)/r)^r\). The resulting number
of possible supports at \(r=42000\) is bounded by
\[
       \left(\frac{e(H_1+rn)}r\right)^r
                 \binom{D+2r}{2r}<2^{2372197}.
\]

For slot-aligned weights normalize coordinate \(i\)
by \(\alpha^{-i}\). On fixed shapes the possible
vectors lie in a space of dimension at most \(r\).
Projection onto at most \(r\) independent coordinates
is injective there, so at most \(2^r\) binary gates
occur. For ordinary unions each multiset gives just
one support. At \(r=75000\) both counts are at most
\[
           2^r\binom{C+r-1}r
          \le\left(\frac{2e(C+r)}r\right)^r<2^{2387480}.
\]
Dividing by \(\mathcal N\) costs less than \(2^{-4800}\)
for each tested family. The two counts cover all
adaptively chosen shapes and coefficients. Combining
them with the ten-line singular event, five concentration
checks, 30-layer tail, signed collisions and short orders
gives the stated failure bound.

## Charges and comparison

At each slot the exact first survivor has the uniform
survivor law and the columns are pairwise independent
because the original slot pairs are independent in each
fresh layer. The [full composite and edge debit](quadratic_line_radius_strip_repair.md)
for the exact chosen words is at most
\(M(.0004/2^{23}+2^{-45})/s\). On the first backup
we granted every struck site as a free coordinate in
the lower bound. Actually including its theta value
with any weight can only matter at a struck **composite
mark**, charged at most \(M\cdot.0004/2^{23}=.00025\)
per whole ignored layer. Charging that event on all 30
layers would cost .0075. The lower bound grants this
freedom even if the associated charge would be too high.
The unconstrained sites outside the proof's subset are
also a relaxation of the representation problem.

Sampling all 30 layers would use 300 independent
82,292,888-bit blocks, 3,085,983,300 bytes, with failure
below \(300\cdot2^{-128}\) on rejecting incomplete
intervals before reduction. Stream the layers and
stop when all slots are filled. The expected number
of individual attempts under per-slot stopping is
\(M/s\), before any extra whole-layer work. The sieve
can mark the two roots per prime by solving for the
slot modulo \(p\), including constant strides. All
sieve generation, layer selection and word assembly
must fit the [existing budget](quadratic_line_radius_strip_direct.md).

Use 75 days for setup, sampling, retries, decoding
and validation, 1 ms per raw position and two full
paths of 25.722–38.582 days for the quarter-power
proof and independent replay. Charging only the first
two whole layers or all 30 gives these optimistic
average seconds per piece. Each column grants the
entire remaining budget, including shared coefficient
work. The endpoints use free and square-cost doubling.

| Nominal layers | Arbitrary geometric | Slot-aligned |
| ---: | ---: | ---: |
| 2 | 437.57–490.48 | 245.04–274.67 |
| 30 | 434.08–486.99 | 243.09–272.72 |

For independent whole layers the set of raw prime
hits includes every priority-selected prime. The
existing three-word plan uses 7,340,032 raw taps and
allows 6,127,209–6,867,990 seconds per answer. A
priority mask requires many more such geometric pieces.
The time required by direct arithmetic for an individual
coefficient remains unknown.

## Tiny replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_backup_mask.py
~~~

The [replay](quadratic_line_radius_strip_backup_mask.py)
used .27 user and .01 system seconds, .33 wall seconds
and 26,034,176 bytes RSS on the M4. All 19,600 singleton
trials and 344 conditional distributions agreed. Of
41,070 short pieces on the miniature fold, 352 tested
the full intersection rule and 452 had mixed signs.
The field check used 253 shape pairs, 18,940 evaluations
and 929 fixed-size bounds, with 168 complete nontrivial
cancellations. At prime five the primary start zero
and stride one strike only index one among four, while
the constant zero backup survives everywhere. Set both
lines at seven to constant zero. The gate then requires
the pattern \(0100\), impossible with a single unbroken
whole geometric word, including a zero ratio.
