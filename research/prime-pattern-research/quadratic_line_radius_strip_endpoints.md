# Endpoint cost of periodic intervals on the central cut

## Protocol · 2026-12-18

Use the [seven-group line](quadratic_line_radius_strip_single.md)
and the [Gaussian section](quadratic_line_radius_strip_crosses.md).
Predict that after granting every zero certified by 3 and 11,
the minimum cost of representing any subset of \(M\) distinct
requested taps is still \(M\) intervals including singleton
repairs, except on a draw of probability below \(2^{-100}\).
Allow arbitrary overlaps, binary cancellation, both axis directions
and congruence masks with a bounded common period. Reject this
route to compression if the lower bound matches the singleton
control. Look for a counterexample using mixed differences.

* At \(X=2^{17},2^{19}\) use \(L=1\), all positive odd arguments
  in range and the direct positive-square section. Check all
  zeros certified by 3 and 11. Compare each individual tap with
  its whole row and whole column restricted to its residue modulo
  33, recording the effect of omitting the endpoint corrections.
* At the first height take three disjoint local grids at step
  3 and at the second take two at step 33. Enumerate interval
  restrictions on their projections with every binary mask on
  the other axis, and flattened intervals with all choices of
  active grids. Test the endpoint cap and every target subset,
  including cancellations and singleton corrections.
* For geometry alone draw two length-2,048 progressions sharing a
  stride at each of two new odd heights, 113 and 173. Use wheel
  7, the first period above the radius coprime to \(2048!\),
  seed 3311089 and common step \(\operatorname{lcm}(1,\ldots,16,121)\).
  Check margins and nearest gaps on both axes. Use one low-priority
  local thread. No production-size arithmetic or new prime labels.

## Model for exact interval queries

Put \(X=2^{166096417}, A=X-1, R=2^{83048207}, J=R^2-1\).
For a slot \(y\) the wheel \(L\) gives
\[
 T=((Ly)^2-1)/8=Rh+l,\qquad 0\le h,l<R,\qquad
 N(h,l)=A^2-X(1+8(Rh+l)).
\]
Clip \(T>J\). On the square every label is positive, down to
\(5X+1\). Using \(J-T\) in the section reflects both coordinates
and gives the same bounds. The entry is the parity of the positive
odd solutions to \(x^2+16z^2=N(h,l)\).

Treat a requested mask as exact up to arbitrary changes on
entries certified zero by odd valuation at any specified primes
\(p=3\bmod4\) through \(2^{20}\). This includes the two-prime
method at 3 and 11. All diagonal labels are units at these
primes. Indeed two is a nonsquare at \(p=3\bmod8\), \(X\) is
an odd power of two and \(A\) is a unit. At \(p=7\bmod8\)
the wheel contains \(p\). The [wheel census](quadratic_line_proth_density.md)
checked that no prime through that limit divides \(A\).
This is a bound for masks exploiting the specified zeros.
Other identities between Gaussian coefficients may give different
linear functionals with the same value.

Allow binary sums of any of the following terms, in any mixture.

* An interval on \(h\) multiplied by an arbitrary binary function
  of \(l\) and \(h\bmod d\), or its transpose. This includes
  arbitrary restriction to selected opposite coordinates, a
  single row or column, and residue tests on the norm.
* An interval on the flattened address \(Rh+l\) multiplied by
  a binary function of \(h,l\) modulo \(d\).
* A single-entry correction.

Take a common multiple \(D\) of all the periods and witness primes,
with \(D\le K=2^{82290000}\). It suffices that such a multiple
exist. In particular the following fit simultaneously, all
moduli \(d\le2^{25}\) and all squares \(p^2\) for primes
\(p\le2^{20}\). The square allowance uses the smaller wheel
cutoff. For each power
\(p^e\in(2^{j-1},2^j]\), the valuation of
\(\binom{2^j}{2^{j-1}}\) at \(p\) receives one from that power in
the factorial formula. Thus
\(\operatorname{lcm}(1,\ldots,2^m)\) divides the product of those
binomials for \(1\le j\le m\), of bit logarithm below \(2^{m+1}\).
Use the product of the \(m=25\) bound and the square of the
\(m=20\) bound, for a bit logarithm below 71,303,168.
The common multiple is a proof device, with no need to build it.

## Simultaneous margin and separation

Draw all the [scheduled slots](quadratic_line_radius_strip_single.md)
in advance. Each signed odd \(y\in[-Q,Q)\) is uniform and every
pair is independent. The two independent starts in the first
group preserve the pair law across its two progressions, even
conditional on the shared stride for such a cross pair.
Use the [period bounds](quadratic_line_radius_strip.md)
\[
 2^{82292758}<Y<Q<2^{82292760},\quad
 Q-Y<2^{8388629},\quad L\ge 2^{755449}.
\]
The chance of clipping any particular slot is at most
\((Q-Y+2)/Q\).

For either projection, bound the mass of **any** interval of
\(n\le4K+1\) integers, retaining the original denominator \(Q\).

* Equal low parts give \(8R\mid(y-y')(y+y')\), since \(L\)
  is odd. Unless \(y=\pm y'\), one even factor has valuation
  one, forcing the other to be divisible by \(4R>2Q\). Thus
  the mass is at most \(2n/Q<2^{-2754}\).
* A high interval confines \((Ly)^2\) to a real interval of
  length \(8Rn\). Taking square roots bounds the length on
  \(|y|\) by \(\sqrt{8Rn}/L\). Counting odds of both signs gives
  mass at most \((\sqrt{8Rn}/L+2)/Q<2^{-379100}\).

Use these estimates at the two edges of each projection and,
conditional on one slot of each pair, within distance \(2K\)
of its coordinate. The pair law suffices. Fewer than \(2^{23}\)
slots give fewer than \(2^{47}\) events including clipping.
Except with probability below **\(2^{-2700}\)** on the ideal
draws, every slot is in range with both margins at least \(K\)
and every projected pair is separated by more than \(2K\)
on both axes. This holds at once for all choices of \(D\) above
and all subsets, including adaptive descents. Random-bit rejection
in the line plan is accounted for separately.

## Four mixed differences per requested tap

On the separation event retain any \(M\) taps after binary
cancellation. Around each retained center inspect the nine cells
\[
             (h_i+uD,l_i+vD),\qquad u,v\in\{-1,0,1\}.
\]
All share the center's norm modulo the witness primes, so **none**
is a free cell under the allowed zeros. Their required mask is a
single one at the center. On each grid form the four XORs of
adjacent \(2\times2\) squares. These are linear tests and the
target has weight \(4M\) across all grids.

For a term restricted to an \(h\) interval the other factor is a
fixed three-component vector on each grid, identical across its
three rows. An interval endpoint can change the row multiplier
between consecutive sampled rows on at most one grid, by the
disjoint high projections. Such a change affects at most two
of the four tests. The transpose uses disjoint low projections.
In the flattened order all nine cells of a grid precede all
nine cells of the next grid in high order. A prefix endpoint
can split at most one sampled row, producing at most one horizontal
difference there and hence at most two mixed differences.
The residue factor is constant on a grid. The XOR of two prefixes
gives the interval. Full-domain periodic terms have zero mixed
differences, so cyclic intervals obey the same cap.

Let \(E\) be the total number of interval endpoints, counting
an interior prefix or suffix boundary once, and \(C\) the number
of individual repairs. Any repair affects at most one grid with
at most four tests. Subadditivity of binary weight gives
\[
                  4M\le 2E+4C.
\]
Consequently **intervals plus repairs cost at least \(M\)**.
Singleton intervals attain this minimum. Repeated full taps
cancel first, and cancellation between arbitrary weighted
intervals cannot improve the inequality. For several outputs
sharing interval queries, count the union of their required
mixed-test supports. Every such test must occur in some input
query, so the same bound uses the number of distinct taps
appearing in at least one output.

This counts interval queries or endpoints in the indicated
representation. It does not bound the operations needed to
compute a weighted sum by a different theta identity. In particular
a sparse rectangle using arbitrary subsets on **both** axes, as in
the [crossed-entry construction](quadratic_line_radius_strip_crosses.md),
need not be an interval term.

## Exact controls and cost

The [replay](quadratic_line_radius_strip_endpoints.py) tested
52,476 interval masks, 45 individual repairs and every one of
12 target subsets across the two local examples. Each projected
interval was paired with all binary weights on the other projection.
Flattened intervals used every subset of active grids. The test
also checked exactly which projected target images could be
formed with up to two terms allowing XOR. All caps held.

| Height | Positive taps | Certified zeros in section | Changed by whole row | Changed by whole column |
| ---: | ---: | ---: | ---: | ---: |
| 17 | 181 | 4,694 | 75 | 71 |
| 19 | 362 | 18,776 | 158 | 167 |

Every listed zero passed a direct positive-square count. The
last two columns compare the individual marker to the whole
row or column restricted to the tap's residue modulo 33.
The whole-residue substitution can change the actual parity.
These are exact censuses at small heights.

With \(D=7,927,920\) both separate 4,096-slot checks passed.
The minimum over both axis margins was 197,084,346 at height
113 and 103,781,233,154,226,393 at height 173. Minimum gaps
were 1,240,863,255 and 651,269,938,478,456,779 respectively.
The production error estimate comes from the proof above.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_endpoints.py
~~~

The M4 used .23 user and .04 system seconds, .36 wall seconds
and 69,304,320 bytes peak RSS. There is no model fitting,
inference, GPU use or new prime-density measurement. For the
first question the bound costs 4,194,304 intervals or repairs
even granting free congruence selection. Across the seven initial
questions it costs 8,323,072 if all are requested. Retire periodic
interval compression in this model. The line still needs
799,158–895,782 seconds or less per answer with preparation,
slot charges, deterministic proof and independent replay included
in the annual budget, conditional on the original density assumption.
