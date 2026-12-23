# Extending the projected square filter past the candidate wheel

## Protocol before the replay · December 21, 2026

Keep the [real cone projections](gfn_theta_line_circle_unit.md)
with \(N=x^2-2y^2,\ 0<2y<x,\ u=ax-cy\) and
\(\Delta=2a^2-c^2\) for reduced fractions
\(0\le c\le a\le B\). An exact hit requires
\(2u^2-\Delta N\) to be square. Try to impose this
at more primes than those in the candidate wheel.
These are tests of representations. No rank is
removed on account of an auxiliary prime dividing N.

For \(P=\prod_{5\le p\le2^{25}}p\) take Q to be
the next 291,000 consecutive primes multiplied
together. Predict that all lie below 39,000,000,
to be checked by an integer quotient prime count.
Write \(M=PQ\) and \(B=2^{54580611}\).
Test an expected work bound below \(2^{109161260}\)
indexed operations up to polynomial bit costs.
Compare to the same real scan through P and the
shared affine scan, charging every preparation,
empty query, emitted projection, sign, rejected
trial, transfer and accepted record. Compare storage
separately. Disallow any extrapolation to elapsed
time for an exponential table.

Two obstacles are the dependence of N on the
auxiliary residues and \(M>B\), which would put a
dense table of all pairs over budget. First condition
on w modulo Q and bound every shifted phase using
a second derivative estimate with frequency cutoff
\(2^{54000000}\). Include primes dividing N or
the direction discriminant. Average the extra
singular factors over w and directions before
pricing the tests. Second, stream directions by
their discriminant modulo P only. Generate just
the admissible pairs of target and projection on
the auxiliary side. Charge the work to the count
of all possible pairs across all rows. Test whether
building the projected lists separately per rank
is necessary.

Use complete small prime grids including singular
target, zero discriminant, composite and prime powers.
Match a direct square filter against each generated
list. Exhaust full reduced direction sets, test both
wraps of interval queries and count all emissions.
Verify recovery on the same signed norm supports
by direct enumeration, taking a new wheel and width
as transfer. Include a control pretending N is fixed
to one on the auxiliary side, omitting the singular
terms and replacing the sparse table by a dense
scan. Reject the method for one mismatch. Target
one CPU second on a low-priority M4 thread. No
target integers, fitted rates, GPU or cloud.

### Memory refinement before the first replay

Move some of Q into the streamed part G. Use the
longest prime prefix of M with \(G\le B\). At a
fixed residue \(t=\Delta N\bmod G\), build chunks
of at most \(2^{54566300}\) compatible pairs
\((\Delta N\bmod(M/G),u\bmod M)\). Each chunk
repeats its direction traversal. Price this by the
mixed product of the row length and the number of
compatible direction residues, including the case
\(p\mid N\) with all or no directions. Try to keep
the same total bound, allowing chunks to split one
successor list at any place. Test every small target
and output against a flat scan and assert both exact
sum and mixed local product for the repeat charge.
Force a direction to repeat across chunks, include
a leading and final partial cycle and test a chunk
that contains no value for the queried discriminant.
Use a deliberately small capacity in each finite
experiment.

## A larger filter without changing the candidates

Use the [same progression and deterministic proof](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Let \(Y=2^{25}, P=\prod_{5\le p\le Y}p\) over primes,
\(s=112000000,\ X=2^{166096418},\ n=2^{23}\). At
\(w=w_0+6j,\ 0\le j<W,\ W>2^{171700000}\),
\[
 k_i=1+3i,\quad N_i=1+2^s P w k_i,\quad
        2^{332192808}<N_i<2^{332192835}.
\]
All \(nW\) inputs are distinct, nonsquare and have
every prime factor above Y. Use zero prior exclusions.
At each rank take the complete signed real norm sum
on \(x^2-2y^2=N_i,\ 0<2y<x\). The sign is
\(\chi_4(x)(-1)^{y/2}\). The [Farey assignment](gfn_theta_line_circle_unit.md#a-shared-list-of-short-projections)
gives exactly one direction per hit. With
\[
 B=2^{54580611},\qquad 0\le c\le a\le B,\qquad
 a>0,\qquad (a,c)=1,\qquad \Delta=2a^2-c^2,
\]
put \(u=ax-cy,\ v=2ay-cx\). Use both signs
of v and test the exact inverse, original equation,
cone and mediant boundaries at each successful square.
The necessary tests in this order are
\[
 L\le u\le L+w_a,\quad L=\sqrt{\Delta N_i/2},\quad
 w_a=X/(aB^2),\qquad 2u^2-\Delta N_i=v^2.
\]
The additional filter requires the last right side
to be a square, possibly zero, at every prime in M.

The [integer quotient count](gfn_aligned_supply.py)
gives \(\pi(Y)=2063689,\ \pi(39000000)=2376402\).
For the product Q of the first 291,000 primes above Y
we have \(2^{7275000}<Q<2^{7347750}\), since
\(39000000^4<2^{101}\). Thus for \(M=PQ\) the
[old wheel bounds](gfn_theta_line_circle_unit.md#a-shared-list-of-short-projections)
give
\[
  2^{55677916}<M<2^{55750669},\qquad
  K=\omega(M)=2354687 .
\]
The coefficients \(k_i<Y\) are units modulo Q.
An auxiliary prime can divide the **candidate**
itself. The method still recovers every point on
every such rank, including nonprimitive points.

## Sparse preparation and bounded chunks

Let G be the longest initial prime product in M
with \(G\le B\), and \(R=M/G\). Then \(P\mid G\)
and \(G>B/2^{26}\). For each \(0\le t<G\) stream
the compatible pairs
\[
   (z,u)\in[0,R)\times[0,M),\qquad
   2u^2-t\text{ square modulo }G,\quad
   2u^2-z\text{ square modulo }R .
\]
For primes of G use all locally permitted u.
For each \(p\mid R\) choose any u and a **distinct
square residue** l modulo p, then \(z=2u^2-l\).
Join by CRT. This lists each admissible pair once.
Local sets can be tabulated in \(O(\sum p^2)\)
small items. A depth-first product uses polynomial
work per leaf, with empty factors detected before
traversing any product. Let \(L_t\) be the number
of pairs. By interchanging the roles of t and a
square residue at primes of G as well,
\[
 \sum_t L_t=\prod_{p\mid M}p(p+1)/2
           =M^2 2^{-K}\prod_{p\mid M}(1+1/p)
           <2^{109146664}.
\]
Here \(\prod_{p\mid P}(1+1/p)<19^3\) by the
[short Euler product bound](gfn_theta_line_circle_unit.md#averaging-the-projected-wheel),
and the extra factor is at most
\(\exp(291000/Y)<1.01\), so the total is below
\(2^{13}\). A dense table would visit
\(M^2>2^{111355832}\) pairs.

Break each t stream into arbitrary chunks of at
most \(C=2^{54566300}\) records. Sort each chunk
by z then u. While holding one chunk, for **each**
rank generate all \(a,c\bmod G\) satisfying
\[
             N_i(2a^2-c^2)=t\bmod G .
\]
Use the local conic lists when \(N_i\) is a unit.
At a prime dividing \(N_i\) return every pair for
\(t=0\bmod p\) and none otherwise. Thus each rank
at one t has a CRT product of direction groups.
Lift the two residues to the direction box, discard
out-of-order or nonprimitive pairs and look up
\(z=\Delta N_i\bmod R\) in the chunk. Skip an empty
z range before walking any periods. Otherwise
binary-search the two partial periods of u modulo
M and emit each full intervening period of the
listed residues. Charge a nonempty full period to
its returns. This works when a range straddles a
wrap, one chunk cuts through a list, or the same
direction occurs in several chunks. Every compatible
integer u has a unique t, z and record modulo M.
The tables are shared by all ranks.

The largest working list has C records. The
direction streams and local tables need polynomial
extra memory. A comparison sort, binary search,
CRT join, big-integer interval calculation or
square test has polynomial bit cost per indexed
item, including sorting's logarithmic factor.
This is an indexed-memory cost model. The
additional memory is prohibitive.

### Pricing the repeated directions

For one rank let \(D_t\) denote its number of
direction pairs modulo G at t, before lifting or
excluding nonprimitive pairs. There are \(G^2\)
pairs across the t groups. The total number of
times these residues are generated is at most
\[
         G^2+\frac1C\sum_t D_t L_t.
\]
Each generation and its box lifts need at most
a constant times \((B/G)^2\) items. In particular
there are at most \(4(B/G)^2\) lifted pairs per
generation. Failed lookups and empty products cost
at most one extra query per t or chunk per rank.

For a full cycle of w modulo Q use independence
of the **residues of that one start** at different
auxiliary primes. At \(p\mid P\) the local mixed
sum counts \((a,c,u)\) with \(2u^2-2a^2+c^2\)
square. It is at most \(p(p+1)^2/2\) by the
[fixed-a character sum](gfn_theta_line_circle_unit.md#independent-angular-average).
At \(p\mid G/P\), for \(\Delta\ne0\bmod p\),
\(\Delta N_i\) runs uniformly over the whole
field, so each u passes with probability
\((p+1)/(2p)\). At most \(2p\) pairs have
\(\Delta=0\bmod p\); use probability one there.
This gives at most \(p^3(1+3/p)/2\) in mean.
At primes in R the factor is exactly \(p(p+1)/2\).
The actual w progression gives every Q-class at
most \(1+Q/W\) times its uniform weight. Therefore
\[
 \mathbb E\sum_t D_t L_t
 \le (1+Q/W)\,GM^2 2^{-K}\,
       19^6\exp(3\cdot291000/Y)
 <GM^2 2^{-K+28}.
\]
This includes the case of an entire local direction
plane occurring at one t. After lifting, the mean
extra pairs per rank are bounded by
\[
    4B^2 M^2 2^{-K+28}/(G C)<2^{-204}B^2 .
\]
Bounding the largest row by a typical row would
miss the singular cases. Neither an assumption on
primality nor independence across ranks enters
this charge.

## The short intervals depend on the new residues

At fixed rank, direction and residue of w modulo Q
the admissible residues of u are fixed. Write
\(\rho\) for their proportion modulo M. The
conditional progression has step \(6Q\) and
length \(J>2^{164352249}\). Let f equal \(L/M\)
as a function of that progression index. We have
\[
       |f''|=9\sqrt{\Delta/2}\, k_i^2\,2^{2s}M/N_i^{3/2}.
\]
The maximum is at most twice the minimum \(\lambda\)
because the relative spread in N is below \(2^{-26}\).
The bit bounds above give
\[
       2^{-218700000}<\lambda<2^{-163900000}.
\]
In fact the coarse exponents from the checker
are \(-218611334.5\) and \(-163957878\).
Use the [monotone derivative and positive kernel proof](gfn_theta_line_circle_unit.md#counting-short-intervals-over-the-actual-starts)
with cutoff \(H_*=2^{54000000}\). For each
\(1\le l\le H_*\) the normalized exponential sum
has magnitude at most
\(64(\sqrt{l\lambda}+1/(J\sqrt{l\lambda}))\),
below \(2^{-54900000}\). Doubling the convolution
of an arc enlarged by \(1/H_*\) on both sides
with the positive Fejér kernel bounds its mass by
twice its length plus \(2^{-53900000}\).
This permits hits exactly on the closed endpoints.

Per allowed residue the conditional expected
return count is at most
\(2w_a/M+2^{-53900000}\), including full periods.
The error is smaller than \(w_a/M\), since
\(M2^{-53900000}<2^{1850669}\) whereas
\(w_a\ge2^{2354585}\). Thus the full conditional
mean is at most \(3 w_a\rho\). Keeping \(\rho\)
on the error is essential because the absolute
error summed over all M potential residues is
large at this cutoff.

### Averaging over the directions and auxiliary classes

At \(p\mid Q,\ p\nmid\Delta\), averaging over
w gives the exact local factor \((1+1/p)/2\).
For a singular discriminant use at most one.
Let \(\rho_P(a,c)\) count the original fraction
of permitted residues at P. Consequently
\[
 \mathbb E\rho\le (1+Q/W)2^{-\omega(Q)}
   \prod_{p\mid Q}(1+1/p)\,\rho_P(a,c)
   \sum_{d\mid(Q,\Delta)}1 .
\]
For a primitive direction and \(d\mid(Q,\Delta)\)
we have \((a,d)=1\). There are at most
\(2^{\omega(d)}\) classes of c modulo d. In each
class the c interval has at most \(a/d+1\) terms.
Over every P consecutive terms the c residues run
once through P. Padding to whole periods and using
the same fixed-a character bound gives
\[
 \sum_{a,c}\frac{\mathbb E\rho}{a}
 \le (1+Q/W)2^{-K}19^6\prod_{p\mid Q}(1+1/p)
  \left[B\prod_{p\mid Q}(1+2/p)
              +(1+\log B)P\,3^{\omega(Q)}\right]
 < B2^{-K+29}.
\]
The sum runs over the primitive direction triangle.
The padding term uses
\(\lceil(\lfloor a/d\rfloor+1)/P\rceil P
\le a/d+P\). Its logarithm is below
\(48402919+26+2\cdot291000<\log_2 B\).
The small factors from Q together are bounded by
\(\exp(3\cdot291000/Y)<1.027\). This argument
works even though M is larger than B.

Across n ranks the expected total of returned
integers, including failed square and ownership
tests, is bounded by
\[
               3nX\,2^{-K+29}/B < nB^2 2^{-60}.
\]
No truncation is required. Each exact point is
recovered once. The full scan can accumulate a
1 MiB parity bitmap and answer every rank mask
after a single pass.

## Work comparison

Count preparation records, generated direction
residues and box lifts, interval requests,
returned integers and the two possible signs.
The \(G\) initial groups and the at most
\(G+\sum L_t/C\) chunk headers per rank are
below \(B^2\) per rank. There are at most
\(G^2+2^{-204}B^2\) expected generated direction
residues, at most \((4+2^{-204})B^2\) lifts
and no more interval requests than lifts per
rank. Together with the projected lists and
returns this gives fewer than
\(32nB^2<2^{109161260}\) expected indexed items,
with polynomial work per item. The raw list and
chunk charges are separate from the smaller
probability of actually finding an exact site.

The [original rational-direction scan](gfn_theta_line_circle_unit.md#price-and-comparison)
at \(B_0=2^{54677610}\) visits at least
\(nB_0^2/10>2^{109355239}\) directions across
the same ranks. The expected item count therefore
falls by a factor above \(2^{193979}\), or
more than \(100(1-2^{-193979})\) percent.
The [shared affine comparator](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
has over \(2^{110730951}\) setups alone. These
are comparisons to the specified scans. Extending
the filter increases the memory allowance from
\(O(P)\) to \(O(2^{54566300})\) indexed records.
Even the new primitive direction count on one
rank exceeds \(2^{109161218}\). The related
[higher-degree method](prime_cube_quotient.md#a-second-polynomial-lifting-stage)
already has a smaller exponent on a different
design. No end-to-end search saving is credited.

## Verification and outcome

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_auxiliary.py
~~~

The [replay](gfn_theta_line_circle_auxiliary.py)
verified all 72 small local mixed sums. For two
singular N the unit-only estimate failed. The
three \((G,R)\) pairs were \((5,7),(5,77),(35,11)\)
at capacities 13, 223 and 511. The sparse
enumeration generated 55,860 records against
297,675 dense pairs. It matched direct scans of
all 3,535 reduced direction requests on 31 levels,
including \(41^2,41^3,7^4\) as additional arithmetic
controls and five levels nonunit at the filter.
All 34 true points from 341 trials matched exhaustive
real-norm enumeration. In 3,407 directions replacing
the target by one on the added side lost at least
one admissible residue. There were 23,002 repeated
direction-residue visits, 310 explicit wrap checks
and 1,888 empty lookups.

The first run required empty lookups on **every**
grid. Capacity 511 had none, while both smaller
capacities did. The corrected coverage assertion
requires the empty path to occur in the suite.
A separate audit reproduced the derivative and
memory margins and checked 29 mixed products,
including three singular targets, 1,697 groups
and 116 repeat charges at four other capacities.
The final parent run used .36 CPU / .40 wall
seconds. Including pilots 1.00 CPU / 1.08 elapsed
on one low-priority M4 thread, 23,183,360 bytes
peak. The separate chunk audit took .04 CPU /
.05 wall seconds. No production labels, training,
GPU or cloud runs.

Under the [same budget](gfn_theta_line_circle_half.md#cost-and-validation)
the reader would have 10,295,930.931 seconds
after 75 days of preparation and reserves and
7,390,834.534344016 modeled seconds each for one
deterministic proof and independent replay. No
feasible full-scale execution, 0% measured
saving and 1.0000×. The [matched model](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
remains 112,704.968230 / 113,828.111210 T4-years
for just over 50% at nominal / .99 density.

Next try generating only the occupied direction
ranges. In the streamed discriminant group the
lower edge is a square root of a quadratic form.
An interval lookup inside a range must charge
the cost of finding that range and the possible
dependence of its width and residue on direction.
A literal walk over the primitive fractions still
costs at least \(B^2/10\) per rank.
