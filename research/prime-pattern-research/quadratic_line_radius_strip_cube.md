# A screened word as a product of twenty binomials

## Protocol · 2026-12-18

On the [same sieve and core](quadratic_line_radius_strip_repair.md)
test five independent words of \(n=2^{20}\) positions.
Keep the fixed norm-one field, tags, priority decoder,
one lower density hypothesis, proof and replay prices.
Choose an affine Boolean cube of \(m=2^k\) vertices
at each split prime in the period. Resample it locally
until every vertex avoids both roots. Reuse those
digits every \(m\) indices. Supply a uniform affine
progression modulo the cofactor across the whole width.
Require a single product of twenty translated binomials
per word, including wraps, with no correction terms.

* Predict that \(k=10\) clears half odds, charging
  the actual marginal tilt, coincident vertices, distinct
  vertex correlations, edge and composite marks and
  a cap of six attempts per prime. Compare \(k=7\)
  through \(12\) and four calls. Check a grid of 512
  closed density intervals. Report the lowest passing
  width in this grid, word costs and preparation.
* At primes 7, 11, 13 for \(k=2\) and 7, 11 for
  \(k=3\) enumerate every local draw with forbidden
  roots \(1,-1\). Compare direct rejection to a
  split subset-sum check. Test all vertex triples
  for independence, marginal nonuniformity and the
  pair minorization wherever the bound is positive.
  Add \(q=17,k=3\) for a nonvacuous large cube.
* Use \(X=2^a,L=1\) for \(a=7,9,11,13\), the primes
  7 and 17 excluding divisors of \(X-1\), and a
  cofactor coprime to the period primes and all
  nonzero index differences. Use \(k=2\), eight
  positions, all small cofactor starts and strides,
  and an exhaustive prefix of 32 clean local choices
  per prime paired by rank. Test the actual cyclic
  mask and signed marks against direct point counts,
  including zero shifts and repeated coordinates.
  Require a witness against using one geometric
  progression with a fixed stride for this mask.
  Use one low-priority thread, no target powers or
  new fitted data.

## What backups can supply

A prime-researcher found the following obstruction.
Write \(x\) for the unsieved signed prime marginal,
\(z=nx\), \(r=1-z\), and \(s\) for survival of the
additional split sieve. Each independent base array
misses every prime with probability \(r_j\ge r\) by
a union bound. Six independent raw arrays therefore
supply a prime with probability at most \(1-r^6\).
This is below .498816 at the low endpoint of the
[prime model](quadratic_line_radius_strip_direct.md).

Suppose instead five bases share even an unlimited
ordered stack of independent backup progressions. At
each position every struck base uses the same first
surviving backup there. All layers use \(Q=PH\), so
the prime chance at this first survivor is exactly
\(x/s\), independently of the base arrays. Put
\(R=\prod_{j=1}^5 r_j\). At a fixed slot the chance
of no base prime anywhere and some base strike here
is at most \(R-\prod_j(r_j-1+s)\), by independence
of the bases. Count any base success, then use the
union bound on this second event times \(x/s\) over
the \(n\) positions. This upper bound decreases in
each \(r_j\) when \(z<s\). At the low endpoint it is
at most
\[
        1-r^5+(z/s)\{r^5-(s-z)^5\}<.499364 .
\]
For rounding use \(x\le p+2^{-90}\). The bound
increases with \(z\) on this interval, as is also
seen by writing it as \(1-(1-z/s)r^5-(z/s)(s-z)^5\).
A finite stack with failed slots forfeited is covered.
Counting off-priority hits or varying the backup order
across bases changes the test.

## Keeping the mask short by drawing whole cubes

Use the [aligned period](quadratic_line_radius_strip_repair.md)
\(Q=PH\) with \(P\) the split primes in
\((n,2^{26}]\) multiplied together, \((P,H)=1\)
and \(Q=1\) modulo every prime through \(n\).
The underlying true-prime event for \(j\) uses the
signed representative \(y=1+2j\bmod 2Q\) in
\([-Q,Q)\), \(|y|<Y_c\), and primality of
\(N_y=(X-1)^2-XL^2 y^2\). The marker \(c(j)\)
is the binary coefficient of \(\Delta^9\) at this
label when positive, zero outside. The original
core contains more than \(2^{82292756}\) distinct
positive surviving labels of the required length.
Retain the lower-density assumption .87 per
\(2^{23}\) positive odd core arguments and the
same upper sieve.

For each prime \(q\mid P\) choose independent
uniform coefficients in \(\mathbb F_q\) and put
\[
       X_v=a_q+\sum_{d=0}^{k-1} b_{qd} v_d,\qquad
       v\in\{0,1\}^k .
\]
Accept the draw locally only when **all** its values
avoid the two forbidden residues. Use fresh randomness
for every attempt, prime and word. Slot \(i\) uses
the vertex specified by its low \(k\) bits. Modulo
\(H\) use independent uniform \(a_H,b_H\) and
\(a_H+i b_H\) across the whole word. Thus any two
different positions have independent uniform cofactor
digits even when they share a vertex. Every sampled
candidate survives. Zero strides and repeated labels
remain in the law. Every surviving residue is in
the support, since each of its local digits can
occur on a constant clean cube. Two signed labels can coincide up
to sign only if their cofactor digits match or sum
to \(-1\), costing at most \(2/H\) per pair.

Form a common start \(a\) by CRT. Let \(B_d\) have
residue \(2^d b_H\bmod H\) and residue \(b_{qd}\)
at \(q\) for \(d<k\), zero at \(q\) for \(d\ge k\).
With \(C(Z)=\sum_{j\bmod Q} c(j) Z^j\), powers
reduced modulo \(Z^Q-1\), the requested field word is
\[
 [Z^a] C(Z)\prod_{d=0}^{19}
                (1+\alpha^{2^d}Z^{-B_d}) .
\]
Expansion gives the correct weight \(\alpha^i\)
even if several terms have the same address. Here
\(\alpha\) has order \(641\cdot6700417\) in the
[fixed field](quadratic_line_radius_strip_direct.md).
Only the last \(20-k\) directions are forced to
double. Expanding the first \(k\) factors makes
\(m\) ordinary progressions of length \(n/m\),
all at one common step \(B_k\) and ratio \(\alpha^m\).
The independent repairs had a different distribution
and an [incidence obstruction](quadratic_line_radius_strip_pieces.md)
to short progressions. The cube changes that distribution.

## Marginal distortion

For a fixed prime write \(t=2/q,\ a_0=1-t\), and
let \(A\) be acceptance of that local cube. Every
three distinct vertices are affinely independent.
Reflect bits so one vertex becomes zero. Two distinct
nonzero binary vectors cannot be proportional over
an odd field. Consequently their three values are
independent uniform before conditioning. Bit flips
also show the accepted marginal is the same at
every vertex.

Given an allowed target value \(x\), let
\(g(x)=\Pr(A\mid X_v=x)\), and let \(\bar g\) be
its mean on the allowed alphabet. The other
vertices are individually and pairwise uniform
given this target. By the first two inclusion-exclusion
bounds,
\[
   l=1-(m-1)t,\quad d=\binom{m-1}2 t^2,\quad b=l+d,
   \qquad l\le g(x)\le b.
\]
The unconditional third-order bound gives
\[
 a_0\bar g=\Pr(A)\ge 1-mt+\binom m2t^2-\binom m3t^3
                =a_0 b-\binom{m-1}3t^3 .
\]
Thus \(0\le b-\bar g\le e=\binom{m-1}3t^3/a_0\).
The likelihood ratio relative to a uniform survivor
is \(g/\bar g\). It is at most \(1+e/l\), and its
variance is at most \(de/l^2\), since
\(\mathrm{Var}(g)\le(b-\bar g)(\bar g-l)\).

Use \(\sum_{q\mid P}1/q<.1325\) from the survival
product and \(q>n\). Set
\[
 l_*=1-2(m-1)/n,\quad D=4\binom{m-1}2,\quad
 E=8\binom{m-1}3/(1-2/n),\quad
 V=\frac{.1325DE}{n^4 l_*^2},\qquad
 Z_*=\frac{.1325 E}{n^2 l_*}.
\]
The sum of local variances is at most \(V\) and
the sum of the local excess upper bounds is at
most \(Z_*\). Independence across primes and
\(\prod(1+x_j)\le1/(1-\sum x_j)\) for nonnegative
terms of sum below one give total likelihood
variance at most \(V/(1-V)\) and pointwise upper
ratio \(1/(1-Z_*)\). The latter prices rare errors.

Let \(f\) be the fraction of cofactor digits giving
a core prime at fixed allowed residues. The [conditional
sieve](quadratic_line_radius_strip_repair.md) gives
\(0\le f\le U=2.75\cdot10^{-6}\). Under the uniform
survivor law its mean is \(x_0\in[p/s,u/s]\).
Cauchy–Schwarz and \(\mathrm{Var}(f)\le x_0(U-x_0)\)
give the actual mean \(\rho\) under the cube law
\[
   |\rho/x_0-1|\le
        \sqrt{\frac{V}{1-V}(Us_+/p-1)}.
\]
Use \(s_-=.76936610783466391126\) and
\(s_+=.76936610783466391131\). This accounts for
bias before applying any moment bound.

## Pairs and the complete word

For two different vertices and any two allowed
values the conditional acceptance probability
is at least \(1-(m-2)t\) by three-wise independence
and a union bound. The joint law divided by the
product of the **actual** accepted marginals is
therefore at least
\[
 \frac{a_0\bar g[1-(m-2)t]}{b^2}
 \ \ge\ (1-e/b)(1-d/b)
 \ \ge\ 1-\xi,\qquad
 \xi=\frac{D+E/n}{n^2 l_*},
\]
using \(a_0[1-(m-2)t]\ge l\). For these production
widths \(0<\xi<1\). Subtract \(1-\xi\) times the
product law. The remainder divided by \(\xi\)
is a probability coupling of the same marginals,
so the conditional mean operator on centered
functions has norm at most \(\xi\). Tensor products
preserve this bound on the centered subspace.
Indeed decompose by sets of nonconstant coordinates.
Each nonempty set contributes a norm bounded by
the product of its local norms and the images
belong to orthogonal subspaces.

A distinct-vertex pair of true flags thus has
expectation at most \(\rho^2+\xi\rho(U-\rho)\).
If the two slots use the same vertex the bound
becomes \(U\rho\). For \(K\) prime flags in a word,
put
\[
 w=\frac{n/m-1}{n-1},\quad c=w+(1-w)\xi,\qquad
 D_2(\rho)=\binom n2\rho[\rho+c(U-\rho)] .
\]
Then \(\mathbb E\binom K2\le D_2\). No independence
of three flags after screening is used.

For each of 512 closed subintervals of the enlarged
mean bracket use the smaller endpoint of
\(h=n\rho-D_2\) by concavity and the larger endpoint
of \(d=D_2/3\). As in the [priority proof](quadratic_line_radius_strip_direct.md),
\(h\) is a lower bound on one or two true flags
and \(d\) is an upper bound on three or more. For
\(r\) words take \(h\sum_{j=0}^{r-1}(1-h-d)^j\).
All multipliers are nonnegative. Deduct
\(rn(.0004/2^{23}+2^{-45})/[s_-(1-Z_*)]\) and
sampler failure. Stop at the first nonzero word,
decode the fixed tags, reconstruct the first
identified label, check its core membership and
require the deterministic quarter-power proof
and independent replay. Credit only true supports
of size one or two at the chosen word.

| \(k\) | \(m\) | Relative mean error at most | Pair coefficient \(c\), rounded | Five-word floor |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 128 | .000000427 | .00781158 | .496919457154 |
| 8 | 256 | .000002455 | .00390542 | .499321688572 |
| 9 | 512 | .000014015 | .00195265 | .500517104261 |
| 10 | 1,024 | .000079705 | .00097751 | .501093352674 |
| 11 | 2,048 | .000452758 | .00049498 | .501263352096 |
| 12 | 4,096 | .002574099 | .00027399 | .500678705587 |

Four words at \(k=10\) give only .427610488333.
The smallest passing cube tested is \(m=512\).
Its five words have just 2,560 common-step
progressions when expanded by low vertices, or
100 binomials when kept factored. The step can
differ between words. Smaller certified floors
describe the limitations of these bounds.

### Independent lower check

A prime-researcher checked \(k=9,10\) with exact
fractions, a separate three-interval calculation
and no project imports. Round \(l_*\) down to
\(L'=1-2m/n\), use \(V\le(8/3)m^5(.1325)/(n^4L'^3)\),
\(Z_*\le(4/3)m^3(.1325)/(n^2 L'^2)\) and
\(\xi\le(2m^2/n^2+4m^3/(3n^3L'))/L'\).
Use relative tilts .000015 and .000082, respectively,
\(c\le .00196,.00098\) and noise factor 1.00018.
With \(z=n\rho\), replace \(D_2\) by
\(B=(z^2+2.884 c z)/2\) at the upper value of \(c\).
On \(z\le.18\) the recurrence increases by induction.
Its suffix is at most \(4z\le.72\), the derivative
of \(z-B\) is at least .817 and that of \(B/3\) at
most .062. Use the left endpoint there. On
\([.18,.3],[.3,.6],[.6,1.2]\) take separate endpoint
bounds for the two terms. Including a .000325196
debit, both widths pass, with floors above .50054
and .50115 respectively. The independent replay
used .03 CPU seconds, .04 wall seconds and 15,613,952
bytes peak RSS.

## Preparation and acquisition

For each local draw take a block of
\(\lceil26(k+1)/8\rceil+16\) random bytes.
Reject the final incomplete multiple of \(q^{k+1}\);
reduce and unpack to \(k+1\) base-\(q\) digits.
A local attempt fails with probability at most
\(2^{-128}+2m/n\). Give each array-prime combination
six attempts. Use \(\lceil(34650774+128)/8\rceil\)
bytes in one rejection block per cofactor parameter
because \(H<2^{34650774}\). Abort on exhaustion.
The union bound over the attempted arrays is
\(r\cdot1937662(2^{-128}+2m/n)^6+2^{-100}\).
Couple to unrestricted sampling before subtracting
it. Local rejections and all other failures are paid
even if an earlier answer would succeed.

At \(k=10\) the five words require under 9,707,270
expected local attempts and 548,091,645 expected
random bytes, cap 3,066,066,350 bytes. For 512
vertices the corresponding figures are 9,697,781,
518,504,874 and 2,891,676,770. All can be streamed.
For a 1,024-vertex cube generate the 32 partial sums
of the first five directions including the intercept
and the 32 sums of the other five. Check the two
complements of each second sum against the first
table. This requires fewer than 621,265,249 expected
table lookups across all five words, plus building
the tables, reduction, root preparation and CRT.
The same split at 512 vertices uses 32 first sums
and 16 second sums. A flat table for eleven 32-bit
coordinates per prime occupies 85,257,128 bytes.
At \(k=10\) the start, ten low shifts and first high
shift take up to 123,439,140 bytes per word packed
at the full period width. Generate later shifts
by doubling. These sizes exclude the product tree,
wide arithmetic scratch space and the theta computation.

Each plan visits 5,242,880 positions if expanded.
Use the 75-day allowance for sampling, setup, retries,
validation and decoding, 1 ms per slot and the two
25.722–38.582 day projected T4 paths for proof and
independent verification. The remaining 3,676,744
to 4,121,213 seconds per word give 3.506–3.930
seconds per expanded slot. The coefficients have no
demonstrated acquisition time within these limits.
The word construction changes the cost of describing
the samples. It establishes no measured acceleration
of the arithmetic or new lower bound on prime density.

## Replay

The [control](quadratic_line_radius_strip_cube.py) accepted
36,708 of 104,434 local draws. All 180 triple checks and
1,129 nonvacuous pair entries passed. The accepted
marginal was nonuniform in all six cases. The signed
test took the least cofactor at least eleven exceeding
the radius ratio and coprime to the two periods and
all nonzero index differences. It compared 170 positive
labels to deterministic primality and point counts.
All 15,488 words agreed, with 1,408 repeated-position
cases and 3,881 singleton and pair decodes. Replacing
all shifts by a geometric progression using only the
first changed 4,061 answers. The M4 run used 1.63 CPU
seconds, 1.70 wall seconds and 60,112,896 bytes peak RSS.

The independent implementation at \(X=2^{13},L=1\)
used \(q=7,17\), \(H=11\), width eight, \(k=2\),
Python seed 90521 and 80 local draws with all eleven
cofactor translates and step equal to row modulo eleven.
It scanned odd first coordinates for a complementary
odd square, producing a tape with 14 marks. Multiplying
this whole sparse cyclic tape by the three binomials
with separate carryless arithmetic agreed on all 880
words. Of these, 120 were occupied and 88 had repeated
sites. Using the wrong stride changed 157 answers.
The independent run used .10 CPU seconds, .13 wall
seconds and 16,302,080 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_cube.py
~~~
