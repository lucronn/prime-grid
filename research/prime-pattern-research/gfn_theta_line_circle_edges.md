# The exact triangular jumps on both axes

## Protocol before the tests · December 21, 2026

On the [25-bit progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts),
try taking the [signed triangular count](gfn_theta_line_circle_section.md#three-equal-signed-counts)
by inverting the k coordinate at fixed m. Clip to
\(0\le k<m\) before taking the two adjacent floor
values. Compare to inverting m at fixed k, with
the even argument restriction and the alternating
sign on m. Check both against literal triangular
enumeration and the independent signed Gaussian
count, including \(k=0\), the upper cone edge,
repeated prime powers and a larger transfer shift.

Test whether masking can cancel repeated endpoint
arguments before inversion. Predict fewer than
\(2^{54100000}\) pairs of equal unrounded arguments
across the panel in the fixed m scan, by the common
power of two. After adjacent differences, count
actual point occurrences and separately count
collisions in m or k anywhere in the panel. Predict
an expected number of collisions below
\(2^{-96000000}\) by completing a second real norm
for each even difference factor. Test both norm
identities on small actual collisions. Use the
short real character sum to estimate the expected
point count without a prime-density assumption.
Check the changing square-root cutoff and the exact
single congruence counts on complete small start
intervals. Require a mismatch for an omitted sign,
a wrong cone edge and omission of the restriction
on the divisor progression. Reject a formula on
one counterexample in scope.

Before evaluating the floor values, project each
odd wheel condition onto each individual axis.
Predict exactly \((p+1)/2\) accepted m residues
for every \(p\ge5\) in the wheel, independent of
splitting, and a varying coefficient for k. Count
and price the full CRT setup including empty rows,
all subsequent endpoint visits and the final
proof and independent replay. Compare both axes
on the same inputs and the shared affine traversal.
Test exact wheel projection and its failures when
changing the sign of a character on small primes.
For the physical constants use one odd-prime sieve
through \(2^{25}\) with integer rounding bounds.
Aim for under two low-priority M4 CPU seconds.
No production integers, training, cloud or GPU.

## Two neighboring floors

Use \(n=2^{23},Y=2^{25},s=112000000,M=332192808\),
\(P=\prod_{5\le p\le Y}p,\ F=2^sP,\ H=Fw\).
The [actual starts](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
are \(W>2^{171700000}\) consecutive choices on an
odd progression of step six with \(2^M\le H<2^M(1+2^{-26})\)
and \(H=1\bmod3\). Write
\[
 a_i=1+3i,\quad N_i=1+Ha_i,\quad h_i=Ha_i/8,
 \qquad 0\le i<n.
\]
All \(nW\) inputs are distinct, nonsquare, at least
100 million decimal digits and free of prime factors
through Y. Write \(T_k=k(k+1)/2\). The signed target
is \(J_i=\sum(-1)^m\) over \(2T_m-T_k=h_i\) with
\(0\le k<m\). Put
\[
 B(q)=\#\{k\ge0:T_k\le q\}
     =\left\lfloor\frac{1+\sqrt{8q+1}}2\right\rfloor
 \quad(q\ge0),\qquad B(-1)=0 .
\]
For one level h define
\[
 A=\left\lceil\frac{\sqrt{4h+1}-1}2\right\rceil,\qquad
 Z=\left\lfloor\frac{\sqrt{8h+9}-3}2\right\rfloor.
\]
Fixing m, let \(q=m(m+1)-h\). The condition
\(0\le q\le T_{m-1}\) is exactly \(A\le m\le Z\).
Hence
\[
 J_i=\sum_{m=A}^Z(-1)^m[B(q)-B(q-1)] .
\]
The other axis fixes k. The smallest allowed m is
\(k+1\), so \(h\ge(k+1)(k+4)/2\), or \(k\le Z-1\).
The evenness of h forces \(k=0,3\bmod4\). Put
\(t=(h+T_k)/2\) and \(E(t)=B(t)\bmod2\) in \(\{0,1\}\).
Then
\[
 J_i=\sum_{\substack{0\le k<Z\\ k=0,3\bmod4}}
                  [E(t)-E(t-1)] .
\]
Indeed E counts m through the triangular cutoff with
alternating sign. On either axis one integer square
root and a comparison with the exact square suffice
for both neighboring values together. At \(q=0\)
the negative endpoint contributes zero.

## Acquisition before adjacent cancellation

Two raw q values agreeing for ranks \(a>b\) require
\[
           (m-u)(m+u+1)=H(a-b)/8.
\]
The factors have opposite parity. The even one is
divisible by \(2^{s-3}\) and below \(2X\) for
\(X=2^{166096418}>\sqrt{N_i}\). Its value and
position determine the other factor and hence both
indices. This gives fewer than \(2^{54100000}\)
equal-q pairs across all ranks. Within a rank q
is strictly increasing. All q are even, so neither
neighbor can equal any top endpoint.

A stronger bound also covers the other axis.
Coincidences of two t arguments or their neighbors
require
\[
    (j-k)(j+k+1)=2(h_i-h_l)+v,\qquad v=0,4,-4
\]
up to sign, taking j to be the second triangular
index. Use the absolute value and exchange indices
if needed. At distinct ranks the right side cannot
vanish. Within a rank t increases by at least two
between successive allowed k, with equality at
\(k=3,4\), so these raw pairs
are disjoint. For any positive integer z,
\[
                 \tau(z)\le 2^{5\cdot 2^{16}}z^{1/16}.
\]
At primes at least \(2^{16}\) use \(e+1\le2^e\);
at smaller primes \(e+1\le32\,2^{e/16}\), first
directly through 32 and then by the successive
ratio \(34/33<2^{1/16}\). The right sides and
the earlier q products are below \(2^{332192892}\).
There are thus fewer than \(2^{21089800}\) repeated
raw argument pairs in either computation even
including the two choices of neighbor, the possible
orientations and all rank pairs. This bounds what
exact argument reuse or symbolic cancellation of
oppositely weighted copies can remove. Numerically
equal floor values on **different** arguments can
still cancel. The next calculation deals with
the jump that survives such local subtraction.

### A common projected wheel before evaluating any floor

For each prime \(p\mid P\), write \(x=2m+1,\ y=2k+1\).
The equation is \(2x^2-y^2=1\bmod p\). It has
\(p-\chi_8(p)\) points, by splitting over the
field if 2 is a square and using the extension
field norm otherwise. Here \(\chi_8(p)=(2/p)\).
The number with \(y=0\) is \(1+\chi_8(p)\).
All other x fibers have either zero or two points.
The accepted m classes therefore number exactly
\((p+1)/2\). For k the exceptional fibers have
\(x=0\) and number \(1+\chi_4(p)\), where
\(\chi_4(p)=(-1/p)\). Thus the accepted k classes
number \((p+1+\chi_4(p)-\chi_8(p))/2\).
At three the right side is two and every projection
is possible on either axis. At two, every integral
q is triangular modulo each binary power since
\(8q+1\) has an odd square root. On the k axis
the evenness restriction makes t integral and
then the same argument applies. These are exact
projections of the common wheel, with an independent
choice of the other coordinate at each prime via CRT.

Let \(r=2063687\) count primes from five through Y
and put
\[
 U_m=\prod_{p\mid P}(1+1/p),\qquad
 U_k=\prod_{p\mid P}(1+(1+\chi_4(p)-\chi_8(p))/p).
\]
The m axis has \(P U_m/2^r\) progressions of step P.
The k axis has \(2P U_k/2^r\) progressions of step
\(4P\), including the two allowed low classes.
The [odd primorial size](quadratic_heath.md#full-target-size-preparation)
gives \(2^{48402916}<P<2^{48402919}\).
Every axial interval has length greater than
\(2^{166096400}\), so each progression actually
occurs in every rank. Counts differ from the
interval lengths times the projected fractions by
at most one per progression, a relative error below
\(2^{-100000000}\).

To build these lists explicitly one may test the
quadratic condition for each local axis residue,
at most \(rY\) local tests per axis. Then stream
the CRT product tree depth first, appending one
prime constraint at a time. Each node has at least
two children unless terminal, so fewer than twice
the terminal count of nodes suffice, including
setup at every local prefix. Precompute one inverse
per prime for extending a residue. Each terminal
requires an interval intersection for each rank,
including any empty intervals in small controls.
Each visit then advances the coordinate by P or
\(4P\), updates the quadratic by two differences,
and evaluates the jump. A common sweep can also
share the coordinate and its square across ranks.
The almost disjoint raw arguments still have to be
processed by this explicit endpoint method. There
are over \(2^{46339232}\) CRT classes even on the
m axis. Collapsing each class to a single answer
would still require a different algorithm to avoid
this enumeration.

### Full-panel counts

For a rank subset I put \(L_I=\sum_{i\in I}\sqrt{h_i}\).
Before the odd projection the respective numbers
of argument pairs are
\((\sqrt2-1)L_I+O(|I|)\) and
\(L_I/\sqrt2+O(|I|)\) after the k parity restriction.
An absolute error of four per rank suffices for
either from rounding A, Z and the two k progressions.
Multiply by \(U_m/2^r\) and \(U_k/2^r\), respectively,
with the fragment error above. For the complete
panel bound \(\sum_{i<n}\sqrt{1+3i}\) by the integral
on \([0,n]\), subtracting at most \(\sqrt{1+3n}\)
for the lower bound. The [checker](gfn_theta_line_circle_edges.py)
uses rational bounds for all square roots.

| Axis | Before odd projection in units of \(2^{166096436}\) | After projection in units of \(2^{164032749}\) |
| --- | ---: | ---: |
| Fixed m | .956585–.956586 | 8.974243–8.974245 |
| Fixed k | 1.632992–1.632994 | 16.614514–16.614518 |

The fixed m traversal saves 45.9855% of visits
(1.851355–1.851356×) against fixed k on these
same inputs. This prices one exact neighboring
pair per visit and separates its setup costs.
The [joint affine calculation](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
uses \(3\cdot2^{110730950}+1\) leading setups
plus reports, with different per-object arithmetic.
Even the better projected axis still uses more than
\(2^{53301799}\) times that many visits. Restricting
to any quarter of the ranks still takes more than
\(2^{164032736}\) m visits from the minimum interval
length alone. A two-reply mask cannot make this
particular scanner practical.

## After subtracting adjacent values

Let \(R_i\) count nonzero neighboring differences
before summing over coordinates. Both axes give
the same count, with multiplicity one for each
point. By the [ordinary real ideal count](prime_norm_window_wheel_quarticthreeforms.md#exact-criterion)
and its [triangular substitution](gfn_theta_line_circle_section.md#three-equal-signed-counts),
\[
 R_i=\sum_{\substack{d\mid N_i\\d<\sqrt{N_i}}}\chi_8(d).
\]
The strict cutoff holds since every input is a
nonsquare. For a fixed d, starts with \(N_i>d^2\)
form a suffix of length \(W_d\). If d shares a
prime with \(6Fa_i\) there are no hits, since
all those primes are at most Y and none divides
\(N_i\). Otherwise \(d\mid N_i\) selects one residue
of the progression index and the hit count differs
from \(W_d/d\) by less than one. Averaging over w
and interchanging finite sums gives
\[
 \left|\mathbb E R_i-
  \mathbb E_w\sum_{\substack{d<\sqrt{N_i}\\(d,6P)=1}}
                       \frac{\chi_8(d)}d\right|<X/W .
\]
This uses \(a_i\le Y\), so the coprimality condition
is identical for every rank.

The partial sums of \(\chi_8\) on an interval have
absolute value at most two. Inclusion-exclusion over
the \(r+2\) primes in \(6P\) gives a bound \(2^{r+3}\)
for the restricted character. Summation by parts
from \(\sqrt{N_i}\ge2^{166096404}\) thus gives
\[
 \left|\mathbb E R_i-
 L(1,\chi_8)\prod_{3\le p\le Y}(1-\chi_8(p)/p)
 \right|< 2^{-5603500}.
\]
Here \(X/W<2^{-5603582}\). For any mask independent
of w multiply the same mean and error by its size.
For a mask depending on the answers the total across
the entire panel is still an upper bound.

One can certify the constant without a table of
Dirichlet values. Write
\[
 L(1,\chi_8)=\int_0^1\frac{1-x^2}{1+x^4}\,dx
     =\int_0^{1/2}\frac{dt}{1-2t^2}
     =\sum_{j\ge0}\frac1{(2j+1)2^{j+1}},
 \qquad t=x/(1+x^2).
\]
The first identity follows by the periodic generating
function of \(\chi_8\), taking the limit from below.
Keep 100 terms with error at most \(2^{-100}\).
The checker carries the three Euler products as
integers scaled by \(2^{160}\), rounding down each
step. Every suffix amplifies error by at most
\(\prod_{2\le j\le Y}(1+1/j)^3<2^{75}\).
With fewer than \(2^{25}\) steps an added \(2^{101}\)
scaled units covers all rounding. This gives
\[
 \begin{aligned}
  9.3815415090 &< U_m <9.3815415091,\\
  10.1742718401 &< U_k <10.1742718402,\\
  .9999866037 &< \mathbb E R_i < .9999866038,\\
  8388495.624441678 &< \mathbb E\sum_i R_i
                                 <8388495.624441680 .
 \end{aligned}
\]
The last line includes all composite points and
does not measure prime frequency.

## Exact points rarely reuse either coordinate

Over the **entire** panel the expected number of
unordered pairs of distinct actual points sharing m
or k is less than \(2^{-96000000}\). This also
bounds the probability of any such collision.
The proof uses the unusually long start interval.

At one rank either coordinate determines the other.
For two ranks \(a>b\) put \(d=a-b,\ S=a+b\),
and use \((m,k)\) at a and \((u,j)\) at b. Write
\(x=2m+1,\ y=2k+1\), so \(2x^2-y^2=1+Ha\).
All the coordinates \(x,y,2u+1,2j+1\) are below
X by the strict cone. In each case below call the
even factor e and the odd factor o.

* At \(k=j\) take factors \(m-u,m+u+1\).
  Then \(8eo=Hd,\ x=e+o\). Substitution yields
  \[
       2(do-Se)^2-(dy)^2=8ab e^2+d^2 .
  \]
* At \(m=u\) take factors \(j-k,j+k+1\).
  Then \(4eo=Hd,\ y=|o-e|\) and
  \[
       (do+Se)^2-2(dx)^2=4ab e^2-d^2 .
  \]

In either case there are at most \(2^{54096422}\)
choices of e by its divisibility by \(2^{s-3}\)
and the \(2X\) bound. The resulting norm in
\(\mathbb Z[\sqrt2]\) is nonzero and has absolute
value below \(2^{332192892}\). There are at most
\(\tau(|\mathrm{norm}|)\le 2^{21089736}\)
ideals of this norm by counting split allocations.
For each ideal all generators differ by a unit
\(\pm(1+\sqrt2)^t\). Both embeddings have absolute
value below \(2^{166096450}\) since \(a,b,d<2^{25}\),
\(S<2^{26}\) and the two factors are below \(2X\).
Their product has absolute value at least one.
Thus the first embedding lies in absolute value
between \(2^{-166096450}\) and \(2^{166096450}\).
Since \(1+\sqrt2>2\), fewer than \(2^{30}\)
generators occur including both signs.

Each generator and e recover o, the remaining
coordinate and H. The larger factor is the sum
plus one, determining the ordering without a guess.
Even allowing a spare factor two, all rank pairs,
both cases and all starts give at most
\(2^{75186236}\) colliding pairs. Divide by
\(W>2^{171700000}\) to obtain the estimate.
This counts pairs over the uniform actual starts,
without using a prime distribution. In particular,
in the binary calculation canceling equal coordinates
after the jumps saves at most twice this expected
count, simultaneously for every adaptive subset.
Signed integer cancellation between **different**
coordinates at the same rank remains possible.

## Costs and replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_edges.py --wheel
~~~

Omit the flag to replay the finite controls and
price the physical visits using the certified
products above. The [replay](gfn_theta_line_circle_edges.py)
matched both axes on 2,047 even levels in the two
ranges through 1,022 and 4,094. Dropping the last
cone edge lost 45 points, omitting zero lost 63,
and an unsigned count missed 550 signed values.
There were 102 occupied nonsquare multiples of nine.
The 34 small panels gave 330 shared raw arguments,
15 shared m and 35 shared k among exact points.
Reversing the completed sign failed on all 50.
All 52 projected primes through 251 passed, with
28 different projection sizes on the two axes.
At wheels 5, 7 and 11 the 36 projected rows
matched 506 visits with 30 hits across both scans.
At three small start intervals 157 rough rows and
2,540 invertible divisor congruences agreed. There
were 10,296 changing cutoffs and all nine rank
averages changed upon dropping coprimality.

The full wheel run used 1.06 M4 CPU / 1.08 wall
seconds. Including the initial .20 / .28 pilot
and the .18 / .20 projected-scan extension gives
1.44 CPU / 1.56 wall seconds, peak 55,263,232
bytes. A separate review checked 708 rows using
the real cone, divisor sum and both floor orders.
All 161 negative signed results and 153 repeated
coordinates matched. The review corrected the
minimum gap between t values from three to two.
It used .05 CPU / .06 elapsed, peak 16,662,528 bytes.
No target labels or fitting. The pricing
requires no independence of point counts or
assumption that each panel contains a prime.

The [matched estimate](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
stays 112,704.968230 / 113,828.111210 T4-years
nominal / .99 for just over 50% discovery and
proof probability. No measured campaign saving,
0% and 1.0000×. The exact reader has
[10,295,930.931 seconds](gfn_theta_line_circle_half.md#cost-and-validation)
after 75 days of generation and reserves and
7,390,834.534344016 seconds each for proof and
independent replay. Next test whether an entire
interval of neighboring differences can be
evaluated by a joint exact summation without
forming each of its distinct raw arguments.
