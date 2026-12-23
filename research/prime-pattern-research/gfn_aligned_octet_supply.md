# Five transform factors at the octet root order

## Protocol before the first candidate screen · December 21, 2026

The [five-factor ceiling](gfn_aligned_supply.md#exact-five-factor-ceiling)
used roots of order \(2^{21}\). The [direct octet](gfn_warp_variants.md#eight-term-result-on-the-host)
stops two levels earlier. Check the order \(2^{19}\) and look
for a supply of five-factor radices with a power-of-two cofactor.
The smaller field primes also require a modification of the
[alternating floor](gfn_warp_floor.md#range-proof).

The pilot enumerated 255 eligible primes, then 20,219,660
distinct products under the upper and lower thresholds below.
Disjoint pairs and triples can be clipped to 6,229,021 of
those products with 7,000 axis entries. These numbers informed
the geometry. No candidate residue or label entered that choice.

* Put \(n=2^{21}\), \(N=B^n+1,\ B=512S\). Take the six
  largest primes \(q=1+k2^{19}\) with \(7q<2^{33}\) as the
  fixed factors of T. Use five other distinct primes for S.
  Require \(10953B^2\le ST\) and the original physical strip
  \((256\cdot3256033567)^4\le B\le(256\cdot3536515888)^4\).
  Reproduce all root counts and the supply by exact integers.
  Check actual root orders, endpoint bounds and the floor
  replacement, with the old order and old floor as controls.
* From the remaining primes in decreasing order use the
  first 32 to form triples. Take the 4,600 smallest triple
  products x. Among all pairs from the following 118 primes
  take the 2,400 products y with most matching x, breaking
  ties by smaller y. Admit just the matching cells of this
  fixed array. Check distinctness, clipping, zero bases,
  all eligible prime divisor positions through 32 bits,
  and the number of operations to construct the two lists
  of powered keys with reuse. Compare two independent
  joins at the same positions. Reject for any mismatch.
* Before seeing the survivor counts, set the supply gate to
  4,810,000 survivors at 32 bits. Sample 2,048 ranks without
  replacement from that list with Random(20261221823).
  Require a 95% one-sided Hoeffding lower bound over .80
  for survival to 36 bits, and at least 1,700,000 projected
  survivors if that bound is multiplied by \(36/b\) at
  \(b=81+\log_2(5/4)\). This extension is a sensitivity.
  Check separately the mean assumption \(.90(32/b)\) times
  the measured 32-bit count and pair dependence under the
  existing lift model. A failed gate earns no automatic
  exclusion. No full-scale primality labels or GPU use.

### Follow-up protocol after the shallow screen

The census yielded 5,043,929 survivors. The 36-bit sample retained
1,851 of 2,048, clearing the three supply gates. Before sampling
any high position, test the conditional mean under the
[fixed-sign model](gfn_sign_prefix.md). Use \(2^{19}\) independent
proposals from Random(20261221824), a uniform band i from 10
through 61 and uniform k in its dyadic band. Thin with probability
\(2^i/k\) and reject \(k\ge5\cdot2^{59}\). Require probable prime
\(q=1+2^{22}k\), then a matching quadratic character on one uniformly
chosen live cell per accepted q, with replacement. At each
\(b=j+\log_2(5/4),\ 79\le j\le83\), use an upper Chernoff bound
at exponent 25 for the compatible harmonic mass. Allow a combined
sampling risk of \(5e^{-25}<10^{-10}\) for the five endpoints.
Advance the .90 times \(32/b\) mean at an endpoint only if
Jensen's lower bound using this mass clears that threshold.
This test covers the model mean. Actual deep survival remains open.

For deep screening, check a division-free complement tree on the
32 left primes with two disjoint 16-cliques for repeated pair
products. Compare all keys at high prime and composite positions
against direct modular powers and require agreement on shallow
hits at unit positions. Compare scalar products and warp issues
with the [anchor plan](gfn_anchor_screen.md), charging all 7,000
keys even when individual cells are clipped. No time credit.

## Roots and signed range

Put \(m=n/8=2^{18}\). With Z standing for \(X^8\), the
negacyclic modulus is \(Z^m+1\). For a primitive root
\(\omega\) of order \(2m=2^{19}\) the distinct terminal
factors are \(X^8-\omega^{2j+1}\) for \(0\le j<m\).
They are pairwise coprime since their differences are nonzero
constants. A split of the last 16 words uses the two square
roots of the parent value, \(W,-W\), among these m roots.
Squaring the two octets directly and interpolating therefore
needs only this root order. No eighth roots of W enter the
calculation. The scale on the unnormalized inverse is m.

The [driver](gfn_aligned_octet_supply.py) sieves the 2,340
possible progression indices. FLINT checks every index
separately. Of 255 primes, 124 have \(v_2(q-1)=19\) exactly
and 68 support the old order \(2^{21}\). For each prime,
raise the first nonsquare to \((q-1)/2^{19}\) and verify
\(\omega^{2^{18}}=-1\). In a 32-word test use
\(\omega^{2^{16}}\) of order eight to evaluate the four
octets, square each and apply the inverse matrix. All 255
tests agreed with literal negacyclic convolution. Squaring
the short root first damaged every answer.

The [old root generator](gfn_pair_transform.cuh) requests
the longer order. A new table generator must request \(2m\),
stop at span \(m/2\), and use \(\omega^{m/(2\,\mathrm{span})}\)
for the stage factor. The active terminal reads the natural
powers at indices from \(m/2\) through \(m-1\) and the negative
mirrored powers for the reciprocals. The old padding and
unused rows can be kept zeroed. The smaller experiment checks
the polynomial identity. Full production tables, permutations,
native throughput and connection to carry need a separate replay.

### Repairing the floor

Let \(R=2^{32}\). For a centered field constant w use
\(t=\operatorname{round}(Rw/q)\) and
\(V(x)=xw-q\lfloor xt/R\rfloor\). Its normalized value is
\[
  V(x)/q=\{xt/R\}+x(w/q-t/R).
\]
For any signed word, \(|x|\le R/2\), and rounding is strict
because q is odd. Hence \(-q/4<V<5q/4\). Take \(w=1\) to
obtain the corrected fold \(U_k(x)=x-q\lfloor kx/R\rfloor\)
with \(k=\operatorname{round}(R/q)\). Use exact signed high
multiplication for the floor and unsigned low-word arithmetic
for the final subtraction. The 145 selected primes give counts
58, 41, 22, 22 and 2 at k from four to eight respectively.
For four and eight the high product is an arithmetic shift.
The six fixed and three triple fields always use four. The
last two fields can each cost one signed high product in
place of a shift per full fold.

The driver checks 1,604 endpoints including both sides of all
jumps in the signed domain. With the original shift by 30,
\(q=564658177,\ x=988151809\) gives \(U=x\) even though
\(x<7q/4\). A terminal difference with the other input zero
would still exceed \(q/2\) after centering once. This refutes
the old interval argument on the expanded set of fields.

For the [alternating layout](gfn_warp_floor.md#range-proof),
the ordinary split \(U+V-q,U-V\) and its reversed forms
have magnitudes below \(3q/2\). Applying \(A(a)=a+[a<0]q\)
to such an output gives \(-q/2<A<3q/2\). An A/V split
therefore has magnitudes below \(7q/4<2^{31}\). The first
input is bounded by q, so the two initial A stages are also
safe. End the forward run on a full fold. Centering once
now gives magnitudes at most \(q/2\). Each rounded weighted
term has magnitude below \(q/2+q^2/(4R)<4q/7\). Counting
the eight products in each row gives at most
\(q^2(1/4+7\cdot2/7)=9q^2/4<2^{63}\) even for partial sums.
The raw Montgomery result has magnitude below
\(q/2+9q^2/(4R)<8q/7\). Center one sibling and the next
sum and difference have magnitudes below \(23q/14\).

At inverse A stages the shifted sum and difference of two
biased words are inside \((-3q/2,3q/2)\). The existing swap
schedule pairs each A with a V at the next stage, bounding
these combinations by \(7q/4\). The full fold restores the
biased interval. The final symmetric correction and rounded
root product return magnitudes at most q. These bounds use
the alternating schedule with its paired inverse stages.
Other placement masks need their own proof.

## Product count and complete shallow census

For fixed T the exact S interval is
\[
 L=\lceil(256\cdot3256033567)^4/512\rceil,\quad
 H=\min\left(\lfloor(256\cdot3536515888)^4/512\rfloor,
             \lfloor T/(10953\cdot2^{18})\rfloor\right).
\]
Order the 249 remaining primes decreasingly. For a partial
product of r factors ending at p, even repeating p for all
remaining slots gives an upper bound. Stop that loop once
this bound is below L. For each of 915,435 retained quartets
of product v count the possible smaller fifth primes in
\([\lceil L/v\rceil,\lfloor H/v\rfloor]\) by binary search.
The resulting **20,219,660** radices are distinct by unique
factorization. This is a construction using one fixed T.
It enlarges the set of supported fields relative to the
[earlier five-factor ceiling](gfn_aligned_supply.md#exact-five-factor-ceiling).

For the frozen axes, store each row's valid half-open interval
in the sorted triples. The two adjacent excluded cells, where
present, fail the strip inequalities. The two pools are
disjoint, so S recovers its row and column. There are
6,229,021 active cells out of 11,040,000. Their S extrema are

~~~text
 942856158237478268556134133814820264458321921
1136119580735819112711311379933241445906907137
~~~

This gives \(10953.00005<Q/B^2<13198.10845\). The
[order certificate and cost study](gfn_aligned_octet_price.md#certificate-and-charges)
checks the 100,000,000 to 100,169,824 digit interval and
proof schedule. Every B is even, coprime to three, and
contains five odd primes to the first power.

If a prime q divides \(B^n+1\), B has order \(2n\) modulo q,
so \(q=1+2^{22}k\). There are 96 such primes below \(2^{32}\)
and a further 1,224 below \(2^{36}\). The progression sieve
and FLINT gave identical lists. For each shallow prime compute
the 139 field powers and a common shift power, assemble triple
keys using 465 repeated initial pairs, and join against the
negative inverse of the shifted pair powers. A second join
powers the complete axes directly, reverses the inversion
and tests each product against L and H. Both skip zero bases
since they contribute \(B^n+1\equiv1\). They agreed on every
active strike at each prime. The [independent price study](gfn_aligned_octet_price.md#supply-and-quotas)
also reproduced the counts with row bitsets and Fermat inverses.

There were 1,414 nonunit axis keys, 1,309,412 strike events
including repeats and **5,043,929** survivors, or 80.9747%
of active cells. The fixed uniform sample retained 1,851
of 2,048 through 36 bits, or 90.3809%. Direct integer powers
confirmed every sampled first strike. The one-sided 95%
Hoeffding lower bound for this finite population is .87676456.
The lower value times \(36/b\) projects 1,957,702.9 at
\(b=81+\log_2(5/4)\). All three shallow gates passed.
The sampling bound ends at 36 bits.

SHA-256 of the byte-per-cell rectangular live mask, Y rows
outermost, then of the ordered sample records with little-endian
uint32 rectangular index and uint64 first additional divisor
or zero, is

~~~text
f9700173b25dd299c444d719f28c566043fd85b707e05a3dac29e42fd77c1b03
fcc439cd47286c43c83a9d8d278a88b71b87012e74ef432690a639770ab1fb0b
~~~

## Conditional deep supply

For q above the census limit every base factor is a unit.
In the cyclic exponent quotient of size \(2k\) a strike
needs exponent k. The compatible sign is
\((B/q)=(q/S)=(-1)^k\) by reciprocity and \(q\equiv1\bmod8\).
Fix the actual signs. Give each odd factor a uniform independent
higher logarithm coordinate modulo k with fresh coordinates
at different q. On compatible signs the resulting equation
has probability \(1/k\) because every prime in S has
coefficient one. Otherwise the probability is zero.

Two distinct five-sets each have a private prime. These
columns give the identity minor for their two rows, so the
two coordinates are independent even at composite k. Under
this model the individual survival indicators are pairwise
independent, giving count variance at most
\(5{,}043{,}929/4=1{,}260{,}982.25\). Higher dependencies are
possible. Four corners of an admitted rectangle satisfy a
multiplicative relation. The proof gives no independence of
primality labels or of tests ranked by further arithmetic
features. Actual higher characters are deterministic.

For fixed q let \(f_q\) be the compatible fraction of live
cells. Define \(H_b=\sum_{2^{32}<q<2^b} f_q/k\) over primes
in the progression. Averaging the log survival over cells and
using Jensen and \(-\log(1-1/k)\le1024/(1023k)\) for
\(k\ge1024\) gives the mean fraction bound
\[
 \mathbb E[X_b]/5{,}043{,}929
 \ \ge\ \exp(-1024H_b/1023).
\]
The proposals retain each k with probability \(1/(52k)\)
before the prime and sign tests. Uniform rejection sampling
of rectangular indices gives one uniform live cell. GMP's
probable-prime gate accepts every prime, so any additional
compatible composite can only raise the resulting event
probability. The first 64 admitted positions were checked
by FLINT and direct Euler powers.

Out of 524,288 draws, 18,858 passed the probable-prime gate.
For observed count h use the first integer \(u>h\) with
\(u-h-h\log(u/h)\ge25\). The binomial lower-tail Chernoff
bound gives \(H_b\le52u/524288\), with sampling risk at
most \(e^{-25}\) per endpoint under independent draws.
A union bound allows all five uses of the same proposals.
Each depth in the table is \(j+\log_2(5/4)\).

| j | h | u | Mass upper | Mean fraction lower | .90 times 32/b |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 79 | 8,769 | 9,448 | .937073 | .391414 | .363078 |
| 80 | 8,882 | 9,566 | .948777 | .386855 | .358558 |
| 81 | 9,004 | 9,692 | .961274 | .382046 | .354149 |
| 82 | 9,141 | 9,834 | .975358 | .376698 | .349847 |
| 83 | 9,252 | 9,949 | .986764 | .372422 | .345648 |

All five means clear the proposed model gates. At j=81
the conservative pricing assumption gives 1,786,297.48
expected survivors. The sign experiment supports that
assumption within the model. Its sampling risk excludes
uncertainty in the higher-lift law, in the extrapolation
from a finite sieve to primality, and in correlations among
prime discoveries. The experiment used one fixed grid, no
training, no fitted ranking and no large primality labels.

## Division-free screen keys

For each position form \(t_i=(8p_i)^n\) for the 32 possible
left primes and \(P=\prod_i t_i\). Compute all complements
\(C_i=\prod_{j\ne i} t_j\) using a product tree. At the first
downward step the two siblings are already one another's
complements. For the next four levels multiply a parent's
complement by the sibling value. For a triple with product X
join its key \(C_a C_b C_c\) against \(-P^3Y^n\) for pair Y.
As formal integer products,
\[
  C_a C_b C_c\,(512 X)^n = P^3.
\]
Thus a true divisor always gives equal keys. If P is a unit,
the equality is equivalent to a strike, including when the
right factor is zero. At composite positions a nonunit P
can cause false matches. Confirm every emitted pair against
its live flag, clipping interval and full modular power.
A high composite sharing a left factor cannot divide a live
candidate, since that factor would have struck below 32 bits.
A production implementation can detect such positions
separately to avoid large tag chains.

Split the 32 descending primes into two halves. Each triple
contains an edge inside one half. Use the first two primes
when the middle prime belongs to the first half, the last
two otherwise. There are 240 distinct edges. For Y, multiply
the common negative cube into each distinct first factor
power, 61 in total. The [anchor tariff](gfn_anchor_screen.md#product-construction-and-costs)
starts a field base at its square, which fits below \(2^{87}\)
even with the factor eight. One Montgomery conversion and
20 squares then give its n-th power. Round every dependency
level up to complete warps of 32 lanes.

| Stage | Modular products | Rounded warp issues |
| --- | ---: | ---: |
| 139 powers | 2,919 | 105 |
| Up 16, 8, 4, 2, 1 and down 4, 8, 16, 32 | 91 | 9 |
| Cube and 61 marked right factors | 63 | 4 |
| Left pair cache | 240 | 8 |
| 4,600 left and 2,400 right keys | 7,000 | 219 |
| **Total** | **10,313** | **345** |

The previous 5,120-key pilot used 15,407 products and 490
rounded issues. The stronger 4,800-key anchor uses 10,144
and 351. Relative to that anchor the new schedule increases
products by 1.666% and reduces rounded issues by 1.709%.
It also increases key count by 45.833%. A tag table with
2,048 heads and 2,400 chained right entries still has
4,600 left probes. Fixed axis generation, tree storage,
tag bandwidth, clipping, direct confirmation, recovery,
candidate-specific root tables and scheduling need pricing.
The [campaign model](gfn_aligned_octet_price.md) tests a
35/24 screen multiplier and charges proof and independent
verification separately. The proxy gives no elapsed-time
saving.

The keys gave the same ordered active hits as the direct
screen at all 94 shallow positions with unit P. The other
two used direct keys. All 7,000 keys agreed with literal
integer complement powers on the high prime
2417851639229258366189569, the composite
2417851639229258349412353 and the square
1349830845325639681 of a left prime. At the last position
all keys vanished, including for an admitted cell with
\(B^n\equiv0\). This demonstrates the need for the nonunit
guard or full confirmation.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_supply.py
~~~

The final single-thread local run used 4.01 CPU / 4.22 wall
seconds with peak RSS 64,208,896 bytes. With exploratory
counts and intermediate driver runs this study used 16.17
CPU / 17.52 wall seconds, excluding the independent price
study. No accelerator allocation or full-size primality test.
The next checks are a connected replay with the shorter roots
and corrected folds, and a matched high-position screen
benchmark with all probes, checks and recovery included.
