# Short-period recovery by local coordinate filters

## Protocol · 2026-12-20

Use the [fixed address comparison](prime_norm_window_address_cost.md).
Seek period-\(P\) masks recovering the translate
at the selected rank with at most two extra scalar
products, retaining the one-proof design. Require
the usual two-pass proof calendar. Test three ways
of removing the quotient carry.

1. For one rank rotate a clipped unary to put
   the target at \(P-1\). Then the two low residues
   always sum to exactly \(P-1\). For a whole
   block of ranks put the last at this endpoint
   and shift the other unary at a random seam so
   that no entry is in its last \(32767K\) residues.
   Compare the low quotient bit and its XOR with
   the high bit via a two-state and a three-state
   periodic mask. Try two rank-one binary products
   each. Test direct Lucas products and a deliberately
   omitted carry.
2. In the signed norm \(N=9(4x+1)^2+8(9v-1)^2\)
   test all nonzero four-term progressions of the
   form \(N_d=N_0+72Pd\) modulo small wheel primes
   5 through 127. For a desired translate subset
   project its local conics on each axis. The
   rectangle of the two projections contains the
   entire desired support. Determine exactly which
   unwanted translates are excluded. Test CRT
   combinations across primes, including pinned
   and unpinned residues. Target a balanced
   two-versus-two rectangle first, then two
   singleton rectangles for the corresponding
   children. Require exact classification even
   for collisions within every allowed conic,
   so unwanted sites cannot affect the parity.
   Repeat for the Gaussian form \(X^2+Y^2\).
3. In particular, modulo five the four Gaussian
   labels are precisely \(1,-1,2,-2\) in some
   order. Test the rectangle on squared coordinates
   \(0,1\) for membership of \(1,2\), and the
   two diagonal singleton tests \(1,1\) and
   \(-1,-1\) afterward. Price the change of
   representation from \(N=72t+17\) to
   \(h=(N-1)/8=9t+2\). Include all congruence
   slices, the clip cutoffs, guard requirements
   and any change in density or steps. Test
   whether a different modulus gives the same
   separation on the original signed unaries.

Preregister any change of sampler before its
numerical cost check. Verify the local rectangles
by direct coordinates and an independent projection
test on complete small periods. Include wrong
residue, mixed sign, forbidden zero, multiple
representations and repeated-slot controls. Compare
with the direct signed parity on small labels
and with arbitrary masks on small clipped blocks.
Reject an identity on a mismatch. Keep all claims
about a cost model conditional until actual
acquisition is priced. Use tiny one-thread
low-priority M4 arithmetic, no GPU, cloud,
production labels or training sets.

### Refinement before pricing

The preliminary residue scan suggests trying two specific
laws. Set \(\lambda_p=N_0/(72P)\bmod p\).
Pin \(\lambda_7=3\) for adaptive odd/even then singleton
questions, or \((\lambda_7,\lambda_{17})=(2,10)\)
for two fixed balanced questions. Retain the automatic
\(\lambda_5=1\). Before spending any of the error budget,
check the fixed digits by an independent full-coordinate
replay. Remove those mixed-radix digits, use the same seed
cap and bind the prime-pair estimate on the progression
of remaining starts. Recheck the free word, first-prime
normalization, endpoint errors, false marks, proof guard,
digit tail and full calendar. Reject certification if either
the conditional floor drops to one half or less, or the
two masks fail to identify a singleton. For adaptive use
require a marked answer for every odd set of translates.
For fixed masks debit collisions by the singleton bound.
Enumerate the unpinned choices with a union of rejection
sets. Check whether a common law can use fixed masks and
adaptive descent. Price the residual per scalar and per
unit of cyclic length separately from absolute feasibility.

### Extending the local test

A balanced rejection was rare in the preliminary scan.
For a rival level \(t\) and one required level \(u\),
test the four linear character conditions at
\(a,t-a,u-a,u-t+a\). For \(t\ne2u\) they have distinct
zeros. Use the complete character sum bound to look for
a uniform cutoff at 256. Extend the direct test through
251, then determine the exact density of wheel words
permitting a balanced question and two crossing balanced
questions, considering both orientations. For singletons
include the \(t=2u\) exception and test how far it can
help across different primes. Use the same proof or a
counterexample to delimit which prime powers this covers.

### Stronger rectangle before measuring coverage

There are two distinct CRT constructions. The product
of local rectangles may include extra sites because
the desired translate can vary with the prime. Test
the smaller rectangle formed by projecting the union
of the **global** CRT conics. For each rival \(t\)
and each ordered pair of required levels \(u_i,u_j\)
look for a prime ruling out \(a,b\) with
\(a+b=t\) and \(u_i-a,u_j-b\) in the corresponding
opposite supports. Check by direct CRT at small moduli.
Compute exact coverage at 5, 7, 11, 13 and 17, and
a literal failing draw, before using it in any design.
Check a separate consequence for a single real level
at inert primes. Predict simultaneous exclusion at
\(t=0,2u\), granting two opposite aliases per pin.
For the simpler product of local rectangles also
price mixing all good triples at 7, 17 and 23 if
the density and moment margins suffice.

The first argument for opposite exclusions overlooks
the intersection of the two axis supports. At primes
7 modulo 8, both support squares, so restrict the
prediction to nonsquare \(u\) there and require a
counterexample at square \(u\). At primes 5 modulo
8 the supports meet only at zero.


### Final small controls

The first replay found the product law exact. An exploratory
CRT search then found fixed balanced masks 3 and 10 on
\(\lambda_5=1,\lambda_{17}=10\) alone, and a wheel word
with no balanced rectangle even for the smaller projections.
Replay both, including complete signed cyclic products
with the 5 by 17 choice. Test all crossing masks on
products of up to three primes besides 5 through 23.
Look for words permitting **every** subset as a single
product and check the three-element masks independently.
Check Lucas on whole clipped toy words with duplicate
sites. Measure the cost of keeping the original sampler
using the two high-quotient questions as fallback.

## Result

On the [linear draw](prime_norm_window_strips.md), fixing one
permitted residue at 7 suffices for adaptive descent using
only period \(P\). Instead, fixing one at 17 suffices for
two simultaneous translate bits. Both use the original
signed unaries with periodic binary weights. A third
choice supports **every** translate subset by a single
filtered product. The 23-answer, one-primary conditional
floor still exceeds .500027405556. Acquiring each answer
remains open.

### One binary product per subset

Keep the original \(56\) independent quartets of \(2^{15}\)
ranks, \(X=2^{332192808},\ P=X/2^{18},\ K=2^{110730963}WJ\).
Here \(W\) contains the primes 5 through \(2^{25}\) and
\(J\) contains the 7,284 repeated guards. At a given rank
\(t=t_0+iK\) the only possible cyclic matches of
\(f(x)=2x^2+x,\ b(v)=9v^2-2v\), each clipped below
\(3644P\), have \(f(x)+b(v)=t+dP,\ 0\le d<4\).
All four labels \(N_d=72(t+dP)+17\) are units at the
wheel. Use [the existing real-level proof](prime_norm_window_translates.md)
for the guards and mark parity. No empirical prime
ranking is involved.

Write \(\delta=72P,\ \lambda=N_0/\delta\bmod p\)
at an ordinary wheel prime. The permitted values are
\(1,\ldots,p-4\), independent of rank. In units of
\(\delta\) the two contributions
\(a=9(4x+1)^2/\delta,\ b'=8(9v-1)^2/\delta\)
range over \(2S,S\), respectively, for \(S\) the squares
including zero. This uses that \(P\) is a square.
A site lies on \(a+b'=\lambda+d\). For a set of levels
\(I\), take the two coordinate projections of their union
and multiply each unary by its own membership predicate
on the **index** before folding. Their Cartesian product
is the smallest rectangle containing all required points.
An allowed rival must be excluded in full to assert equality.

For several primes one can intersect the local rectangles,
or project after CRT, which is stronger. To test the latter,
fix a rival \(t'=\lambda+d\). Put a one in position \((i,j)\)
of a four-by-four matrix if a local point \(a+b'=t'\)
satisfies
\[
    \lambda+i-a\in S,\qquad \lambda+j-b'\in 2S .
\]
Intersect these matrices bitwise over primes. The rival
survives exactly when the result meets \(I\times I\).
Indeed both coordinates then extend to the specified
global levels by CRT. They must use the **same** \(i,j\)
across the primes. A product of local rectangles allows
these indices to vary. The global predicates are unions
of intersections, still one predicate per unary.

Encode \(I\) by \(\sum_{d\in I}2^d\).

* At \(\lambda_7=3\), the mask 10 uses axes
  \(\{0,2,4\}\) twice and excludes 0 and 2.
  If odd, ask mask 2, using 7 to exclude 0 and 2
  and the forced \(\lambda_5=1\) to exclude 3.
  Otherwise ask mask 4 at 7 with axes \(\{1,4\}\).
  Choose the queried singleton if odd, the other
  child otherwise. On any odd four-bit pattern this
  gives a mark. The first question tests \(d\) odd.
* For simultaneous bits use masks 3 and 10 at
  \(\lambda_{17}=10\) and the forced 5 by **global**
  projection. The low bit is the second answer.
  The high bit complements the first. Alternatively
  \((\lambda_7,\lambda_{17})=(2,10)\) works by
  intersecting local rectangles. These codes recover
  all singletons. On all four triples they give the
  missing position.
* At \((5,7,11,17)\) and digits \((1,1,1,10)\)
  even all 14 nonconstant masks work by global
  projection. If all six balanced masks work, every
  outside \(d\) has zero entries at all \((i,j)\)
  with \(i,j\ne d\), since such a pair fits inside
  some balanced mask avoiding \(d\). This proves
  the three-element cases too. Of 22,924 digit
  choices across triples of extra primes from
  7 through 23, 60 were universal. None of the
  1,797 choices with only one or two extra primes
  in that range was universal.

The [centered coefficient](prime_norm_window_zero.md) for
a fixed rank now just reads the coefficient at \(t\bmod P\)
of the filtered product modulo \(q^P-1\).
All products may use the same odd permutation if the
target is also permuted. For a dyadic group of ranks,
use the centered order \(P-1-(n-1)A\) with the
corresponding origin. This is linear on the sites,
including cancellations. No inference about the
number of representations from a single bit is needed.

### How much of the original draw works?

The columns count any balanced test, an adaptive
two-step test as above, and two crossing balanced
tests. Count a child only when a singleton mask
isolates it against **all** other levels.

| Primes | Construction | Words | Split | Adaptive | Crossing |
|---|---|---:|---:|---:|---:|
| 5,7,17 | local | 39 | 21 | 21 | 1 |
| 5,7,17 | global | 39 | 26 | 26 | 12 |
| 5,7,17,23 | local | 741 | 405 | 405 | 20 |
| 5,7,17,23 | global | 741 | 532 | 523 | 291 |
| 5,7,11,13,17 | local | 2,457 | 1,323 | 1,323 | 63 |
| 5,7,11,13,17 | global | 2,457 | 2,147 | 2,091 | 1,521 |

The local 405 and 20 are exact for the full ordinary
squarefree wheel. Enumeration through 251 found balanced
rejections only at 7, 17 and 23. For larger primes and
a rival \(t'\), choose a desired \(u\) with \(2u\ne t'\).
The four conditions on \(a,t'-a,u-a,u-t'+a\) have
distinct roots and prescribed nonzero quadratic characters.
Expand the product of the four factors \(1\pm\chi\).
The single sums vanish, each pair costs at most one,
each triple at most \(2\sqrt p\) and the quartic
at most \(3\sqrt p\) by the Weil bound for a squarefree
polynomial. Removing the four roots costs at most 64.
Thus \(p-6-11\sqrt p-64>0\) suffices. Such a point
survives even the rectangle of that single desired
level. All four quantities are nonzero, so the square
roots lift at every power of the prime. The same proof
works for distinct chosen levels \(u_i,u_j\) replacing
\(u\) in the two projections when \(t'\ne u_i+u_j\).
The latter exception can matter for the global test.

For a word failing even the global test, use
\((1,1,2,5,1,1,9)\) at \(5,7,11,13,17,19,31\)
and 4 elsewhere among the ordinary primes. The replay
checks the intersections through 251. Larger primes
leave every pair outside the rival available since
\(4+i+j-d\) is between 1 and 10. Thus this word
does not even isolate a singleton. This obstruction
uses the indicated ordinary prime residues, without
the repeated guard powers or other information.

There is a useful exceptional case for a single desired
level \(u\). At an inert prime \(5,7\bmod8\), a sum
of the two square classes vanishes only at the origin.
At \(t'=0\), the point \((0,0)\) passes precisely
when \(u\in 2S\cap S\). At \(t'=2u\), apply the same
argument to \(u-b',u-a\), forcing \((u,u)\) with
the same requirement. Class 5 always excludes both
for unit \(u\). Class 7 needs nonsquare \(u\).
The [paired cover](prime_norm_window_period_design.md)
uses this to remove opposite turns together.

### Remaining controls

For the original unpinned law at a single selected rank,
align \(t\) at residue \(P-1\) by adding \(P-1-t\bmod P\)
(the nonnegative representative) to the first exponent.
A match has no lower carry. Subtract 3,640 from the first
high quotient, obtaining \(j\), and write \(k\) for the
second. Then \(j+k=d\). Parity uses two binary products
from \(j\bmod2\) and \(k\bmod2\). The other balanced bit
\([d\in\{1,2\}]\) is \([j\ne-k\bmod3]\).
Encode the three row classes by \(01,10,11\) and the
three column classes by \(10,01,11\). Their binary dot
product is the desired bit and uses two more products.
Use both questions for singleton recovery. The periods
cost 25 units overall, allowing 760,732.58 seconds per
unit. The original proof price and input law apply.

For an entire block align its last rank and add opposite
shifts \(-\sigma,+\sigma\) to the exponents, retaining
signed high quotients. A bad carry requires a vertical
residue in the last \(32767K\) places after shifting.
For uniform \(\sigma\bmod P\) its probability per block
is below \(2^{166096404+159847034}/P<2^{-6000000}\)
by a union over the clipped indices. This variant would
consume one period word per independent seam, plus
the stated failure debit. The selected-rank version
needs no seed.

With the Gaussian norm the two squares modulo 5 in
\(\{0,1\}\) select labels 1 and 2 among units. Both 1
select label 2, both 4 select 3. The zero pair would
admit a nonunit. The positive coordinates \(2i+1,4j\)
instead use exponents \(i(i+1)/2,2j^2\) at \(9t+2\)
for the base level, with \(i\ge0,\ j>0\). Their parity
is \(r_2(N)/8\bmod2\). Converting to \(t\) requires
the three squared-residue pairs \((1,7),(7,1),(4,4)\)
modulo 9. This is a permutation matrix of rank three
on those classes. The natural unscaled clip is
\(9\cdot3644P+2\) per unary and the step \(9K\).
The existing guards at 5 modulo 8 are split for this
norm. No price advantage is credited to that change.

### Conditioning and cost

Delete fixed digits from the old mixed-radix draw.
The population loss factors are 3, 13, 39 and 273 for
pin moduli \(q=7,17,119,1309\), respectively. The last
uses \(7\cdot11\cdot17\). One may instead choose among
the 405 good triples in one digit, for a loss of
\(741/405\). Its moment proof mixes over the fixed
classes at \(q=2737\). The same capped word now has a
smaller upper bound on rejection. The old free high
word is unchanged in law. Indeed
\(P_4=\prod_{p\mid W/J}(1-4/p)>1/(2\cdot11^5)\):
for primes at least 11 use \(1-4/p\ge(1-1/p)^5\)
by concavity on \([0,1/11]\), with the correction
at 5 and 7 above one half. Even after the factor
273 the surviving fraction exceeds \(2^{-28}\).
Thus the original digit estimate still costs below
\(2^{-260}\). On Dirichlet GRH the fixed-wheel mean
and false bounds apply per word, and even the
reduced population offers more than \(2^{221229661}\)
prime starts per slot. There are no earlier exclusions.

In the [prime-first moment](prime_norm_window_translates.md)
write the pre-wheel variable as \(y=h+qz'\) with fixed
\(0\le h<q\) and \(T/q\) terms. Use \(qm_0\) for the
modulus, \(C'=C/q\) for the remaining wheel, and
\(P_3'/P_4'=C'/\varphi(C')\). Thus \(q/\varphi(q)\)
in the first-prime rate exactly compensates the
deleted factors after normalization. Keep the full
wheel in the rough sieve and the old level exponent
27,564,654. The joint modulus has at least 804 spare
bits, the normalized raw endpoint errors are below
\(2^{-500}\), and the subsequent loss below \(2^{74}\)
fits the \(2^{-200}\) allowance. All gaps are unchanged.
The [linear estimate](prime_norm_window_strips.md)
therefore gives the same factorial coefficient 12.052.

With \(\mu=131072/(.03240017066179\cdot332192809\log2)\),
put \(q_0=(1-10^{-6})\mu-12.052\mu^2\).
The all-right groups \(24,16,8,4,2,1,1\) give gross
credit \(1-\prod_m((1+(1-2q_0)^m)/2)>.502029522841\).
For parallel answers the earlier singleton derivative
margin exceeds 40. Debit .002002, \(56\mu2^{-23}\),
\(2^{-60}\) for input and proof guard and \(2^{-260}\)
for digits. The result exceeds **.500027405556**.
The pinned laws need their own argument for any
information lower bound.

Use 7,340,032 labels and up to 1,548,608,600 input bytes.
Reserve 75 days, 4,700 seconds per real start, .0010003
per label, 2,444,125.94 projected T4 seconds plus a CPU
second per primary and 2,555,016.36 for independent
replay. Use the same remainder guard and bases 3 and 6.
The one-primary residual 19,018,314.47 seconds permits
826,883.24 per unit at 23 units versus 704,382.02
at 27. At two primaries, 16,574,187.53 seconds permit
753,372.16 per unit at 22 versus 720,616.85 at 23.
These compare a fee per entire reply proportional to
period. The new operands charge changes of input, CRT,
transfer, evaluation, decoding, records and overruns to
that residual. Each predicate may be written as a union
of index residue classes and implemented by substituting
an affine progression into the unary. Even one class
with a few thousand as stride leaves exponentially
many terms. The change in period is not a measured
speedup.

### Verification

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_local_gates.py
~~~

The [replay](prime_norm_window_local_gates.py) checked
5,868 laws per norm through 251, including 528,104
signed and 527,984 Gaussian coordinate visits through
127. Direct CRT agreed on 42 words. On 88 genuinely
guarded small blocks, 208 cyclic products, 838 site
classifications and 352 label parities agreed, including
90 labels with multiple representations. The wrong residue
changed 169 site results. There were 53,136 safe quotient
tests, 2,400 wrap defects and 480,768 Lucas comparisons.
An independent researcher verified the simple pinned
masks, the density improvement and the endpoint correction.
Four parent runs including the small search used 4.77 CPU
and 4.89 summed wall seconds, peak RSS 22,331,392 bytes.
A next test uses every wheel prime for the single-target
projections and counts all remaining aliases in expectation.
