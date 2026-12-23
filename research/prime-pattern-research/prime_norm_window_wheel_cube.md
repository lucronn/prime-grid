# Two additive cubes with a 23-bit transcript

## Protocol · 2026-12-20

Use the fixed passing lower residue and
\(J=2^{173058889}-1\) of the
[short-orbit sampler](prime_norm_window_wheel_orbits.md).
Each arm has \(2^{22}\) labels at an independent
offset plus a binary subset sum of 22 independent
uniform shifts modulo \(J\). Ask the first arm's
parity, then the address XOR of that arm when odd
or the second arm otherwise. Require a single
guarded deterministic proof and independent replay.
No upper strikes or earlier exclusions.

Bound singleton probability by the first four
factorial moments. Show that every triple gives
independent lifts and that the exceptional quadruples
are exactly the planar parallelograms. Check all
small cube ranks and the exceptional count over odd
composite periods, including a determinant-two
negative control at even modulus. Bound even parity
by three moments. Compare independent arms with
sharing 21 of the 22 slopes. For that sharing, fix
the common slopes and treat the two halves of an
arm as independent shifts of one 21-cube. Try all
22 shared directions if the argument permits.

Check exact inversion and generation of both replies
on complete tiny tapes, duplicate vertices, opposite
shift signs, finite candidate counts and the physical
seed, digit, guard and power charges. Price forming
the product of shift pairs and each address omission
before assigning any savings. Compare 21 and 22
address bits. Require a net .50 conditional floor.
Use tiny arithmetic on one low-priority local thread,
without production candidates, labels for training,
predictive holdouts, GPU or cloud work.

### Full sharing before the first replay

Try sharing every direction and retaining two independent
offsets. At fixed slopes write \(s,o,t,g\) for singleton,
odd, second binomial and third binomial moments of a single
arm over its offset. Use \(o\le\mu-2t+4g\). Bound the
covariances with \(s\) via the variance of the conditional
pair and triple moments. In the two-triple calculation,
classify the four difference rows by the linear span of
their coordinate columns in dimension four. For each
rank-deficient span bound the number of possible columns
including multiplicity. Check the low ranks by literal
enumeration in tiny cubes. Seek .50 after all debits with
only 24 independent period words and one common product.

### Seed compression before the first replay

Generate the common shifts as 22 linear combinations of
five independent uniform period words. Draw the \(22\times5\)
coefficients independently from 64-bit words. Keep the
two offsets independent. Check losses in every needed
joint moment by exposing pivot rows over each prime
divisor of the period. Charge successive rank failures
against the number of independent surviving flags. Require
less than \(10^{-7}\) relative inflation of the rank-based
upper bounds, including the six-position calculation.
Check conditional second moments on exact tiny tapes and
the projection rank bounds at a small composite modulus.

### Four slope words after the first check

The five-word bound clears .51. For four slope words
retain separate inflation factors at ranks one through
four. Condition on all nonpivot coefficient rows, invert
the pivot matrix locally, and expose the independent
translated rows of that matrix in sequence. At exponent
one use the least-divisor progression and a finite
harmonic bound. Charge the larger inflation only to
the two-triple variance. Also check the three-moment
upper bound on any prime in two smaller arms.

## Result

**One parity and one 22-bit address suffice** for a
conditional floor of **.518333365770** with independent
arms. Sharing all directions gives **.512646745032**
and a single product of 22 two-term shifts. A compressed
sampler using only six independent period words gives
**.505153966269** with that same product structure.
The explicit scalar reader still needs the underlying
norm parities or their transform. No calendar gain is
assigned to their acquisition.

| Construction | Period words | Random bytes | Net floor | Seconds left |
|---|---:|---:|---:|---:|
| Independent | 46 | 995,088,652 | .518333365770 | 19,853,769.37 |
| 21 directions shared | 25 | 540,809,050 | .505743392621 | 19,952,469.37 |
| All 22 shared | 24 | 519,176,688 | .512646745032 | 19,957,169.37 |
| Five generator words and two offsets | 7 | 151,427,414 | .512646745024 | 20,037,069.37 |
| Four generator words and two offsets | 6 | 129,794,876 | .505153966269 | 20,041,769.37 |

These are lower bounds for different samplers and
certificates. They assume Dirichlet GRH and timely correct
answers. The seconds include the sensitivity of 4,700
seconds per period word and exclude the unmeasured reader.

### Population and replies

Use \(P\) the product of primes from 5 through \(2^{25}\),
\(m=173058889,\ J=2^m-1,\ D=2^{110730965},
X=2^{332192808}\). Fix **any** passing \(c<P\) and use
\[
 N(r)=X+1+D(3+18(c+Pr)),\qquad 0\le r<J.
\]
The [period bounds](prime_norm_window_wheel_orbits.md)
give \(2^{221461804}<PJ<2^{221461807}\). The
[conditional progression proof](prime_norm_window_wheel_conditional.md)
uses modulus \(18DP\), upper endpoint below \(2X\)
and \(J>2^{173058888}\), giving
\[
 p_-=(1-10^{-6})13404079617/10^{17}
 \ \le p\le
 p_+=(1+10^{-6})13404080092/10^{17}.
\]
Here \(p\) is the actual fraction of primes in the
fixed class, with over \(2^{173058864}\) prime lifts
under that hypothesis. Only the prime and false-mark
estimates are needed. No occupancy approximation,
upper-wheel strikes or old search exclusions enter.

Write \(d=22,\ n=2^d\). Each arm has an independent
uniform offset \(v\bmod J\) and labels indexed by
\[
     r_x=(v+\textstyle\sum_{j=1}^d x_j w_j)\bmod J,
                   \qquad x\in\{0,1\}^d .
\]
First take all \(w_j\) independent uniform modulo \(J\).
Retain every repeated label and repeated shift. A mark
is the parity of all signed sites at the corresponding
integer level. Ask whether the number of marks on A
is odd. If so ask for the bitwise XOR of the marked
vertices on A, otherwise on B. A singleton on the
selected arm recovers its exact vertex including zero.
When B is empty the zero guess still costs a full
proof. Couple to prime-only marks, charging every
odd composite in the final union.

### The first four moments

Trial division verifies \(m\) prime. Every prime divisor
of \(J\) has order \(m\) for 2 and is \(1\bmod 2m\).
No assertion of primality of \(J\) is needed.
Subtract the first point in each arm from the others.
For up to four independent difference rows some
nonzero minor has absolute value at most 16 by Hadamard,
hence is a unit modulo \(J\). Each such set of rows
and one offset per occupied arm gives independent
uniform lifts by solving on the pivot coordinates.
Equivalently the same map is onto at every prime power
in \(J\), including repeated ones.

Any three distinct vertices are affinely independent.
Reflect coordinates to send one to zero. Two distinct
nonzero binary vectors are linearly independent and
have a minor of determinant \(\pm1\). For four points,
a dependent fourth in their plane gives a parallelogram.
Indeed after reflection write the other two vectors
as \(u,v\). At least two of the coordinate types
\(10,01,11\) occur. If all three occur, the only
binary combinations are \(0,u,v\). With just two
types there are exactly four, with opposite vertices
summing to the same vector. Reflection preserves the
relation. A nonplanar quartet can have determinant
two, which would be a problem at an even modulus.

For \(a+b=c+d'\) there are six choices per binary
coordinate. Remove the two trivial pairings with
their overlap, and divide by eight orderings, giving
\[
        D_d=(6^d-2\cdot4^d+2^d)/8
                =16,448,314,934,296,576\quad(d=22).
\]
Each exceptional quartet costs at most \(p^3\).
With \(K\) the prime count in one arm write
\(\mu=np,\ T_2=\binom n2p^2,\ T_3=\binom n3p^3\), and
\(T_4=\binom n4p^4+D_d p^3\). The first three binomial
moments are exact and the fourth is at most \(T_4\).
The singleton and even probabilities obey
\[
 S\ge\mu-2T_2+3T_3-4T_4,\qquad
 E\ge1-\mu+2T_2-4T_3 .
\]
For the first use the alternating expansion of
\(K(1-1)^{K-1}\) through order four. For the second
the polynomial \(1-K+2\binom K2-4\binom K3\) agrees
through three and is negative thereafter.
Outward substitution gives \(S>.31817003975\) and
\(E>.63540068136\), hence gross credit \(S(1+E)\)
with independent arms.

With 21 common directions condition on these slopes.
Within each arm its two halves are independent
translations because the offset and the remaining
direction are independent uniform words. The half
odd probability is at most \(\mu/2<1/2\) by its mean.
Thus the conditional whole-arm even probability is at
least \(1-\mu+\mu^2/2\). The two arms are independent
given these slopes, so the gross bound is
\(S(2-\mu+\mu^2/2)\).

Two arms with only 21 address bits have an
any-prime ceiling below **.433786913** in the
uncompressed constructions. The union of their
\(2^{22}\) positions is three-wise independent:
two in one arm and a third in the other use the
independent offsets. Apply the first three terms
of inclusion-exclusion to that entire population.
This ceiling is specific to these smaller arms.

### Sharing all 22 directions

Fix the common directions. Let \(s,o\) be conditional
singleton and odd probabilities over a uniform offset.
Let \(t,g,h\) be the conditional second, third and
fourth binomial moments. The conditional first moment
is always \(\mu\). The two offsets are independent,
so exact singleton credit is now \(\mathbb E[s(2-o)]\).
The inequalities
\[
 o\le\mu-2t+4g,\qquad
 \mu-2t+3g-4h\le s\le\mu-2t+3g
\]
give the lower bound
\[
 S(2-\mu+2\mathbb E t-4\mathbb E g)
         -\sigma_s(2\sigma_t+4\sigma_g).                 \tag{1}
\]
Here \(\sigma\) denotes standard deviation over the
common slopes and \(S=\mathbb E s\). For a tighter
bound multiply the upper inequality for \(s\) by
\(s\), average, and subtract \(S^2\). This gives
\[
 \sigma_s^2\le4 S\,\mathbb E h
             +(2\sigma_t+3\sigma_g)\sigma_s .            \tag{2}
\]
In the first term use \(S\le\mu-2\mathbb E t+3\mathbb E g\).
Take the positive quadratic root. Even using
\(\sigma_s\le\mu/2\) directly gives .50276443 net for
uncompressed shared directions.

To bound \(\mathbb E t^2\), take one unordered pair
in each of two independent translates of these slopes.
All four flags are independent unless their two edge
directions are proportional, necessarily equal up to
sign. There are \((6^d-4^d)/2\) such ordered choices of
unordered pairs, from equal directed differences and
removal of zero. Thus
\[
       \sigma_t^2\le (6^d-4^d)p^3/2 .
\]

For \(\mathbb E g^2\) take an ordered triple in each
translate. Subtract the first vertex in each. The
four difference rows have columns drawn from two
copies of the weighted alphabet
\[
 \mathcal V=\{0,\pm(1,0),\pm(0,1),\pm(1,1)\}
\]
with weight two at zero and one elsewhere. Each
half has rank two. Rank four gives all six independent
flags. For rank three, an integer primitive normal
to a spanning triple of columns has entries at most
five in absolute value by the \(3\times3\) minors.
Both halves of the normal are nonzero. Counting the
weighted columns orthogonal to each such normal up
to sign gives 18 normals with 24 choices and at most
16 choices for every other one. For rank two, the
second half is a linear function of the first.
Both projected bases have determinant \(\pm1\), so
the graph matrix has determinant \(\pm1\) and entries
at most two. Exactly 12 matrices have 10 column choices
and every other one has at most eight. These small
finite counts are verified in the replay.

Consequently for the ordered triple pairs the two
exceptional counts are bounded by
\[
    A_3=18\cdot24^d+11^4 16^d,\qquad
    A_2=12\cdot10^d+5^4 8^d.
\]
Counting the same exceptional configuration more than
once is harmless. Each arm's triple admits six orders,
giving
\[
       \sigma_g^2\le(A_3p^5+A_2p^4)/36.
\]
At the physical size this yields
\(\sigma_t<.012589,\ \sigma_g<.007552,
\sigma_s<.102675\). The shared result in the table uses
the unrounded rational bounds with upward square roots.

### Four or five period words for all slopes

Choose \(b=4\) or 5 independent uniform period words
\(U_\ell\). Independently draw a \(22\times b\) array
\(C\) of uniform unsigned 64-bit integers and set
\(w_j=\sum_\ell C_{j\ell}U_\ell\bmod J\). Retain two
independent full offsets. This retains one shared
product. The moment calculation averages over fresh
coefficients as well as the period words.

For \(r\le4\) independent difference rows let \(H\)
be their matrix. At a prime \(\ell\mid J\) take a
unit pivot block of \(H\), condition on the nonpivot
rows of \(C\), and multiply \(HC\) on the left by
the inverse block. This leaves an \(r\times b\) array
of independent entries plus fixed translations modulo
\(\ell\), each atom at most \(1/\ell+2^{-64}\).
Exposing rows in sequence, failure at the \(i\)th
row imposes at least \(b-i+1\) coordinates, by
pivoting the preceding row space. Full rank modulo
every prime gives surjectivity modulo every prime
power and then \(J\), allowing the pivot sets to vary.

Put \(D_j=\sum_{\ell\mid J,\ \ell\ {\rm prime}}
(1/\ell+2^{-64})^j\). There are fewer than
\(2^{23}\) primes since \(2m+1>2^{28}\) and
\(m<28\cdot2^{23}\). Their distinct positions in
\(1+2m\mathbb N\) give
\[
 D_1\le17/(2m)+2^{23-64},\qquad
 D_j\le 2^j/(2m)^j+2^{j-1+23-64j}\quad(j\ge2)
\]
using \(1+23\log2<17\) and \(\zeta(j)<2\) for
\(j\ge2\). Write \(F_i=\sum_{j=b-i+1}^b D_j\).
For \(r\) underlying independent rows and \(a\)
occupied arms, a good projection allows the upper
\(p^{r+a}\) by keeping the independent flags.
On the first failure at depth \(i\), at least the
previous \(i-1\) differences still give independent
flags together with the offsets. This event depends
only on \(C\) and costs at most \(F_i p^{a+i-1}\).
Thus the upper is \(p^{r+a}(1+\epsilon_r)\) with
\[
          \epsilon_r=\sum_{i=1}^r F_i/p_-^{r-i+1}.
\]
When all the original flags are independent, the
lower \(p^{r+a}(1-\epsilon_r)\) follows by retaining
just good projections. No conditional independence
is asserted at a failed projection.

For five generators all four inflation factors are
below \(2.604\cdot10^{-10}\). For four the bounds
are \(8.318\cdot10^{-27},1.502\cdot10^{-18},
2.604\cdot10^{-10},.368374\). The largest enters
only in the two-triple variance. Use \(1\pm\epsilon_1\)
on \(T_2\), \(1\pm\epsilon_2\) on \(T_3\), and
\(1+\epsilon_3,1+\epsilon_2\) on the two fourth
terms. In the variance bounds above multiply the
exceptional terms by \(1+\epsilon_r\) for the
appropriate difference rank. Additionally charge
\((\epsilon_2+2\epsilon_1)T_2^2\) and
\((\epsilon_4+2\epsilon_2)T_3^2\) respectively
for the generic products minus the squared means.
This gives \(\sigma_g<.019498,\ \sigma_s<.127748\)
for four words. Equations (1) and (2) then give
the six-word net in the table.

### Reader and cost

Let \(C(Z)=\sum_{r=0}^{J-1} m_r Z^r\) be the binary
tape of ordinary signed norm parities on the progression.
Use \(Z^J=1\) and
\[
  P(Z)=\prod_j(1+Z^{-w_j}),\qquad
  P_j(Z)=P(Z)+\prod_{i\ne j}(1+Z^{-w_i}).
\]
Here \(P(Z)\) is a polynomial distinct from the integer
wheel \(P\). Take the constant coefficient of
\(C(Z)Z^{-v_A}P(Z)\) for the first bit. For the chosen
offset use the 22 analogous coefficients with \(P_j\).
The sum of the full and omitted products retains
precisely the addresses with bit \(j\) set. The
ordinary tape or an explicit annulus restriction is
necessary before applying this cyclic identity.

At one phase, given the shift powers, the full product
and all omissions require 21 multiplications for
suffixes including the total, 20 for prefixes and 20
for interior combinations, **61 multiplications**
plus binary additions. This works even if a factor
vanishes. For the four-generator draw, given the four
generator phases, 252 repeated squarings and at most
5,632 multiplications form all 22 shift powers by
the small coefficients. Offset powers, the actual
spectrum and its accumulation must also be obtained.
Expanding all arms separately would instead require
8,388,608 tape lookups, including repeated positions.
Even just representing the full uncompressed tape
requires \(J\) bits. Neither this tape nor a cheap
scalar evaluator has been constructed.

Sample each period word from \(m\) bits and abort on
the single all-ones value. This is exactly uniform
on success and charges at most \(46\cdot2^{-m}\).
The six-word draw uses 704 small coefficient bytes
and at most 237,956,048 64-bit multiply-add updates
for linear combinations before carry propagation
and Mersenne folding. One high-to-low fold and one
conditional subtraction suffice after each reduced
word accumulation since the argument is below
\(2^{64}(J-1)+1\). The table counts separate byte
padding per period word, with a fixed lower residue
and no new entropy for that residue.

Deduct .002002 for execution, \(2n(13404080092/
10^{17})2^{-23}\) for all false marks, \(2^{-60}\)
for guard and seed, and \(2^{-259}\) for proof digits.
Use the [fixed-residue Hamming bound](prime_norm_window_wheel_conditional.md)
with the original caps since \(\lfloor\log_2 J\rfloor+
\operatorname{bits}P\le221461806\). The guard still
visits one more than a whole number of periods at
most, costing \(2^{-86}(1+2^{110730964}/J)\)
per rank. Charge 332,192,807 squares and 110,909,660
small products per ladder. The deterministic base-3
proof and independent base-6 replay take a projected
4,999,238.50134 T4 seconds plus one CPU second. Reserve
75 days and .0010003 seconds per position. After the
setup sensitivity the residual in the table must pay
for all generation, acquisition, transfers, decoding,
records and overruns. No gain in physical discovery
time has been measured.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_cube.py
~~~

The [replay](prime_norm_window_wheel_cube.py) checked the
planar count through dimension four. Reducing modulo
two lost rank in 42 quartets. In dimension three the
3,136 paired triples split into 304 of rank two and
2,832 of rank three. The tiny coefficient projection
checked 4,096 matrices modulo 35, with 256 first-row
failures, 1,168 failures through two rows and five
distinct image checks. Complete signed tapes at
periods 5 and 15 gave 4,000 arm replies and 53,750
paired replies, including 7,420 credited zero addresses.
Reversing the shifts changed 1,420 parity replies.
All prefix and suffix products matched direct omissions.

Three low-priority local runs used .37 CPU and .53
summed wall seconds, peak RSS 17,858,560 bytes. No
production candidates, GPU, cloud or fitted features.
Independent review of the concentration bounds remains
open. The next test is to evaluate the common product
and omissions against a structured representation of
the actual signed tape without expanding its entries.
