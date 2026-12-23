# Independent attempts on one rectangular product

## Registered test · 2026-12-19

Can several attempts reuse both complete unary inputs,
the period and the product? Start from the
[low anchor](prime_row_origin.md) with \(H=332192840\)
and the same uniform integer slope law, now with
\(l=2^{21}-1\) and \(h=l-1\). Use all odd primes
through \(2^{21}\) and the first \(h\) primes two
modulo three above it. Assign them in increasing
order to the upper positions \(l,\ldots,2l-2\).
Use the largest allowed anchor to clip both unaries,
with no lower boundary. Share one uniform slope for
every read, drawing anchors independently at that
slope. Reject bad valuations by resampling the
anchor only, with at most 64 proposals per address.
Require exactness of one common rectangle even when
the anchors differ. Price the full setup and reader.

Compare these predeclared schedules. Stop at the
first nonzero response and make at most one proof
and independent replay. Charge failure if a wrong
answer consumes the attempt.

* Three reads of the first and third power sums
  in degree 21, recovering one or two marked labels.
* Four reads of just the first power sum, with
  credit only for a singleton at the decisive read.
* Drop one read in each case. Require a net lower
  bound above half including all losses, with
  dependence through the common slope retained.
  Use a uniform marginal interval and the averaged
  pair bound, counting a successful read only if
  every earlier row is empty. Debit ordinary extra
  marks even on later unused attempts.

Before generating any physical anchors, run a
segmented sieve through the last guard, with a hard
limit of \(2^{27}\). Enclose the wheel bit widths,
prime densities and reciprocal sums by integer
rounding. Check the original wheel prefix against
the earlier census. Require sufficient proof distance.
Check field orders, actual quotient residues, both
decoders, the four- and three-read stopping rule,
and a forced pair misread on small words. Compare
a miniature shared clipped product against direct
positive norms at every accepted anchor and at
more than one slope. Omit the guard rejection
and shorten the common rectangle as adverse tests.
Bound all physical scans analytically. Do not
perform a production coefficient evaluation.

## Actual wheel and available labels

Keep \(k=166096420,\ X=2^{2k},\ K=2^{k+400},\
J=K/2^{32}\). Write \(B=2^{21},\ l=B-1,\ h=l-1\).
Let \(W_0\) be the odd primorial through \(B\).
Assign the next \(h\) inert primes \(p=2\bmod3\)
in increasing order to \(g=l,\ldots,2l-2\).
Every \(p_g>g\) by induction. Thus a guard never
strikes an interior index, even though the first
guard primes are smaller than the largest index
in the spill. Write \(P=\prod_g p_g,\ W=W_0P\).
The [segmented sieve](prime_row_wheel.c) gave

| Item | Value |
|---|---:|
| Old prefix, primes including two and odd product bits | 82,025 and 1,510,927 |
| New base, primes including two and odd product bits | 155,611 and 3,023,362 |
| Guard count, first and last | 2,097,150, 2,097,257 and 74,183,609 |
| Bits of \(P,W\) | 52,002,504 and 55,025,866 |
| Lower numerator for \(2W/\varphi(2W)\) | 2,084,512,067,484,625,438 |
| Upper numerator for \(2W/\varphi(2W)\) | 2,084,512,067,486,969,844 |
| Upper numerator for \(\sum_g 1/p_g\) | 7,894,098,153,491,445 |
| Lower numerator for \(\eta=\prod_g(1-1/p_g)\) | 64,580,537,598,053,296 |

The last four rows use denominator \(2^{56}\).
The sieve marks odd composites starting at the
larger of the prime square and the first odd multiple
in each block. The width bounds keep two mantissas,
shifting both outward together whenever the product
would reach 63 bits. A common leading position at the
end certifies the bit length. The arithmetic uses
128-bit intermediates.

Put \(\ell=55026323,\ d=k-\ell=111070097,\
D=2^d,\ m=2DW\). Use \(A_0,t,L\) of the
[one-sided construction](prime_row_origin.md)
with the new \(l,W_0,W,P\). Thus \(A_0\) lies
just above \(X/2^{27}\), equals \(g\bmod p_g\)
and has the prescribed proof residues, while
\(t=0\bmod 2DW_0,\ t=1\bmod P\). Draw once
\[
 \Delta\in[L,L+J),\quad L=\lfloor255X/(256lm)\rfloor,
                 \qquad s=m\Delta-t .
\]
At this fixed slope draw independent \(a\in[0,K)\)
until \(A=A_0+ma\) passes the [single gcd check](prime_row_guard_price.md).
Repeat for each requested address, retaining the same
slope on all rejections. Give each address its own
64-proposal cap. Let \(A_{\max}=A_0+m(K-1)\).
Then \(A_{\max}<X/2^{26},\ s>X/2^{22}\), and
\(b_*=(l-1)s+A_{\max}<511X/512\).
The label interval and proof apply as before.
At every slope each slot has more than \(2^{k+374}\)
distinct accepted proof-ready prime anchors under
Dirichlet GRH. Since \(A_{\max}<s\), distinct
anchors also have disjoint sets of labels. Sampling
with replacement can repeat an anchor.

## One fixed product

Use positive odd \(x,y\) with \(3\nmid x,\ y=\pm3\bmod16\).
Define, with \(R=s/96\),
\[
 F(z)=\sum_{4x^2\le b_*}z^{(4x^2-4)/96},\qquad
 G(z)=\sum_{3y^2\le b_*}z^{(3y^2-27)/96}.
\]
Both depend on the slope and the fixed design alone.
For either public polynomial \(g_*\) below, form the
binary product modulo \(g_*(z^R)\). Read the word at
\(r=(A-31)/96\) using positions \(r+jR\) up to the
degree of \(g_*\) exclusive. A contributing term
has \(4x^2+3y^2=A+is\), with \(i\ge0\) by positivity.
Since \(2b_*<(2l-1)s\), it has \(i\le2l-2\).
Every index above the desired row is an accepted
guard with no representation. Every true pair has
both terms at most \(b_*\) and satisfies the unary
restrictions. Consequently each read gives exactly
\[
              \sum_{i<l} f(A+is)T^i\bmod g_*(T).
\]
This keeps the full square rectangle over all
admissible anchors. Clipping at the first anchor
would change later reads.

Take \(\beta=T\bmod(T^{21}+T^2+1)\). Its order
is \(l=7^2\cdot127\cdot337\), checked by the
[replay](prime_row_shared.py). The two allowed
polynomials, low coefficient least significant, are

| Capacity | \(g_*\) | Read |
|---:|---:|---|
| 1 | 0x200005 | \(S_1\) |
| 2 | 0x40810014291 | \(S_1,S_3\) |

Here \(S_j\) sums \(\beta^{ij}\) over marked indices.
The second polynomial is the product of the distinct
degree-21 minimal polynomials at \(\beta,\beta^3\).
For a nonzero singleton the field symbol identifies
its unique position. For a pair of distinct symbols
\(x,y\), the nonzero sum and
\(xy=(S_3+S_1^3)/S_1\) give a quadratic with those
two roots. The [existing decoder](theta_decode.py)
checks the answer and recovers each exponent with a
table of 1,449 powers and at most 1,449 giant steps.
Every first nonzero word consumes the opportunity,
including an undecodable one. A spurious decoded
candidate must still pass the rigorous proof.

**Size check.** For exact recovery of every support
through size two by fixed binary XOR tags, 42 bits
are necessary. Adjoin the zero vector to the
\(l\) tags to form a set of \(m_0=2^{21}\) vectors.
All unordered sums of two distinct vectors are
distinct. Any sum of three distinct vectors lies
outside this set, and two different triples with
the same sum are disjoint. In 41 bits this would
require
\[
 \binom{m_0}3\le(2^{41}-m_0)\lfloor m_0/3\rfloor
                    =m_0(m_0-2)^2/6,
\]
impossible since \(m_0=2\bmod3\). A singleton
plus the empty case already requires 21 bits.
This concerns exact support recovery, with no
such claim for finding just one prime index.

## Stopping law with a common slope

Assume Dirichlet GRH. At each slope the accepted
anchor law is uniform on the passing anchors. Its
acceptance probability \(e_\Delta\) lies within
\(P/K<2^{-300}\) of \(\eta\). Write \(a_*\)
for the tabulated lower survival ratio less
\(2^{-300}\), and \(\sigma\) for the reciprocal
sum upper. Use \(Z\) for the genuine prime count
and \(C_\Delta=E[Z(Z-1)\mid\Delta,\mathrm{accepted}]\).
With \(\rho=m/(\varphi(m)\log X),\ \mu=l\rho\), set
\[
 \begin{aligned}
 u&=\mu_-(1-\sigma^6/(720a_*)-2^{-180}),\\
 v&=\mu_+\left[\frac H{H-27}
                 (1+\sigma^5/(120a_*))+2^{-180}\right],\\
 c&=\mu_+^2\left[\left(\frac H{H-27}\right)^2
                 (1+\sigma^5/(120a_*))+2^{-180}\right].
 \end{aligned}
\]
Use the respective lower and upper wheel ratios
and the directed logarithm bounds in the replay.
The [guarded pair calculation](prime_row_guard.md)
now has gap multiplier one because \(j-i<B\).
For the **uniform** upper marginal use inclusion
and exclusion through four failed guard tests, with
the same \(H-27\) lower logarithm as in the pair
upper. For the lower marginal use five failures.
The per-slope statements give
\(u\le E[Z\mid\Delta,\mathrm{accepted}]\le v\).
For the pair upper first divide each nonnegative
joint numerator by \(a_*\le e_\Delta\), then average
over the raw uniform slope. The earlier interval
argument gives \(E_\Delta C_\Delta\le c\).
The endpoint charges summed over guard subsets
remain below \(2^{-260},2^{-250}\) before the
relative allowances. Numerically
\[
 u>.2634745239,\quad v<.2634745848,\quad
 c<.0694188467,\quad a_*>.89623499 .
\]

At fixed slope the successive accepted anchor
draws are independent. This is true even when
two realized addresses coincide. For capacity
\(t=1,2\) the pointwise inequality
\([1\le Z\le t]\ge Z-Z(Z-1)/t\) gives a
probability at least \(\max(0,u-C_\Delta/t)\).
Every earlier anchor is empty of primes with
probability at least \(1-v\). These success
events for different decisive reads are disjoint.
Average **after** using the uniform empty-row
bound. For \(q\) reads the resulting floor is
\[
       (u-c/t)\sum_{j=0}^{q-1}(1-v)^j
              -q\varepsilon-.002002-2^{-60}.
\]
Here \(\varepsilon<1.401804\cdot10^{-7}\) is
the [ordinary mark allowance](prime_row_origin.md)
per accepted address with cutoff \(2^{21}\).
The cap and distance losses are below \(2^{-200}\)
and \(2^{-1000000}\) respectively across all four
reads. Couple to the unlimited rejection sampler
until a cap is exceeded. Use zero prior exclusions
and a single execution debit for the entire run.
The number of primes in a fixed row has no assumed
independence law.

| Bits per address | Reads | Net conditional lower, rounded down |
|---:|---:|---:|
| 21 | 3 | .44024951 |
| 21 | 4 | **.51778290** |
| 42 | 2 | .39525413 |
| 42 | 3 | **.51935212** |

These are sufficient bounds given a correct
affordable product reader. A lower bound below
half for a shorter schedule is inconclusive.
An independent researcher obtained .51772 and
.51931 with coarser arithmetic on the two
passing schedules.

## What the shared product saves and what still costs too much

One common product removes the separate lower and
upper clips for each anchor. The decoder needs at
most 84 or 126 returned bits, respectively. Even
a list of just the nonzero input or output positions
would still be excessive for this construction.

**Inputs.** Consider only the local projections for
the first slot, which at every odd wheel prime has
a fixed nonzero target. For either coordinate and
\(p\ge5\) at least \((p-1)/2\) residues occur by
the [conic count](prime_cache_compat.md). This
includes the new guard primes since \(p_g>g\).
The product of the admitted fractions is greater
than \(2^{-2252759}(3/29)>2^{-2252763}\) because
the total wheel ratio is below 29. At two and three
the fractions are \(1/3\) for the first coordinate
and \(1/8\) for the second, including the restrictions
for normalization by 96. Both coordinate ranges
extend beyond \(2^{k-2}\). The CRT endpoint error
is at most \(16W\) per input. Thus even the
projections at every wheel prime for this one slot
leave more than \(2^{k-2252769}\) terms on each
side. This statement allows the necessary local
tests at individual primes. It does not impose
joint compatibility at the full stride.

Two different first coordinates with the same
residue of their exponents modulo \(R\) satisfy
\(4(x'-x)(x'+x)=as\) with \(0<a<l\) after ordering.
The second coordinate has the identical argument
with three in place of four. Each lag permits at
most \(16X^{1/3}\) pairs by the [divisor bound](prime_row_cancel.md).
Removing every repeated coordinate costs fewer
than \(2^{110730973}\) terms on each side. Each
remaining isolated residue carries a single nonzero
power of \(T\). Hence **more than \(2^{163843650}\)**
residues per input survive even the binary folding.
At one bit per residue and 320 decimal GB/s this
costs over \(2^{163843583}\) years.

**Outputs.** At slope \(\Delta\) let \(q_\Delta\)
be the fraction of accepted anchors with exactly
one prime and no ordinary extra mark. If it is below
.1 then \(C_\Delta\) plus the conditional extra-mark
rate exceeds \(u-.1\). By Markov,
\[
 \Pr_\Delta(q_\Delta<.1)\le(c+\varepsilon)/(u-.1)<.425 .
\]
On the complement, more than \(.1a_* K>2^{k+396}\)
distinct product addresses actually have a nonzero
word under either plan. Their addresses are distinct
because \(A<s\). Thus a full precomputed list of
nonzero answers also fails the budget on over .575
of slopes under these assumptions. This leaves open
a method targeting just the three or four sampled
residues. With \(R=s/96\) even the smaller dense
binary quotient has \(21R>2^{332192815}\) positions.

## Prices and replay

Each primary and signed proof replay has at most
553,315,579 squares and 774,438,321 linear operations.
With the same projected T4 prices as the five strips,
75 days reserve, two setup hours and 12–60 seconds
for proof inputs, **16,096,586–17,645,511 seconds**
remain. The slow endpoint permits at most 4,024,146
seconds per singleton read or 5,365,528 per pair
read on average before further charges. One slope
and the capped draws consume at most 5,335,860,339
or 4,007,085,779 random bytes respectively when
packed together. Stream the draws. A fixed list of
the guards fits in 8 MiB at 32 bits per prime.
The common CRT check modulo \(P^2\) uses at most
104,005,008 bits. Charge full products, CRT,
inversions, dense anchor and step generation,
rejections, memory, validation, decoding and any
proof-input overruns to the remaining time.
The wheel census measures the small prime sieve
and directed totals, excluding the actual CRT and
the reader.

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror prime_row_wheel.c -o /tmp/prime_row_wheel
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_row_shared.py /tmp/prime_row_wheel
~~~

The field checks recovered all 10 singleton-or-empty
and 46 pair-or-smaller controls. All 36 pairs changed
into a wrong singleton with the smaller quotient.
The 16 miniature products used three interior slots
and two upper guards at 11 and 17. At all 109 accepted
addresses the actual full products agreed with direct
norm counts. Five of 19 rejected addresses had a
wrong word if used. Shortening the rectangle changed
19 accepted words. In degree three all 50,625 ordered
four-read tuples and 3,375 three-read tuples over
the 15 small supports passed the stated success
implication, including repeated inputs. There were
14,464 and 2,410 tuples in the two guaranteed events.
