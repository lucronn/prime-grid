# Finding a prime's position with short sums after the early sieve

## Protocol · December 20, 2026

Can a bounded number of additive norm replies recover the
[bit stream's](prime_norm_window_wheel_partial.md) full two-hit
credit on the same [shared inputs](prime_norm_window_wheel_offsetmask.md)?
Require at most \(32K\) total positions including every second
read and at most one guarded primary and independent replay.
Keep the earlier wheel, 36-bit sieve, subset law, repeat charge
and every physical price. The underlying norm service is unknown.
Compare \(K=113818\) with 113817 and with the earlier singleton
cap 115728. Also check the best cell after halving the pair
penalty over the original grid of 16 to 256 panels, 25 to 40
sieve bits and all nine paddings. Recompute total work at the
old matched quote. Do not infer a physical saving from word
size, algebraic product count or a conditional calendar.

1. Try one word with low 18 bits holding the sum of slot
   numbers and high 18 bits holding the sum of their squares
   reduced individually modulo 131071. Use zero for a missing
   member of a pair. Check a second code using the cyclic
   Sidon construction in 35 bits. Prove a bit lower bound for
   a single additive response even when either member suffices.
   Test a degree-eight polynomial with roots \(0,2,4,\ldots,128\)
   normalized at one. Aim for 36 usable bits at three products
   of variable values. Match two monic quartics with equal
   cubic and consecutive quadratic coefficients up to a
   quadratic correction. Prove the precision limit by interpolation.
2. Keep the earlier 20-bit polynomial, local odd addresses,
   and use a second sum on only one representative from all
   but one possible pair on the first nonzero even reply.
   Test the recursive split proposed during review. Spend
   unused later positions on the second read. Recursively
   reserve the last third on the last panel only. Close with
   a Sidon word on at most 468 positions using 479 and 13.
   Require at most 37 replies. Challenge this with unequal
   blocks and truncations, bad indices, triples and repeats.
3. Try the [two-product quartic](prime_norm_window_wheel_repack.md)
   at ten bits instead. Try 512 consecutive positive addresses
   per block. Include singleton possibilities in each matching.
   Split the final incomplete budget until two positions remain.
   Require fewer than 7,200 replies. Test a 513th position.
   Include a one-product three-bit control with four addresses.
   For every version debit 1 µs per position touched for
   addressing, an additional 1 µs per slot of the largest block
   for decoding, 1 µs per public tag for construction, all
   transfers at 320 GB/s, and one second per reply. Report
   sensitivity to reply cost and the maximum tolerable all-in
   per-position price. Treat these extra prices as projections.
4. Independently check the small and large codes on disjoint
   ranges, full small matchings, miniature padded lists and
   every zero, singleton and pair on small multi-panel draws.
   Check the weighted continuation by exact finite mixtures,
   including cases that break a marginal stopping rule. Use
   direct positive norm counts, trial primality and square
   labels on disjoint ranges with identical sieves. Check
   symbolic identities on signed inputs, powers beyond the
   precision and a counterexample at the next bit. All work
   on one low-priority M4 thread. No GPU, cloud, fitting or
   production candidate labels.

### Refinement after the grid

The first replay found a 16-panel optimum with 228,724
positions per panel. I priced that panel as a single
35- or 36-bit reply in the initial diagnostic. The tested
codes have a smaller address domain. Split each such panel
between two disjoint words of at most 114,362 slots and pay
for both even on a miss. Keep the original whole-panel
two-hit credit. For the 20-bit comparator use odd terminal
tags even in the last block. Test the actual terminal
decoder and cap boundaries explicitly. Require independent
reconstruction of the 16-panel accounting before using it.

## Result

A total of **22 replies of 20 bits each** suffice in the
16-panel design. A reader can identify a position to prove
when the first nonempty panel contains one or two primes,
even if the supplier only returns an additive word per query.
The annual allowance is **5.285300719 seconds per position**
on 3,659,584 positions, including all second reads. At the
previous hypothetical price this frees 431,536 seconds,
1.36745% of a year (1.01386×). The program tests the decoder
and calendar. Obtaining the sums at that price remains open.

### What a query requests

Keep the [shared inputs and proof](prime_norm_window_wheel_offsetmask.md)
with the fixed wheel to \(2^{25}\) followed by the same
\(2^{36}\) mask. For \(X=2^{332192808},\ D=2^{110730965}\)
and the earlier wheel product \(P\) and residue \(c\), use
\[
 N(y)=X+1+D(3+18(c+Py)),\quad
 y=v+a_j+i(1+2t).
\]
The wide uniforms have 173058884 and 173058804 bits.
Each panel uses its own rounded offset and private padded
subset. Every fixed rank and slope has over \(2^{173058861}\)
prime lifts over the intercept under Dirichlet GRH. Labels
are 100 million digits, 17 modulo 72. Keep compacted live
ranks in order and pad unused slots with known zeros.

On selected slots ask for \(\sum_i w_i F(C_i)\bmod 2^b\)
where \(C_i=(1*\chi_{-8})(N_i)/2\) counts positive
representations by \(a^2+2b^2\). Here \(b\) in the modulus
denotes reply width. The degree and normalization depend on
that width. A prime gives one, a squarefree composite gives
zero or \(2^t,\ t\ge1\). Charge the original full
[positive-norm repeat event](prime_norm_window_wheel_repack.md).
Each polynomial is the product of \(x-a\) over the given
roots, divided by its odd value at one in the reply ring.

| Bits | Roots | Products of variable values | First query tags |
|---:|---|---:|---|
| 3 | 0, 2 | 1 | \(i\), up to 4 |
| 10 | 2, 4, 8, 16 | 2 | \(i\), up to 512 |
| 20 | 0, 2, 4, 8, 16, 32 | 3 | \(2i-1\) |
| 35 or 36 | 0, 2, 4, 8, 16, 32, 64, 128 | 3 | Sidon or two moments |

Use local indices starting at one. The
[smaller circuits](prime_norm_window_wheel_annihilator.md)
and the quartic \(y^2+55y-135x+1024,\ y=x(x-15)\)
annihilate the composite domain at the listed widths. Every
quoted price includes scalar operations, tag multiplication
and accumulation. A zero or ambiguous reply cannot certify
compositeness. On three or more hits the first panel may
cancel or spend the only proof on a wrong position.

### An adaptive second sum without extra positions

In an ordinary 20-bit block of length \(n\le228724\)
a pair's sum is nonzero, even and below \(2^{20}\).
An odd reply identifies its sole member under the promise.
A nonzero even reply fixes the sum of the two indices.
The possible pairs form a matching. For the shorter words
with \(1\le i\le 2^{b-1}\) the largest distinct pair sum
is \(2^b-1\). A singleton option may now coexist with
pairs. It is disjoint from each pair because no tag is zero.
Adding slot 513 at ten bits would allow \(511+513=0\bmod1024\).

Form the list of possible singleton or pair supports for
this word. Omit one option and ask a second sum on one
representative from every other option, with distinct nonzero
tags, odd at 20 bits. A zero selects the omitted option.
Otherwise the address identifies a representative to prove.
With a single option no second read is needed. Invalid words
can abort. Stop after the first nonzero block and resolution
even if the proof fails. At most \(\lfloor(n-1)/2\rfloor\)
additional slots are needed. For even \(n\) a singleton uses
one of the \(n\) slots, leaving room for at most \(n/2-1\)
pairs. For odd \(n\) it leaves room for \((n-1)/2\).

Each panel before the last can borrow that many slots from
a later untouched panel because a second read ends the draw.
On the final panel let \(N\) be the remaining slot budget
and take \(n=\min(2^{b-1},N-\lfloor N/3\rfloor)\).
There are at least \(\lfloor(n-1)/2\rfloor\) slots left.
After a blank, recurse on the unused suffix. A second read
uses at most one of the remaining reply slots on the blank
path. At 3 and 10 bits finish with one or two positions.
At 20 bits use a single odd Sidon word once \(N\le468\).

* For 32 panels the last panel lengths are 75,879, 25,293,
  8,431, 2,810, 937 and 468. This costs at most 37 replies.
* For 16 panels the lengths are 152,483, 50,828, 16,942,
  5,648, 1,882, 628 and 313. This costs at most 22 replies.

In either case at most \(gK\) positions are ever requested.
The guarantee concerns the total work. It requires adaptive
access to subsets after seeing an earlier reply. Recomputing
state to support that access must fit the same calendar.

### Single replies and the precision limit

For \(q=131071\) and \(1\le i\le113818\) use
\(w_i=i+2^{18}(i^2\bmod q)\). Add a missing index zero.
The low and high fields give the actual sums \(s,t\) of the
indices and their reduced squares, with no carry. Then
\(2t-s^2=(i-j)^2\bmod q\). Take the power \((q+1)/4\)
to obtain a square root and divide \(s\pm\sqrt{2t-s^2}\)
by two in the field. Check the range and re-encode. Simply
dropping the high bit creates a collision between the
singleton 512 and the pair 255, 257.

For a 35-bit alternative take \(g=3\) of order \(q-1\)
and use the cyclic Sidon construction
\[
 a_i=i+(q-1)((i+1-g^i)\bmod q),\qquad 0\le i\le K.
\]
It has \(a_0=0\). The sum modulo \(q-1\) gives \(i+j\)
there, fixing the product of the two powers. Modulo \(q\)
it gives \(g^i+g^j-2\). Their sum and product determine
the unordered pair. The integer sum fits 35 bits since
\(2q(q-1)<2^{35}\). Build the table with a running power.
Scanning one index determines the other modulo \(q-1\).
For the final 20-bit block use \(q=479,\ g=13\) and
\(2a_i+1\) for positive indices. The sum is below
\(4q(q-1)<2^{20}\). Strip parity and the appropriate
constant to decode. The replay verifies both orders.

**Lower bounds.** Add a zero sentinel to the \(K\) tags.
The \(\binom{K+1}2\) distinct-index sums must all differ.
Two supports sharing a tag can coincide only if their
other tags agree. Disjoint supports have no common possible
answer. Counting replies including blank costs 33 bits.
For a cyclic alphabet of size \(M\), put \(n=K+1\).
There are \(n(n-1)\) ordered nonzero differences. Equal
differences from two different ordered pairs force adjacent
edges of a three-term progression or two reversed edges,
since four different endpoints would collide in pair sums.
Each midpoint admits at most one unordered pair of distinct
endpoints, and its progression contributes at most two
directed coincidences. At most one reversed pair is possible
at a difference of order two. Indeed another such pair
would give four distinct endpoints. Thus
\(M-1\ge n(n-1)-2n-1\), requiring at least 34 bits.

For nonnegative integer tags with no wrap at 34 bits, discard
the largest. The remaining \(n=K\) including zero lie in an
interval of length \(L<2^{33}\), since the two greatest
cannot sum to \(2^{34}\). Sort and take all positive gaps
of index distance one to \(r=\lfloor\sqrt n\rfloor\).
There are \(s=rn-r(r+1)/2\) gaps and at least \(s-n\)
distinct ones by the same midpoint argument. The sum for
distance \(j\) is at most \(jL\) by telescoping. Hence
\[
 L\ge (s-n)(s-n+1)/(r(r+1))>2^{33}.
\]
Thus 35 bits are optimal here without wrap. The general
modular case has a one-bit gap.

**Octic circuit.** For the monic octic \(P_8\), write
\(c_j=[x^j]P_8\). Set
\[
\begin{aligned}
 a&=c_7/2=-127,\quad b=(c_6-a^2-1)/2=2603,\\
 L&=c_5-a(2b+1),\quad J=c_4-aL-b(b+1),\\
 u&=c_3-aJ-bL,\quad v=L-u,\quad y=x^2,\quad z=y(y+ax).
\end{aligned}
\]
Matching coefficients from degree eight down gives
\[
 P_8=(z+by+ux)(z+(b+1)y+vx+J)
       +(c_2-bJ-uv)y+(c_1-uJ)x .
\]
Use three variable products and seven scalar multiplications
before normalization, with \(b+1\) also available by addition.
Normalize by 23448422547 modulo \(2^{36}\), which can be
folded into the tags. Reduce constants and products in
the ring, using arbitrary precision here. At \(x=2^t,\ t\ge8\)
the order is \(t+28\), reaching 36 at 256. At the eight
roots the maximum 2-order of an interpolation denominator
is 28. With 256 appended it is 36. Integer interpolation
at these nodes would force an even value at one for degree
at most seven at 36 bits, or degree at most eight at 37 bits.
Indeed every interpolated summand has positive 2-order.
Three variable products permit degree at most eight, so these
limits are sharp for the polynomial problem.

### Shared stopping and calendar

Let \(J\) count retained primes on one panel. Always
\(1_{1\le J\le2}\ge J-\binom J2\), with equality through
three. Write \(s,h\) for the conditional probabilities of
one or two, and of any, given the two wide inputs. Retain
the earlier \(x,\sigma,\gamma,\beta,\lambda,B\) bounds.
The conditional raw mean \(U\) satisfies \(h\le\gamma U\).
With \(\mu=l(p_--2^{-60})K/B\) take
\[
 s_0=\mu-\binom l2\lambda p_+^2\beta,\qquad
 T=\gamma\left(x+\sigma\gamma(x+\sigma)/s_0\right).
\]
Then \(Es\ge s_0,\ E(sh)/Es\le T\) by Cauchy.
Jensen under weight \(s/Es\) gives gross success at least
\(s_0\sum_{j<g}(1-T)^j\). Conditional independence applies
to the original draws before adaptive reading. Charge any
earlier panel with three or more hits as a complete loss.
The same formula as the [bit stream](prime_norm_window_wheel_partial.md)
follows despite the smaller set of credited events. Halving
the old pair penalty preserves the monotone cap argument.

The original grid maximized the downstream allowance before
reply overhead at \(g=16,\ b_{\rm sieve}=36,\ M=364989\),
\(l=524288,\ K=228724\). The floor at the predecessor is
.499998744301 and at the cap .500000227272. The 32-panel
control at \(M=182495\) gives .499999693287 and .500002708366.
At 16 panels the raw mean after inclusion is .044018985324,
pair charge .000969721718, and \(T=.044039286705\).

Use 31,557,600 s on the existing T4 and M4 assumptions.
Deduct 75 days, \(9400g\) s, .0010003 s per raw slot,
a guarded base-3 primary and a separate base-6 replay at
2,444,166.914668 and 2,555,077.821668 s plus one CPU second.
Each power pays for 332,192,807 squares and up to 110,910,907
small products. Keep sampling, digit, guard, repeat, execution
and handoff charges. At 16 panels the net probability debit
is .002002192036. The 177,991,339-byte tape, indexing and
shuffle cost 16.955977 s. The 52,709 batches cost 577,502.121 s
plus 16 s handling. The residual is 19,342,028.062170 s,
versus 19,136,342.585452 s for 32 panels. Each row charges
the additional overhead in the protocol. Compare both
against 5.167381323 s per position on the earlier 3,703,296
slots, including the earlier draw's setup. The final column
is the maximum per-reply charge for any saving at that rate.

| Panels | Bits | Replies | s/position | % saved | Speed ratio | s/reply limit |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 35 or 36 | 32 | 5.254086 | 1.00069 | 1.010108 | 9869.58 |
| 32 | 20 | 37 | 5.254085 | 1.00068 | 1.010108 | 8535.85 |
| 32 | 10 | 7,140 | 5.252135 | .97817 | 1.009878 | 44.23 |
| 32 | 3 | 910,560 | 5.004091 | −1.88460 | .981503 | .347 |
| 16 | 35 or 36 | 32 | 5.285298 | 1.36742 | 1.013864 | 13486.19 |
| 16 | 20 | 22 | 5.285301 | 1.36745 | 1.013864 | 19616.27 |
| 16 | 10 | 7,157 | 5.283351 | 1.34485 | 1.013632 | 60.30 |
| 16 | 3 | 914,897 | 5.035307 | −1.53161 | .984915 | .472 |

The 16-panel 20-bit reader can tolerate at most 2.282%
slower per-position service than the old quote. Splitting
the longer panels into two words fixes the original 35-
and 36-bit range error. A one-second reply makes the
three-bit proposal lose at the reference rate. All
construction, failures, retries, arithmetic and adaptive
access must still be paid within the quoted allowances.
The [direct search estimate](prime_norm_window_queueprice.md)
receives no saving from these conditional prices.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_pairwords.py
~~~

The [replay](prime_norm_window_wheel_pairwords.py) tested 459
signed and power inputs, 36,672 pair encodings on disjoint
ranges, all 109,746 terminal words, the 512-slot matching,
7,845 small two-panel paths and both long-panel boundaries.
For \(17+72j\) after removing multiples of 5, 7, 11 and 13,
the two intervals \(257\le j<769\) and \(2048\le j<3072\)
gave 295 and 589 live labels including 143 and 255 primes.
All six and ten errors respectively were repeated factors
for every circuit. The odd sum of slots 1, 2 and 3 wrongly
nominates 5. Marginal independence overstated 185 of 550
conditional mixtures. Two M4 runs took 1.76 CPU and 1.80
summed wall seconds, peak RSS 65,699,840 bytes.

Independent arithmetic reproduced the octic via a different
correction, 2,065 moment decodes, 74,313 pair sums and the
16-panel probability and cost from the constants. The latter
used 66 decimal digits, giving 5.2853007185062 s per position.
These checks took .05 CPU and .10 wall seconds, peak RSS
21,856,256 bytes. A separate quick check of an earlier
single-split comparison took .04 CPU and .05 wall seconds,
20,742,144 bytes. No full labels, GPU or cloud. The next
decisive experiment is to obtain the exact aggregate at
full width with the listed total cost, or show which proposed
ways of sharing that work lose the saving.
