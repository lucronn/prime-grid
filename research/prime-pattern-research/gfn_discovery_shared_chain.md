# A universal table of shifted powers with unrestricted private circuits

## Protocol · December 21, 2026

The [earlier tree bound](gfn_branch_roaming.md#result) permits
two freely placed windows. Try a different shared resource.
Give every job the full set of powers of three with exponent
\(a2^j,\ |a|<2^w,\ j\ge0\), including all signs and every
shift, at no cost. This includes any number of taps on pure
squaring chains from such heads. Allow unrestricted private
products, quotients, cancellations and reuse. Test a second
model with an arbitrary additional shifted head fused for
free into every binary operation. Require the exact formal
Euler exponent up to sign with the original retained sides.

Use the [published binary observation](gfn_discovery_batch_blocks.md#one-population-event-for-all-completed-lists)
on the 3.6 million distinct shift-four candidates. Keep the
same 14 draws, gate and confidence event. Derive a deterministic
lower count of nonconstant 25-bit words in a passing block.
Predict that the cycle rank of the private circuit bounds
the multiplicity of each source and each correction. Sum a
fractional cover of marked positions to allow arbitrary
overlaps, carries and borrows. Seek at least one T4-year of
private operations for half chance at widths 1, 4,096 and
16,384 even with the extra shifted head per operation at the
borrowed step rate. Find the critical head width in both
models. Grant all preparation, projection, storage, selection,
screening and verification free for this upper probability
test. Keep the existing full-cost comparison separately.

Check tiny signed circuits by explicit modular products
and path counting, including shared vertices, repeated
edges and inactive inputs. Require a negative control for
omitting fanout. Test the cover on signed shifts with
overlap, the capacity optimization against all small source
counts, the linear cost bound at its two adjacent breakpoints
and the probability inversion on both neighboring integers.
No physical powers, new labels, accelerator or cloud work.

### Extension before testing witness changes

The exact-target test passed for both models at all three
widths. Allow every row to choose a signed target \(cE/d\)
with any positive odd \(c\le8191\) and \(1\le d<2^{369}\),
provided the target is integral. This includes added side
divisors and changes of small witness powers, even granting
the side tests for free. Multiplication by d enlarges each
free head by at most 369 bits. Predict that a constant 25-bit
word after multiplication by c can erase at most \(c+1\)
distinct original tags in a block. Check this at all small
tag widths with all low remainders and exhibit the failure
of omitting the incoming carry. Test the one-year ceiling
again with 16,384-bit heads and extra shifted corrections.

## Unlimited access to shifted powers

The [shift-four certificate](gfn_branch_window.md#what-must-be-computed)
uses \(B=16xy=2^s u,\ u\) odd, \(L=2^{23},\ N=B^L+1\),
and the formal base-three exponent
\[
 E=(N-1)/(2W)=2^{sL-1}H,\qquad H=u^L/W,
\]
where W is the frozen product of retained odd side powers.
All inputs use the same 40-bit cut before sampling and
the same subsequent screens for the price comparison.

Suppose a common table supplies every
\(3^{a2^j}\bmod N\) with \(|a|<2^w,\ j\ge0\).
Give each job its own unbounded, random access to this
table. A private operation multiplies or divides any two
available powers, including identical operands, and may
add an exponent of magnitude below \(2^w\) for free.
Signs and inversions are free. In the stronger model it
can also add a new independently shifted head \(a2^j\)
for free. Every output can be reused arbitrarily often.
The formal output exponent must be \(\pm cE/d\) with
integer quotient. First take \(c=d=1\).

This covers pure squaring from any collection of bounded
initial exponents, followed by private signed arithmetic.
It imposes no limit on tap positions, cache space,
cross-row reuse of table entries or bit order. The bound
charges the private gates per job. A shared circuit producing
other long dense exponents, a result exploiting the actual
multiplicative order in a lane, or an oracle learning from
incomplete paths requires a different analysis.

### A signed count of paths

Discard operations outside the output's dependency graph.
Let t be the number of its binary gates and z the number
of distinct table inputs, with \(1\le z\le t+1\).
Draw an edge from a gate to each operand, retaining
parallel edges for repeated operands. The connected
underlying multigraph has \(2t\) edges and \(t+z\)
vertices, hence cycle rank \(r=t-z+1\).

For any vertex v, the coefficient of its injected exponent
in the formal output is the signed sum over directed paths
from the output to v. There are at most \(2^r\) such paths.
Indeed fix one path and take the symmetric difference
with it for each of the others. The resulting edge sets
have even degree at every vertex and are distinct. Each
is determined by its edges outside a fixed spanning tree,
since a forest has no nonempty even-degree subgraph.
There are r edges outside the tree. This proof also counts
the two edges of a squaring separately, and applies to
the exponent correction inserted at a gate itself.

Thus an ordinary output is a signed sum of z shifted
terms \(v2^j\) with \(|v|<2^{w+r}\), plus the unshifted
corrections. The stronger version has \(h=z+t\) shifted
terms including its gate corrections. In either case put
\(\delta=0,1\) respectively. Then
\[
       h=z+\delta t,\qquad g=(1+\delta)t+1,\qquad r=g-h .
\]

### Counting positions through arbitrary carries

Call a low-bit position i marked if the 25 bits starting
there, from i through \(i+24\), contain both digits.
Any term at a shift above \(i+24\) contributes a multiple
of \(2^{i+25}\). If the remaining terms have total absolute
magnitude below \(2^i\), their signed sum produces either
25 zeros or 25 ones at the marked position, a contradiction.
This works for products and quotients with arbitrary
borrow chains, after negating the whole expression if
necessary. In particular the fractional charges
\[
 \mathbf 1(j\le i+24)\min(1,|v|2^{j-i})
\]
sum to at least one at every marked i. The charge of one
term over all i is at most \(w+r+26\). From \(i=j-24\)
through \(j+w+r\) charge one for each of \(w+r+25\)
positions, then sum a geometric tail of at most one.
The truncation avoids losing a logarithm when many
low terms together generate a carry.

All measured positions of E have \(i\ge sL-1\ge4L-1\).
The t optional unshifted offsets together contribute
less than \(t2^{w+r+1-(4L-1)}<1\) over these positions
when \(w,t\le65536\), so integrality removes them. The
larger t cases already saturate the row bound below.
Set \(b=w+26\). The number of marked positions is at most
\[
 C_b(g)=\max_{1\le h\le g} h(g-h+b)
 =\begin{cases} gb,&g\le b,\\
 \lfloor(g+b)^2/4\rfloor,&g>b .
 \end{cases}
\]
Allowing every h through g only enlarges the second
model's options. This gives a quadratic restriction
even though a single input can occur exponentially often
when the circuit is expanded to a tree.

## From the recorded sample to all sublists

Each [physical block](gfn_discovery_batch_blocks.md#sample-and-observation)
contains 131,072 bit positions with 24 prior context bits.
Its binary gate was
\[
 M-8(D_0+398)\ge90000
\]
where M counts selected eight-bit starts and \(D_0\)
counts repeated 25-bit tags. Since \(M\le131072-7\),
there are at most 4,735 repeats and at least 126,337
distinct tags. At most two distinct tags are constant.
This proves **126,335** marked positions per passing block.
Tag windows may overlap across blocks but their low
positions are disjoint. No new sampling criterion is
being selected from the observed counts.

Use the [existing one-sided 95% event](gfn_discovery_batch_blocks.md#one-population-event-for-all-completed-lists).
For \(P=3600000\cdot1855,\ G=5391575620\) the 14 recorded
passes give \(20(G-1)^{14}<P^{14}\le20G^{14}\).
Under the stated independent uniform draws with replacement,
at least G blocks pass at that confidence level. The same
event covers every subset of n distinct jobs simultaneously,
with at least \(A(n)=\max(0,G-(3600000-n)1855)\) passes.
The confidence level applies to work. The prime probability
model and the assumed gate price have separate uncertainties.

Set \(m=126335,\ Z=1855m=234351425\). Count just m
marks per passing block, clipping the row capacity at Z.
For \(f(t)=C_b((1+\delta)t+1)\), let u be the greatest
t with \(f(t)<Z\). The exact affine bound is
\[
 \min(f(t),Z)\le b+\rho t,\qquad
 \rho=\max\left(\frac{f(u)-b}{u},\frac{Z-b}{u+1}\right).
\]
The successive differences of \(C_b\) are nondecreasing
by the quadratic formula, so the first secant dominates
up to u. Beyond u use the constant cap. For the pure
ladder \(w=1,\delta=0\), \(\rho=234350145/30589\).
For 16,384 bits with the extra head, \(\rho=32820\).
The private operation lower bound is therefore
\[
  F(n)=\max(0,\lceil(m A(n)-nb)/\rho\rceil).
\]

### Arbitrary small changes to the witness

Allow each job to choose any odd \(1\le c\le8191\)
and any \(1\le d<2^{369}\) for which \(cE/d\) is integral.
Grant validity of the chosen witness and all additional
checks for the lower work bound. A real proof must verify
its side conditions. Multiply the entire formal equality
by d, increasing w by at most 369, and count tags of cE.
For position i write \(T=\lfloor E/2^i\rfloor\bmod2^{25}\)
and \(v=\lfloor c(E\bmod 2^i)/2^i\rfloor\in[0,c-1]\).
The new tag is \(cT+v\bmod2^{25}\). A constant result
requires \(cT\in[-c,0]\bmod2^{25}\). Odd c is invertible
there, so at most \(c+1\) distinct original tags can be
lost. This argument is simultaneous for every c the job
could select. Use \(m=126337-8192=118145\) and the new
Z and b in the same price calculation.

## Prices and controls

Use the [separate-summary bound](gfn_discovery_batch_paircheck.md#reproduction-and-limits)
with the wider screen, one GiB per odd seed, selection on
the summaries and binary feedback on completed paths.
Apply the work limit to the all-misses branch. A real
success can stop earlier. The first counts preserving the
possibility of 50% gross success under that envelope are
1,450,424 / 1,465,113. Price a private gate at the borrowed
6.480088699 ms, allowing 4,869,933,339 gates per T4-year.
There is no timing evidence for a free table or a fused
extra arbitrary correction. For each row the alternative
price threshold is one year divided by \(F(n)\) at those
first counts.

| Head bits | Extra shifted term per gate | One-year path ceiling | Gross upper % nominal / .99 | Minimum T4-years for 50% nominal / .99 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 852,694 | 33.4634 / 33.1912 | 4.754473 / 4.846738 |
| 4,096 | 0 | 877,314 | 34.2414 / 33.9646 | 4.117918 / 4.197832 |
| 16,384 | 0 | 1,034,570 | 39.0015 / 38.6985 | 2.219400 / 2.262472 |
| 1 | 1 | 1,011,890 | 38.3367 / 38.0372 | 2.377302 / 2.423435 |
| 4,096 | 1 | 1,061,125 | 39.7707 / 39.4638 | 2.058959 / 2.098916 |
| 16,384 | 1 | 1,375,601 | 48.1782 / 47.8353 | 1.109700 / 1.131236 |
| 16,384, arbitrary c and d above | 1 | 1,439,293 | 49.7331 / 49.3850 | 1.014926 / 1.034623 |

Probabilities round upward. Times round to nearest.
The ordinary pure ladder still requires **26,579,954,706 /
27,063,171,723** private operations on the actual quotas
of 1,562,424 / 1,578,221 jobs, or 5.457971 / 5.557196
T4-years for that component. At the first counts allowing
half, the price must fall to 1.362946 / 1.337000 ms per
gate even with the table free. In the final row the analogous
limits are 6.384790 / 6.263237 ms.

For the exact target without extra shifted terms, the first
widths left open by this test are **36,389 / 37,095** bits.
With the extra term they are **18,184 / 18,538**. Each
comparison checks its immediate predecessor, which also
covers narrower tables by inclusion. Reaching those widths
still requires a way to generate and project the many
requested powers. A next test is to price the number of
distinct long heads a common generator actually supplies
and can reuse across the physical exponents. Other formal
targets, private gates shared after table access and direct
residue identities remain open.

The [replay](gfn_discovery_shared_chain.py) checked 50,400
tiny signed circuits at \(N=16^4+1\) by direct modular
arithmetic. Of these, 17,568 reused a gate, 21,705 had
cancellation and 22,267 defeated a unit bound on individual
coefficients. Of 319,332 mixed positions in a separate
signed-shift enumeration, 7,362 required combining smaller
terms. The witness extension passed 1,032,256 tag checks
with 20,020 failures when the carry was dropped. The driver
also checks each affine bound at all 65,537 small t and
the two neighboring integer prices. The probability
arithmetic and 14 receipts come from the preceding studies.

An independent audit used the first crossing of the linear
or quadratic capacity instead of the original search over t.
It reproduced all seven path ceilings, quota bounds and
minimum times, checked 132,300 small graph topologies and
scanned every width through the first open case. The
60-digit probability replay gives .497330615 / .493849224
at 1,439,293 jobs. Taking c=8191 permits exactly 8,192
distinct preimage tags across arbitrary lower remainders,
so the per-tag allowance alone cannot be tightened. The
audit used .40 M4 CPU / .43 elapsed seconds, peak
18,284,544 bytes.

The [full campaign](gfn_skip_weave.md#campaign-sensitivity)
retains all generation, screening, setup, transport, recovery,
retries, proof, 164 independent replays and audit. The
measured 46-bit survivors are 3,129,803 of 3.6 million.
Later supply, prime hazards and rates remain conditional.
No learning, inference or new candidate labels were used.
Credited saving 0%, speedup 1×. Retain 112,524.879600 /
113,642.206628 T4-years at 50.008836246% / 50.008867697%
modeled discovery and proof odds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_shared_chain.py
~~~

Final priority-19 M4 replay used .77 CPU / .80 elapsed
seconds, peak 20,873,216 bytes. Including the first tests
and separate secant check gives 2.74 CPU / 2.86 elapsed
seconds with the same peak. No GPU or cloud use.
