# Fourth-power steps with no intervening entry

## Protocol · December 21, 2026

Give each [physical mixed power](gfn_discovery_batch_blocks.md#sample-and-observation)
a free choice of the phase of **two-bit groups**. Require only
the states at group boundaries, retaining the projective box and
in-place admission rules. Test whether the obstruction survives
even if the skipped state is never materialized. Use the earlier
binary pass event alone, with no further observations. Test the
last defect of an enclosing sequence of whole groups, the cutoff
for a ninth charge, and all single and paired slot inequalities.
Try to falsify the extension with a window protruding over either
end, a transition carrying nine marks, and simultaneous updates
that exceed the limit without the potential correction.

The height and potential pilot suggested a one-year exclusion at
**1.5 or 2 times** the borrowed step price per admission and an
inconclusive screen at one step price. Require a strict bound below
half at both of the higher prices for both hazard models, using
the one-GiB summary allowance. Compute the crossover price and
give other work away in this sensitivity. Use no new draws,
labels, training, GPU or cloud. The price choices are illustrative.

## Which windows are compulsory?

Retain the [projective height, local ideal and box](gfn_discovery_batch_pairs.md#projective-heights-and-local-equality)
assumptions for \(B=16xy,\ L=2^{23},\ N=B^L+1\).
In the designated mixed exponent intervals each lane takes
steps \(X\longmapsto 3^d X^4\bmod N,\ 0\le d<4\), where
d is the next two ordinary bits. Require both endpoint values
of a step to coexist or meet at the same in-place boundary.
Arbitrary pauses, reuse of the same projective value and batch
sizes through C are allowed. A trajectory has one fixed phase
on the mixed interval. Grant all work outside the blocks for
free.

Enclose each ordinary marked eight-bit window in whole steps.
The result is either the original window or the same word with
one bit on either side. Its integer w is further than 25 from a
multiple of \(2^\ell\) for its new length \(\ell\). Indeed the
original value is in [32,223] and appending a bit only increases
the minimum distance. By the [two valuations above three](gfn_discovery_batch_frontier.md#seven-consecutive-global-transitions)
the endpoints cannot be related by this global powering. The
argument needs the valuation bounds only at the two ends.
At most two windows per block are lost where the enclosure
extends outside the block. Keeping only the inner groups fails
on 0100000000, whose middle eight bits are marked but whose
middle six are zero.

Assign the surviving mark to the last step of its enclosure
which holds on the lane but fails globally. Number the two
bits of that defect 0 and 1. Possible starting positions run
from −7 through 1. A start j requires
\(\lfloor (j+7)/2\rfloor\) subsequent exact steps. Thus
at most nine marks fit, or at most \(2s+2\) with at most s
exact successors. The pattern 0101010 11 00000000 allows
all nine by these local restrictions. This is an abstract
word check only.

As in the [directed repeat argument](gfn_discovery_batch_returns.md#a-24-bit-restriction-before-any-primality-decision),
retain the first positive charge for each lane and ordered pair
of uninterrupted residencies. A repeat fixes the two source
prefixes modulo \(2^{24}\) and fixes d since the four multipliers
are distinct locally. Thus both ordinary 25-bit tags ending at
the two group ends agree. Among discarded positive uses, those
with a previous equal ordinary tag in the block number at most
the earlier \(D_0\). Other discarded uses need the target
already resident at this block's entrance. Each such target
determines the end prefix modulo \(2^{24}\), leaving just two
possible 25-bit tags. Only the first instance of each can be
in this second category, giving at most \(2C\) uses.

Use [only the primary binary gate](gfn_discovery_batch_blocks.md#one-population-event-for-all-completed-lists)
at \(C=199\). Since \(M\le131065\) and
\(M-8(D_0+398)\ge90000\), we have \(D_0+398\le5133\).
A passing block therefore retains at least
\[
 M-2-9(D_0+398)\ \ge\ 90000-2-5133=84865
\]
marks in the grouped model. This is a deterministic consequence
of the original sampling event and works for either phase on
every lane.

## Fourth-power charges and slot potentials

Let \(H_s=2.085+(52-2.085)4^{-s}\), assigning an entry the
largest \(0\le s\le4\) with \(h\le H_s\). A global step
satisfies \(h'\ge4h-1.5-d\log_2 3\), so s exact successors
imply \(h\le H_s\). For source class r and target class s
the number of lanes per defective step with a fixed d is at
most
\[
 c_d(r,s)=\left\lfloor
      \frac{4H_r+1.585d+H_s}{39.59}
     \right\rfloor .
\]

For a start at 1 the target has four exact successors.
The two target orders at three must be equal to a common
v in \(\{0,-1\}\). Their final common order is \(256v+u\)
for the next eight bits u, of magnitude at most 25. The
first two bits of u are 00 for v zero and 11 for v minus one.
To mark position 1, the low bit of d must differ from them.
A start at 0 requires three exact successors. For a target
with these same common valuations the first suffix bit is
again forced, now by \(|64v+u'|\le25\). A digit whose two
bits both match it cannot receive the start at 0 either.
The resulting limits in digit order 0 to 3 are
\((7,9,8,9)\) and \((9,8,9,7)\) respectively. Other targets
can receive at most eight marks per use.

For s below four use \((2s+2)\sum_d c_d\). For s four
maximize over the two weighted sums and \(8\sum_d c_d\).
The directed charge matrix, in increasing class order, is
\[
 W=\begin{pmatrix}
 48&80&120&160&165\\
 16&16&24&32&33\\
 8&4&0&0&0\\
 8&0&0&0&0\\
 8&0&0&0&0
 \end{pmatrix}.
\]
A self-use of one residency additionally satisfies
\(X^3=3^{-d}\) locally by cancellation, and fails globally.
Compare heights \(3H_s\) and \(1/2+1.585d\) to bound its
lane count per digit. The resulting self charges b are
\((28,16,0,0,0)\).

Apply the [slot certificate method](gfn_discovery_batch_paircheck.py).
Use individual potentials \(p=(64.5,8,0,0,0)\) and symmetric
pair potentials \(P_{00}=40,\ P_{01}=P_{10}=8\), zero elsewhere.
Write \(V_{xy}=W_{xy}+W_{yx}\). The checker verifies
\[
\begin{aligned}
 W_{rx}+b_x &\le 100.5+p_r-p_x,\\
 V_{xs} &\le 173+P_{rs}-P_{xs},\\
 V_{xy}+W_{ry}+W_{sx} &\le346+P_{rs}-P_{xy}.
\end{aligned}
\]
The first line covers a single replaced slot, including the
new self-use. For an unordered pair the second line covers
one replacement and the third covers two. These include new
overlap and arbitrary old-to-new crossings. Vacant slots can
be padded initially with unused class-four entries of zero
potential. Summing telescopes, so each admission pays at most
\(100.5+173(C-1)=34354.5\) retained marks at C=199.
Omitting P fails six two-replacement checks. For example
old classes 0,0 to new 0,4 cost 386 against 346 before P.
The first pilot using 63.5 instead of 64.5 for the final
individual potential failed on a 0 to 4 transfer.

## Conditional annual limits

On the original one-sided 95% event let
\(A(n)=\max(0,5391575620-1855(3600000-n))\).
For any n completed paths the required admission count is
at least \(\lceil84865 A(n)/34354.5\rceil\). The complete
nominal and .99 quotas of 1,562,424 and 1,578,221 require
**3,981,764,519 / 4,054,152,009** admissions. The [one-GiB
model with adaptive replies](gfn_discovery_batch_blocks.md#what-can-finish-in-one-t4-year)
first permits 50% at 1,450,424 / 1,465,113 jobs, requiring
3,468,540,563 / 3,535,850,802 admissions. This gives necessary
prices of at most **9.098236 / 8.925037 ms** per grouped
admission for a single T4-year. A grouped admission is one
new uninterrupted residency, regardless of the number of
steps using it.

| Multiple of 6.4800886993 ms | One-year path ceiling | Gross probability ceiling, nominal / .99 | Minimum years at first permitted half |
| ---: | ---: | ---: | ---: |
| 1 | 1,756,247 | 56.8038% / 56.4381% | .712236 / .726057 |
| 1.5 | 1,401,995 | 48.8283% / 48.4831% | 1.068354 / 1.089086 |
| 2 | 1,224,868 | 44.3051% / 43.9772% | 1.424471 / 1.452115 |

Probability ceilings round up. These prices are unverified
transfers. The first comparison is inconclusive. In this
sensitivity even a favorable price must pay for each admission,
while setup, routing, verification and every other task are
free. The sampling confidence concerns computational work only.
The probability model still assumes the future-column law and
restricted information. Wider groups, mixed lengths, shorter
representations or other sources of ranking information need
separate analysis.

## Checks and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_batch_grouped.py
~~~

The [driver](gfn_discovery_batch_grouped.py) checked all 960
marked enclosures of lengths eight and ten, both suffix valuation
profiles, 25 individual, 125 single-change pair and 625
double-change pair inequalities. At modulus 6401 it verified
12,384 direct updates against modular powers, finding 6,192
distinct edges, 1,548 targets and exactly two possible reduced
tags on at least one target. It checked both neighboring job
counts at all three prices and used the separate rational
probability implementation. The final M4 run took .12 CPU /
.14 elapsed seconds, peak 20,807,680 bytes. Including three
pilots and two earlier runs gives .46 CPU / .57 elapsed,
peak 21,053,440 bytes. The [independent mixed-width derivation](gfn_discovery_batch_mixed.md#two-widths-in-the-same-cache)
recovered the same grouped coefficient and sharpened
the tag count. No new physical samples or hardware runs.

Credited elapsed savings 0%, speedup 1×. The [full model](gfn_skip_weave.md#campaign-sensitivity)
keeps 112,524.879600 / 113,642.206628 T4-years at 50.008836246% /
50.008867697% modeled discovery and proof. The 3,129,803 of
3.6 million survivors through 46 bits were measured. Later
supply, density and rates remain projected. Preparation, screens,
transport, recovery, retries, deterministic proof, independent
replay and audit all stay charged. The next test is an explicit
fourth-power representation with generation and traffic below
the derived price ceiling, including every required residency.
