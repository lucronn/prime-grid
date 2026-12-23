# A potential for each pair of cache slots

## Scope and test

Use the same [sample and gates](gfn_discovery_batch_blocks.md#one-population-event-for-all-completed-lists),
the same 199 slots and the same small projective fractions as the
[variable-batch argument](gfn_discovery_batch_blocks.md#cost-per-admitted-value).
Keep the original treatment of pauses, self-pairs, signed digits
and charging the first marked use per lane and ordered pair of
residencies. Inspect only the accounting for changing the set
of residents. The proposed test is whether the fixed-batch charge
works for arbitrary batch sizes. Reject the certificate on any
failed class inequality. Drop the extra potential as a negative
control. No new exponent samples, selection features or labels.

## Local update inequalities

Let \(A(r,s)\) be the [directed cap](gfn_discovery_batch_blocks.md#cost-per-admitted-value)
for distinct residencies in classes \(r,s\in\{0,\ldots,7\}\).
This charge allows several lanes. For each digit d it permits
\(\lfloor(2H_r+1.585|d|+H_s)/39.59\rfloor\) lanes, using the
height thresholds with K=1 for binary or unit signed digits and
K=2 for the larger alphabet. Each lane has at most \(s+1\)
marks. When \(s=7\), only the larger of the two parity sums
is allowed the eighth mark. Write \(S(r,s)=A(r,s)+A(s,r)\).
A transition within one uninterrupted residency has a separate
cap h. The following certificate uses two potentials in marks,
one for a slot and one for an unordered pair of slots.

| Digits | h | \(2\alpha\) | \(J(0,0)\) |
| --- | ---: | ---: | ---: |
| 0,1 | 2 | 32 | 4 |
| −1 to 1 | 3 | 49 | 6 |
| −2 to 2 | 5 | 81 | 12 |

Use \(p=(\alpha-h,h,h,0,0,0,0,0)\). Set
\(J(0,1)=J(1,0)=J(0,2)=J(2,0)=h\), give \(J(0,0)\)
the value above, and put zero elsewhere. There are three
inequalities for each alphabet.

* A slot changes from class r to x. Its one-way old-to-new
  transition costs \(A(r,x)\le\alpha+p_r-p_x\). Allow h
  more marks for self-use of the new residency.
* One of two slots changes, from \((r,s)\) to \((x,s)\).
  The two new co-residents can interact in both directions
  over their entire common lifetime. Allow
  \(S(x,s)\le2\alpha+J(r,s)-J(x,s)\). Symmetry covers
  changing the second slot.
* Both slots change, from \((r,s)\) to \((x,y)\). Allow
  the new two-way interaction and both one-way transfers
  across the slots at this replacement boundary,
  \[
       S(x,y)+A(r,y)+A(s,x)\le4\alpha+J(r,s)-J(x,y).
  \]

The [integer checker](gfn_discovery_batch_paircheck.py) verifies
all 64, 512 and 4,096 cases per alphabet, including replacements
by the same class. Heights are scaled by 128,000 before division.
Six two-slot changes per alphabet violate the last inequality
with J omitted. For instance, from \((0,0)\) to \((7,0)\)
the binary charge is \(32+30+6=68\), exceeding 64 by four.
This is a failure of the local certificate without J. It does
not assert that actual trajectories can saturate every cap.

## Summing over physical slots

Number the C slots. Assign each new residency to one fresh or
released slot at that boundary. Leave an evicted value unused
in its slot until it is replaced. This only adds allowed
interactions. Give each initially vacant slot class seven,
whose own potential and pair potentials are zero. All terms
in the three upper bounds count even fictitious interactions
with these placeholders.

Charge a pair of overlapping residencies only when their common
lifetime starts. Each old-to-new transfer across a boundary
with no such overlap is charged by either the slot inequality
or the double-change inequality. An unchanged pair receives
zero new charge. For each new admission exactly \(C-1\)
unordered slot pairs contain the changed slot, with the
two-change price counting twice. By telescoping p and J from
zero to nonnegative final values, F admissions can carry at most
\[
             Fq_C,\qquad q_C=2\alpha(C-1)+\alpha+h .
\]
This holds at arbitrary batch sizes. The prior extra term
\((C-1)p_0/2\) can be removed. As a check on this decomposition,
\(S(0,7)=2\alpha\) already saturates the single-change price
when a slot of class zero is replaced by another of class zero
beside class seven. A stronger bound can use information beyond
the isolated two-slot overlap inequality.

## Consequences at 199 slots

Retain the same one-sided 95% population event for block costs.
For a completed subset of n paths use
\(A_n=\max(0,5391575620-(3600000-n)1855)\) passing blocks.
The three guaranteed mark counts per passing block are 90,000,
86,592 and 78,776. They use the same two-crossings-per-slot
refinement. Each subset of completed paths needs at least
\(\lceil A_n m/q_C\rceil\) admissions for its respective m.
The following values pair nominal and .99 densities.

| Digits | \(q_{199}\) | Admission floor at filled quota | T4-years at borrowed price |
| --- | ---: | ---: | ---: |
| 0,1 | 6,354 | 22,831,050,142 / 23,246,112,961 | 4.688165 / 4.773394 |
| −1 to 1 | 9,729.5 | 14,345,570,929 / 14,606,369,844 | 2.945743 / 2.999296 |
| −2 to 2 | 16,083.5 | 7,894,851,227 / 8,038,377,661 | 1.621142 / 1.650613 |

Borrow 6.48008869930816857 ms per admission and give all
other work away. This price permits 4,869,933,339 admissions
in 31,557,600 seconds. Inverting the inequality gives a
path ceiling valid for any subset. Under the [separate-summary
model](gfn_discovery_channels.md#conditional-prices-and-limits)
grant the whole wider screen, one GiB per odd seed about
independent future columns, independent policy coins, adaptive
binary feedback on completed paths and free proof and replay.
As in the [original inversion](gfn_discovery_batch_blocks.md#what-can-finish-in-one-t4-year),
apply the ceiling to the list formed with synthetic misses.
A reply revealing success can halt this policy early.

| Digits | Path ceiling | Gross upper probability | Necessary admission years for 50% | One-year price limit, ms |
| --- | ---: | ---: | ---: | ---: |
| 0,1 | 878,836 | 34.2892% / 34.0121% | 4.083890 / 4.163142 | 1.586744 / 1.556538 |
| −1 to 1 | 988,469 | 37.6427% / 37.3468% | 2.566055 / 2.615852 | 2.525311 / 2.477238 |
| −2 to 2 | 1,229,491 | 44.4281% / 44.0997% | 1.412187 / 1.439592 | 4.588691 / 4.501338 |

The probabilities round upward to four decimal places in
percent. Costs and price limits round to nearest. The independent
rational calculation checks both adjacent path counts, bounds
the gross probability at each ceiling, and confirms that one
fewer than 1,450,424 / 1,465,113 jobs is below half. The
underlying envelope is nondecreasing. For its independent term,
replace the marginal by an upper bound, then use the odd
13-term inclusion-exclusion sum. Upper-bound the dependence
and separate-message terms by the [same 13-term argument](gfn_discovery_channels.md#from-fixed-rows-to-a-selected-list).
Enclose positive exponentials by 16 Taylor terms after the
constant and a geometric tail. Check the upper bound on
\(\log 2\) by the series for \(2\operatorname{atanh}(1/3)\).
Round roots and positive intermediate bounds upward on a
\(10^{-25}\) grid. This implementation uses only the standard
library and does not import the original probability routines.

## Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_batch_paircheck.py
~~~

The M4 check took .06 CPU / .08 elapsed seconds, peak
18,219,008 bytes. A prior potential search took .04 CPU /
.06 elapsed, peak 16,760,832 bytes. No accelerator, cloud,
training or target primality work. The integer proof uses
the published class caps. Its prices are conditional on a
transfer from a [borrowed step price](gfn_branch_roaming.md#result)
to a cache admission. A cheaper
representation, additional staging, information from incomplete
paths or a grouped update can change the comparison.

Credited elapsed saving 0%, speedup 1×. Keep the [full
campaign](gfn_skip_weave.md#campaign-sensitivity) at
112,524.879600 / 113,642.206628 T4-years for
50.008836246% / 50.008867697% modeled discovery and proof,
including screening, preparation, transport, retries, recovery,
deterministic proof, independent replay and audit. Measured
supply is 3,129,803 of 3.6 million through 46 bits. Later
survival, prime law and sustained throughput remain assumptions.
The next test is a representation with a measured admission
price below the necessary threshold or a verifiable grouped
update bypassing the single-bit paths.
