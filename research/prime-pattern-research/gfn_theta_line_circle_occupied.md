# Occupied slots and the cost of sampling two-square representations

## Protocol before the controls · December 21, 2026

An [average near one](gfn_theta_line_circle_output.md)
could indicate near-uniform coverage of the slots or
many empty slots with many records on the rest. Test
whether at most one in 800 slots in expectation on the
43-million row and at most one in 750 on the 49, 52
and 55 million rows have a primitive representation.
Use the necessary absence of any inert prime and a
large sieve over the start. Test the distinction between
sampling an occupied slot uniformly from the whole
population and sampling one pair uniformly. Compare
prime rates using the same prime population in each.

For a high probability bound, try orders 1 to 16 of
the count of distinct occupied slots in a panel.
Target fewer than 50,000 survivors outside probability
.01, permitting arbitrary dependence between the
survivors and the prime labels. Grant exact identification
for this test, then charge one full deterministic proof
test per survivor, independent replay of one winner,
the same 75 days and all remaining costs. Compare to
the same population and direct quota at 50% with the
same risk debits. Keep extraction unpriced if unresolved.

Check the split and inert harmonic inequalities by direct
enumeration, the joint large sieve on small progressions
using exact survivor counts and the denominator by
literal prime subsets. Check distinct-root failures
when two slots coincide modulo a sieving prime.
On independent small prime panels compare the entire
set of occupied slots, the point-weighted population
and primality by division. Include repeated split
primes and an inert square as controls. Use one low-
priority M4 CPU thread, under one CPU second, no cloud
or physical candidates. No algorithmic gain for
sampling or indexing a support is assumed.

## The set to index

Take the [passing designs](gfn_theta_line_circle_output.md#which-rows-pass)
with 5,420,000 slots and more than \(2^w\) uniform
starts per design. All slots are one modulo four and
have no prime divisor through \(Y=2^{26}\). Let \(U\)
count slots at the selected start with at least one
primitive two-square representation. Any prime in the
panel belongs to this set, with exactly one representation
in the positive odd-first orientation. An inert prime
\(p=3\bmod4\) dividing a norm forces both coordinates
to vanish modulo p, so its presence rules out primitivity.
Conversely an integer here having only split prime factors
has a primitive representation by assigning each complete
prime power to one conjugate. Ordinary representations
can also occur with an inert prime to an even power.
This distinction matters for identifying U.

### An elementary harmonic lower bound for inert primes

For an integer b define \(I(b),S(b)\) as sums of \(1/d\)
through \(2^b\) over integers with prime factors above Y
that are all inert or all split respectively. Include one
in each. With the [rough harmonic slope](gfn_theta_line_hit_volume.md#harmonic-bounds)
\(\lambda\) and its lower bound \(\lambda_-\), we have
\[
                  I(b)S(b)\ge G(b)\ge\lambda_- b.
\]
The first inequality takes the unique split-inert
decomposition of each rough integer and enlarges the
two ranges independently.

Write \(r=1*\chi_4\) for Dirichlet convolution, including
\(\chi_4(2)=0\). This nonnegative multiplicative function
equals the divisor count on split-only integers.
Consequently
\[
 S(b)^2\le\sum_{\substack{d\le2^{2b}\\d\ {\rm rough}}}
                      \frac{r(d)}{d}.
\]
To bound this last sum retain the small-prime part of r
as well. At height \(2^v,\ v=100000\), the mass of
Y-smooth integers with weights \(r(d)/d\) is at least
\[
 \left(1-\frac{112}{v}\right)
 \prod_{p\le Y}(1-1/p)^{-1}(1-\chi_4(p)/p)^{-1}
 =\frac{1-112/v}{V C/(\pi/4)},
\]
where \(V=\prod_{p\le Y}(1-1/p)<.06243971/2\) and
C is the [signed circle product](gfn_theta_line_circle_mass.md).
Indeed the unrestricted product defines a probability
after normalization. The mean binary log under that law
is at most \(2\sum_{p\le Y}(\log_2p)/(p-1)\), by
differentiating each local geometric factor. This is at
most \(4\sum_{p\le Y}(\log_2p)/p\le4(26+2)\)
by the [factorial and central binomial argument](gfn_theta_line_hit_volume.md#suppressing-the-large-common-divisors).
Apply Markov.

Multiply the rough sum by the truncated smooth sum.
Every product occurs at most once by unique factorization
and is at most \(T=2^{2b+v}\). The unrestricted sum obeys
\[
 \sum_{d\le T}\frac{r(d)}d
 =\sum_{a\le T}\frac1a\sum_{m\le T/a}\frac{\chi_4(m)}m
 \le\frac{\pi}{4}(1+\log T)+1 .
\]
The next term of the alternating odd reciprocal sum has
size below \(a/T\). Thus
\[
 I(b)^2\ \ge\
 \frac{(\lambda_- b)^2(1-112/v)}
 {[(2b+v)\cdot.69315+1+4/3]\cdot(.06243971/2)\cdot1.000223}.
\]
This uses only the finite product, not extrapolation of
a measured residue bias to larger primes.

## Simultaneous survival of several slots

Let \(B=\lfloor(w-128)/2\rfloor,\ X=2^B\).
Fix t distinct slots in advance, \(1\le t\le16\).
For each inert prime \(Y<p\le X\), every slot forbids
one residue of the start index because \(6Fk\) is
invertible modulo p. These residues are distinct. A
collision would force p to divide a nonzero coefficient
difference smaller than Y. For all t slots to be occupied,
every such prime's forbidden residues must be avoided.

For clarity let A be the set of surviving start indices.
At p use a function equal to one on allowed residues and
\(-(p-t)/t\) on forbidden residues. It has mean zero and
mean square \((p-t)/t\). For a squarefree product d of
these primes the product function has Fourier support
on primitive fractions of denominator d, by CRT and the
zero means. It equals one on A. Parseval and Cauchy–Schwarz
therefore give
\[
 \sum_{a\bmod d}^{*}
 \left|\sum_{j\in A}e^{2\pi iaj/d}\right|^2
 \ \ge\ |A|^2\prod_{p\mid d}\frac{t}{p-t}.
\]
Include the constant at d equal to one. For \(d\le X\)
the frequencies have circular spacing at least \(X^{-2}\).
The [additive large sieve](https://doi.org/10.1112/S0025579300004708)
bounds the sum on the left over these d by
\((W-1+X^2)|A|\). Hence
\[
 \Pr(\text{all t occupied})\le
 \frac{1+2^{-128}}{\sum_{d\le X}^{*}\prod_{p\mid d}t/(p-t)}
 \le\frac{1+2^{-128}}{I(\lfloor B/t\rfloor)^t},
\]
where the starred denominator includes only those
squarefree products. For the second inequality expand the
harmonic power over t ordered inert-only integers. Their
product is at most X. Group by its radical d and remove
the size restrictions within each group. The contribution
at p is \((1-1/p)^{-t}-1\le t/(p-t)\) by Bernoulli's
inequality. No independence of slot labels or divisibility
events is used.

For \(n=5420000\), summing over t-subsets gives
\[
 \Pr(U>m)
 \le\frac{\binom nt(1+2^{-128})}
          {\binom{m+1}t I(\lfloor B/t\rfloor)^t}.
\]
At t equal to one one also obtains the mean upper bound
without a threshold. The [rational checker](gfn_theta_line_circle_occupied.py)
rounds the lower bound on I down to thousandths and
finds the smallest certified cap with risk at most .01.
Each row's minimum among orders 1 through 16 is at nine.
The displayed probabilities are rounded upward.

| Common shift | B | Mean U upper | Cap m | Overflow upper | Test and replay T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 43M | 61,548,097 | 6,692.54 | 33,604 | .009998 | 7,870.544 |
| 49M | 55,542,123 | 7,045.41 | 35,387 | .010000 | 8,288.125 |
| 52M | 57,048,058 | 6,951.72 | 34,914 | .009998 | 8,177.348 |
| 55M | 55,548,097 | 7,045.03 | 35,386 | .009998 | 8,287.891 |

Exactly the same upper bounds apply to a superset
defined by absence of inert primes through X. The
harmonic powers at order t only require inert primes
through \(2^{\lfloor B/t\rfloor}\) in each component,
so for the cap alone the sieve may end there. These
cutoffs are enormous. No scan through them is priced
as cheap.

## The effect of duplicates on prime yield

Let p be the actual prime fraction over **all** pairs
of start and slot, with both coordinates of the draw
uniform. Conditional on at least one prime existing,
the following ratios hold for the finite population.

* Sampling one of all primitive representation records
  uniformly gives prime fraction \(p/\mathbb E a_*(N)\).
  The [primitive mean](gfn_theta_line_circle_output.md#primitive-output)
  places its multiplier between .999777 and 1.000227.
  Every prime contributes one record. Composites can
  contribute many. A generator uniform on records would
  give at most .023% relative enrichment here.
* Sampling uniformly from the distinct occupied slots
  across the whole population gives \(p/(\mathbb E U/n)\).
  The multiplier exceeds 800 on the 43M row and 750 on
  the other three. On the 43M row the average number
  of primitive records per occupied slot exceeds 809
  using the unrounded mean bounds. Selecting a start
  uniformly and then selecting uniformly among its
  occupied slots uses a different weighting.

Neither sampling law is supplied by the counting argument.
The support bound can instead be used on a single start
without needing to sample occupied slots uniformly.

### Conditional test budget

Assume the [same 26-bit model](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
for prime yield and execution, fresh columns, independent
terminals, total mean in \([np_{26},1.2]\) and zero prior
exclusions. If all occupied indices can be obtained,
abort above the listed cap, otherwise test each retained
slot. The support has perfect prime recall. At most
.01 is lost to overflow regardless of its dependence on
primality. The all-slot probability floor after that debit
is .514617046256 / .511058472770 nominal / .99. It uses
\(1-\exp(-np_{26})\) before the gate, sampler, execution
and overflow charges. No group concentration assumption
is needed.

The table's years include 75 days for generation,
incidents, retries, checkpointing and handoff, m
[deterministic tests](gfn_theta_line_linear.md#certificate)
and one independent replay at 7,390,834.534344016
modeled seconds each. Add the full cost of obtaining
and checking the support, extra setup and any overruns.
The [direct same-family comparison](gfn_theta_line_square_tail.md#costs-at-calibrated-odds)
needs 5,054,419 / 5,105,474 tests and one replay to
clear the common 50% target under equal rates, giving
1,183,752.515 / 1,195,709.668 T4-years. The first row
reduces the nominal **test and reserve component** by
99.335% or 150.40×. Against the [current competing campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
the total extraction and other excess costs would need
to be below 104,834.424 nominal T4-years to save time.
Even free identification leaves this cap-based test
budget far above one year. A full parity stream has
the [different cost target](gfn_theta_line_circle_output.md#conditional-cost-of-consuming-the-stream)
because only its winner needs proof. No end-to-end
speedup is credited.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_occupied.py
~~~

The four controls through 5, 7, 11 and 13 checked
42 rough integers and 73 split-product counts.
At 8,191 consecutive starts, the last of 2, 3, 4 and
5 successive joint sieves left 3,656, 3,671, 3,864
and 3,136 starts. The harmonic tuple majorants and
the large-sieve inequalities held at every order.
All four repeated-residue controls broke the claimed
two-slot bound when distinctness was dropped.

For integers 17 modulo 24 from 12,288 to 24,575
there were 512 slots, 305 occupied, 487 records and
165 primes. On 24,576 through 49,151 the counts were
1,024, 588, 980 and 284. Each prime had exactly one
record. The split square 25 has the primitive pair
\((3,4)\), while \(17\cdot7^2\) has no primitive pair.
These are identity checks at small size. No sampling
rates are transferred from them.

First run .12 CPU / .13 elapsed M4 seconds, peak
21,692,416 bytes. Independent review reproduced the
four order-nine caps, their overflow bounds and the
costs, and checked the smooth mass and radical comparison.
No physical candidate, GPU or cloud.
The open problem is recovering occupied indices without
charging for all the absent slots, repeated records or
the full prime range of the inert sieve.
