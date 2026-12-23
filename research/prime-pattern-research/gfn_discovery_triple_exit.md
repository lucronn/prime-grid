# A zero Jacobi test on every three consecutive powers

## Protocol before the control and candidate runs · December 21, 2026

Can signed sums of three states reject enough composites
early to matter? The [earlier fourth-power experiment](gfn_quartic_triples.md#a-conditional-limit-for-randomized-entries)
varied a single entering state. Here use **one witness**
through the entire binary chain, including the initial
one bit and every later multiply. Check the fixed witness
three against a single independent uniform unit of Jacobi
symbol −1 per candidate. Use no zero or nonzero sign to
alter later choices except for the proven stopping rule.

* For \(X=a^e,Y=a^{2e+b},Z=a^{4e+2b+c}\) test the four
  signed values \(X\pm Y\pm a^{[b=c]}Z\). Expect distinct
  ratios of roots over each divisor field. With the current
  wider screen, grant every rejection the entire initial job,
  allow the new witness, verification of its Jacobi symbol
  and all probes for free, and keep all retries, recovery,
  proof, independent replay and audit charged. A preliminary
  arithmetic check suggests under .03% all-in savings for
  the uniform witness even with all four signs at every
  step, under the [additional progression strike cap](gfn_suffix_units.md#counting-the-possible-orders-of-the-literal-three).
  Test this bound for both funded quotas. Also give the
  bound for any single candidate without that cap, and
  for the shorter 79-bit screen. Require an independent
  proof and arithmetic check. Keep the literal witness
  outside the randomized prediction.
* For all odd primes through 43, all residue exponents
  and the four sign choices, check every root ratio and
  require a counterexample without the equal-bit correction.
  Include shortened products and repeated roots. Test
  the local Jacobi conditioning over odd products through
  255, including powers. Check a counterexample to using
  a preselected-probe bound with adaptive coefficients.
* On reduced \(B=16d,\ N=B^L+1\), use odd d prime to
  three, excluding perfect powers. Take the first 256
  rows surviving all primes through 4,095 at each of
  \(L=8,16,32\), starting at 71,000,001, 72,000,001
  and 73,000,001 respectively. Scan at most 20,000
  consecutive integers at each start. Use ascending order
  with Python Random seed 202612212401+L. Draw from
  1 through N−1 until Jacobi −1, discarding every other
  draw including zeros. Use the [reduced exponent](gfn_quartic_triples.py)
  \(H=d^L/\operatorname{rad}(d)\), append \(4L-1\)
  zeros, and evaluate the signed test at **every** triple
  in the resulting left-to-right power. Independently
  verify all retained prime labels by predecessor witnesses.
  Compare against further sieving to 65,535 and 1,048,575
  with exactly the same inputs and stopping policy.
* Implement one four-sign product at each position.
  Check first hits and complete transcript equivalence on
  the first eight rows per level by a separate calculation.
  Include a prime where zero residue must be retained.
  Measure actual stopped and ordinary powering time on
  the paired rows, count every remaining step, and
  record the matched cost of deeper sieving. Give the
  same witness to stopped and unstopped tests. Report
  lossless enrichment separately from timing. This is
  a deterministic composite rule with no fitting.
  Require zero prime losses and at least 1% fewer steps
  plus lower measured total CPU time on both larger
  panels after the deepest common sieve to pursue the
  literal rule. Reserve all later inputs for confirmation
  if it passes. One low-priority offline thread, no
  accelerator, target powers or cloud allocation.

### Refinements before the candidate runs

Use the independent interval form of Brun–Titchmarsh with
\(w=\lfloor K/64\rfloor\) as well as the initial estimate.
For literal three, the four unrotated trinomials at the
first t bits can be considered as ordinary integers, even
if the power computation itself would have wrapped.
The sum of their bit lengths controls how many large
progression primes can divide any of them. Apply the
same additional strike cap and test t = 24, 32, 40, 48
and 56. Find the last t for which this method rules out
.01% all-in savings. Do the same calculation for arbitrary
powering paths starting at three with t multiplications
and at most four signed unit-coefficient comparisons per
step, permitting any previous three powers in a comparison.
Prefix selection must be independent of the unseen strikes.
No new samples are needed for this calculation.

### Follow-up protocol after the paired trials

The individual-sign calculation met the .03% criterion on
the wide screen. The literal trial missed both cost gates.
Keep all observations fixed. Test a sharper limit on the
randomized arm by counting signs in one multiplicative
group. Estimate the number of distinct ordered ratios on
the line \(1+P+T=0\) when both coefficients can be either
sign. Test all primes through 43, all corrected triples above
and the nonsquare half for primes that are 1 modulo 4.
Require exact agreement with enumeration of witnesses and
a count consistent with all three forbidden ratio subgroups.

A reviewer pointed out that local Jacobi bias requires
\(N=qz^2\). In that case q has the same quadratic signs
as N at small screened primes. Use the odd primes through
31 with product P, including the case of 3 alone, and give
a comparison using no sign information. This refinement
assumes the marginal strike cap after fixing those signs.
The exceptional witness lies in the nonsquare coset, so
also test the smaller ratio group. Retain the same interval
length and both screen cutoffs. Give two payments per hit,
the entire job and the remaining chain at the slower rate
plus 60,000 seconds. Predict less than .01% gross savings
at the wide cut even with a full job refunded and less
than .005% with remaining work only. Require independent
checks. These calculations involve no more candidate runs.

## Rejection and the field calculation

A zero Jacobi symbol on a residue strictly between zero
and N proves compositeness. Compute the product
\[
 ((X+Y)^2-Z'^2)((X-Y)^2-Z'^2),\qquad Z'=a^{[b=c]}Z.
\]
If its residue vanishes, inspect each of the four sums
separately. A whole-modulus zero can occur for a prime,
as in \(1+1+3=0\bmod 5\). A nonzero symbol permits the
ordinary power to continue. The correction affects only
the observation.

At a prime divisor q and a unit witness x, divide by X.
One signed equation has the form
\[
 1+s x^u+t x^v=0,\qquad
 u=e+b,\quad v=3u+c-b+[b=c].
\]
The difference \(v-3u\) is 1 or −1. More generally take
any two coprime positive exponents and any two fixed nonzero
coefficients. For roots x and rx, the two equations determine
\(x^u,x^v\) uniquely unless \(r^u=r^v\). In that case
consistency requires both ratios to be one, forcing \(r=1\).
Otherwise Bézout recovers x uniquely. Thus R distinct roots
give \(R(R-1)\le q-2\), whence \(R<\sqrt q+1/2\).

The correction matters even on split primes. At q = 457
the positive signs and exponents 24, 72 give 24 roots,
so 552 ordered pairs have only 455 possible ratios.
Changing 72 to 73 leaves two roots. Also, choosing the
coefficient of \(x^2\) to be \(-(1+x)/x^2\) after seeing
x forces a zero for all 41 inputs other than 0 and −1 at
q = 43. The bound needs a fixed menu independent of x.
For stopping based solely on these rejection flags it
suffices to use the menu on the path with no rejection.

## From one sign to one job

For \(N=(16d)^{2^{23}}+1\) we have \(N=m^2+1\) strictly
between successive squares. The Jacobi character takes
each sign on half the units. Before conditioning on its
value the projection to any divisor field is uniform on
the units. Conditioning costs at most a factor two.
One common random witness may be reused throughout.
All bounds sum unconditional probabilities over the fixed
menu, so they require no independence between observations.

Every prime divisor has \(q=1+A k,\ A=2^{24}\) by the order
of the base. Use \(K=13\cdot2^{56}-70383=936748722492992785\)
to allow for the [incomplete tail](gfn_wave_extend.md#observations-and-bounds),
\(Q=AK,\ H=333192839\) and \(c=(\sqrt{Q+1}+.5)/\sqrt Q\).
For each fixed N passing that screen there are at most
\(\lfloor H/\log_2 Q\rfloor=3980777\) distinct divisors
that are prime. Thus a single signed probe has probability
at most \(2c\lfloor H/\log_2 Q\rfloor/\sqrt Q<
2.008290\cdot10^{-6}\). This worst case gives only the
trivial bound over the whole menu.

For the estimates below add the [marginal strike hypothesis](gfn_suffix_units.md#counting-the-possible-orders-of-the-literal-three).
In the ensemble of screened rows, conditional on selection,
screen and the public information used to fix the queries,
each remaining progression prime has probability at most
\(1/k\) of dividing the candidate. This extrapolation to
all k beyond the cut is a separate modeling assumption.
It is not an empirical law for the particular integers.
For one signed probe the union bound becomes
\[
 \frac{2c}{\sqrt A}
 \sum_{\substack{k\ge K\\1+Ak\ {\rm prime}}}k^{-3/2}.
\]
For the number of terms through x the
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
gives \(4(x+1/A)/\log x\) from the origin. Integrating
against \((3/2)x^{-5/2}\) from K gives at most
\(12(1+1/Q)/(\sqrt K\log K)\) for the sum.
Starting at \(1+A(K-w),\ w=\lfloor K/64\rfloor\)
bounds the count by \(4(x-K+w)/\log w\), improving the
sum bound to \((8+12w/K)/(\sqrt K\log w)\).

This gives \(1.109703\cdot10^{-13}\) per sign and
.000147897950 per job at \(4H\) signs, versus .000194981048
from the origin. Give each hit the entire initial job at
2,400,000 T4 seconds. The [chain tariff](gfn_discovery_stop.md#primary-and-retry-prices-on-stopped-paths)
fits even at H slower steps plus 60,000 seconds of overhead
since \(26787+318\cdot80+4106<60000\). Leave all retries,
recovery and audit provisions in place. Under the
[funded comparison](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 1,562,267 / 1,578,064 jobs, this gives gross expected
savings ceilings of 17.572142 / 17.749824 T4-years,
.015616254% / .015619070%. The allowance averages under
266.33 ns per scheduled signed slot. At \(K=2^{55}\) it
would give 98.195848 / 99.188764 years with the same
reference counts. This is sensitivity to the sieve cutoff,
with no new feasibility calculation at 79 bits.

## Counting all four signs together

For a subgroup of order m containing −1 take witnesses in
one of its cosets. Consider the pairs
\((s x^u,t x^v)\) as x varies and s and t take both signs.
They fill a translate of a group of size \(2m\). Its
parameterization has kernel of size two, since
\(x^{2u}=x^{2v}=1\) forces \(x=\pm1\) and then fixes the
signs. If R image points lie on the line \(1+y+z=0\),
there are exactly \(2R\) matching witnesses. Indeed two
sign choices for the same x would force a zero term or
\(1=-1\).

As above, distinct points give unique ordered ratios,
now in the image group. A ratio with either coordinate
one or with both equal would force identical points.
The three forbidden subgroups have respective sizes
\(2\gcd(j,m/2)\) for \(j=u,v,v-u\), by solving
\(x^j=\pm1\) and dividing out the kernel. They intersect
pairwise just at identity, so
\[
 R(R-1)\le 2m+2-2\sum_{j=u,v,v-u}\gcd(j,m/2).
\]
In particular the root count is below \(2\sqrt{2m}+1\).

The local witness is uniform on all \(q-1\) units unless
q is the only prime of odd multiplicity in N. This follows
by balancing the independent local Jacobi signs in the
Chinese remainder decomposition. In the exceptional case
\(N=qz^2\), the witness is uniform on the nonsquares and
\(m=(q-1)/2\) is even. Write \(d_Q=\sqrt{1+1/Q}\).
For one four-sign position use the following coefficients
divided by \(\sqrt{Ak}\), rounding the numerator up via
\(\sqrt q/\sqrt{q-1}\le d_Q\).
\[
 C_0=2\sqrt 2\,d_Q+1/\sqrt Q,\qquad
 C_1=(4-2\sqrt2)d_Q+1/\sqrt Q .
\]
Charge \(C_0\) always and \(C_1\) only when the exception
is possible.

Let P be the product of h distinct odd screened primes.
Under the exception \((q/\ell)=(N/\ell)\) at each such
prime \(\ell\). Once these signs are fixed, there are only
\(\varphi(P)/2^h\) allowed progressions modulo AP. Use
the same strike hypothesis conditional also on these
signs. Applying the same interval argument on these
progressions replaces the logarithm for the second term
by \(\log(w/P)\) and divides the term by \(2^h\).
Thus the probability of a hit at one position is at most
\[
 r_P=\frac{8+12w/K}{\sqrt Q}
 \left(\frac{C_0}{\log w}+
       \frac{C_1}{2^h\log(w/P)}\right).
\]
P = 1 needs no auxiliary signs. For P = 3 the sign is
already fixed since \(3\nmid d\) and \(N\equiv2\bmod3\).
The last row uses every odd prime through 31.

At position \(i=0,\ldots,H-1\) allow even nonexistent
observations to earn \(60000+(H-i)t_p\) seconds, with
\(t_p=.00651993273160819188\) seconds. Averaging these
upper allowances gives 1,146,197.451727 seconds rounded
up. Multiply by \(H r_P\) to bound expected gross savings
per job. This weights every possible first hit without
assuming that its location is uniform.

| Cut | P | Job hit upper | Whole-job refund, T4-years | Remaining work, T4-years |
| --- | ---: | ---: | ---: | ---: |
| Wider | 1 | .000073948975 | 8.786071 / 8.874912 | 4.196072 / 4.238501 |
| Wider | 3 | .000063448753 | 7.538512 / 7.614739 | 3.600260 / 3.636664 |
| Wider | 100280245065 | .000052356032 | 6.220557 / 6.283457 | 2.970828 / 3.000868 |
| 79 bits | 100280245065 | .000292668642 | 34.772725 / 35.124333 | 16.606837 / 16.774759 |

For the wide cut with all ten signs this leaves at most
**.002640157% / .002640633%** of the funded comparison,
or 1.000026403× / 1.000026408× on that denominator.
Even free witness selection, no surcharge for multiplying
by a large witness and free checks allow only 60.010350
seconds per job, averaging 180.107 ns per scheduled
four-sign position. This is an average over all slots.
The result bounds expected recoverable work, without
granting a reduction to a hard funding ceiling.

## How far the literal witness bound reaches

Three signed odd powers of three have odd sum, hence give
a nonzero ordinary integer. At binary position i counting
from 1, each exponent including the correction is at most
\(2^i\). Each observation has absolute value at most
\(3^{2^i+1}\). The product over all four signs at positions
3 to t has log base three at most
\(L=4(2^{t+1}-8+t-2)\) for \(t\ge3\).
For any chain starting at 3 with t products, each product
at step i has exponent at most \(2^i\). Allowing up to
four signed triples of any saved powers at each step
instead gives \(L=4(2^{t+1}-2+t)\).

For a fixed unfolded menu at most \(L\log3/\log Q\)
distinct primes above Q can divide these integers. Under
the same conditional strike cap the total probability is
at most \(\min(1,L\log3/(K\log Q))\). This covers the
actual modular residues even when the powers have wrapped.
It requires a preselected menu independent of future strikes.

| t | Probability upper, both menus | Whole-job saving ceiling, nominal / stress |
| ---: | ---: | ---: |
| 24 | 2.714e−12 | 2.865e−10% / 2.866e−10% |
| 32 | 6.946e−10 | 7.334e−8% / 7.336e−8% |
| 40 | 1.779e−7 | .000018775% / .000018779% |
| 48 | .000045520 | .004806320% / .004807187% |
| 49 | .000091040 | .009612639% / .009614373% |
| 50 | .000182079 | .019225278% / .019228745% |
| 56 | .011653004 | 1.230418% / 1.230640% |

The bound first exceeds .01% at step 50 for both menus.
The rest of the literal chain requires separate evidence.

## Paired literal and randomized trials

All 36 primes passed every check. A successful label used
the complete prime support of the base and a predecessor
certificate, and the FLINT primality decision agreed on
all 768 rows. The last d in each level was 71002661,
72001555 and 73001563. The witness draws numbered 528,
493 and 468 respectively. The [replay](gfn_discovery_triple_exit.py)
binds the three checksums to d, label, sieve depth,
witness and first hit. For every hit and the first eight
rows at each level it independently checks the entire
sequence against four individual integer gcds.

Each row below is a paired comparison at the same sieve
depth. Read pairs as literal 3 / random. Steps count bits
after the leading one. Timings are seconds of local CPU
on those rows, with the ordinary and instrumented arms
receiving identical initial states.

| L | Sieve through | Rows | Primes | Hits | Ordinary steps | Steps saved | Ordinary CPU | Stopped CPU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 4095 | 256 | 20 | 7 / 5 | 54607 | 451 / 553 | .005664 / .006300 | .071125 / .070612 |
| 8 | 65535 | 189 | 20 | 0 / 0 | 40317 | 0 / 0 | .004177 / .004658 | .052919 / .052697 |
| 8 | 1048575 | 153 | 20 | 0 / 0 | 32637 | 0 / 0 | .003390 / .003772 | .042922 / .042632 |
| 16 | 4095 | 256 | 13 | 14 / 8 | 116300 | 3892 / 1630 | .018723 / .023313 | .281413 / .297806 |
| 16 | 65535 | 178 | 13 | 0 / 0 | 80860 | 0 / 0 | .013009 / .016178 | .202743 / .209956 |
| 16 | 1048575 | 138 | 13 | 0 / 0 | 62681 | 0 / 0 | .010084 / .012532 | .157191 / .162552 |
| 32 | 4095 | 256 | 3 | 21 / 15 | 239706 | 11689 / 10805 | .081961 / .110118 | 1.236509 / 1.299823 |
| 32 | 65535 | 193 | 3 | 1 / 1 | 180698 | 43 / 924 | .061660 / .083063 | .980212 / 1.021874 |
| 32 | 1048575 | 153 | 3 | 0 / 0 | 143258 | 0 / 0 | .048946 / .065810 | .778257 / .813676 |

Literal enrichment was 1.0281124× / 1.0578512× / 1.0893617×
at the shallow cut. Ordinary sieving to 65,535 alone
achieved 256/189, 256/178 and 256/193, with the same prime
retention. The incremental gcd CPU for the three successive
cuts was .001128 / .000614 / .005515 at L = 8, .000770 /
.000675 / .003027 at L = 16 and .000463 / .001065 /
.002452 at L = 32. These exclude setup of the shared prime
lists and products. Total run costs below include generation,
labels and cross-checks. They involve no training or inference.

After the deepest cut the retained 444 rows included all 36
primes. Both probes gave 1× enrichment, zero steps saved
and higher measured CPU in every panel. Retire the literal
rule under the stated gates. These are finite counts on
three fixed ranges with nested sieves. They establish
neither a target-size hit frequency nor an independent
sample of 888 rows. No additional confirmation set was used.

## Controls and reproduction

The finite checks passed 4,256 corrected signed equations,
2,400 ordered ratios, 142 repeated roots and 189 local
Jacobi marginals, including 67 proper restrictions.
The four-sign check covered 1,064 full groups with 3,680
matching witnesses and 2,368 image ratios, plus 544
nonsquare cosets with 880 matches and 96 ratios. An
independent calculation reproduced those counts, the
interval estimates and remaining-work prices. Independent
enumeration also matched all literal labels, first hits
and steps on the two larger panels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_triple_exit.py
~~~

One low-priority M4 thread used 8.00 CPU / 8.42 summed
elapsed seconds, peak RSS 91,242,496 bytes, including
the two short calculation replays. Independent completed
checks used 1.59 CPU / 1.76 summed elapsed seconds,
peak RSS 45,252,608 bytes. A separate counterexample
search was interrupted after approximately 15 CPU seconds.
No target powers, GPU or cloud allocation.

Credit 0% savings and 1×. The conditional funded costs
remain 112,524.691365 / 113,642.000729 T4-years including
generation, sieve, transport, tests, faults, recovery,
proof, independent replay and audit. Neither the modeling
assumption on later divisors nor the hardware tariff has
been established at campaign scale. A useful next test
needs information beyond isolated zero observations,
such as a necessary joint relation specific to literal
three or an independent reduction in full-power cost.
