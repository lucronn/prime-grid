# Gaussian Mersenne norms and a base-3 ranking test

## December 21, 2026 · Outcome

The base-3 class missed 4 of the 6 proved primes in the second band.
A separate supply calculation gives **135,538.39 T4-years** of tests
for a modeled 50% chance when pairing these norms with ordinary
Mersenne candidates, plus a proof and replay reserve of 65.63 days.
This optimistic scenario assumes free screening and equal arithmetic
rates. Neither the Gaussian density nor its target throughput has
independent validation. No qualifying prime was tested.

## Candidate and proof

For an odd prime \(p\), set \(u=(p-1)/2\), \(B=2^u\) and
\(s=-(2\mid p)\), so \(s=-1\) at \(p\equiv1,7\bmod8\). Then

\[
 G_p=N_{\mathbb Z[i]}((1+i)^p-1)
     =2^p+2sB+1=(B+s)2^{u+1}+1 .
\]

For an odd composite index \(n\), any proper divisor \(d>1\)
makes the Gaussian expression at \(d\) divide that at \(n\).
The norms increase strictly over odd indices from 3, by comparing
\(2^n+2^{(n+1)/2}+1\) with \(2^{n+2}-2^{(n+3)/2}+1\).
Thus \(1<G_d<G_n\) gives a proper divisor. Only odd prime
indices enter the supply calculation.

The multiplier \(B+s\) is positive, odd and below \(2^{u+1}\).
Choose an odd prime \(a\) with Jacobi symbol \((a\mid G_p)=-1\).
For \(z=a^B\) and \(w=z^B\) modulo \(G_p\), the Proth test requires
\(wz=-1\) if \(s=1\), or \(w=-z\) if \(s=-1\), since the half
exponent is \(B^2+sB\). A pass proves primality by Proth's theorem.
A failure proves compositeness by Euler's criterion for this witness.
The test uses \(p-1\) squarings and at most one extra product.
An unsuccessful search for a witness would leave a candidate unresolved.

Reducing \(G_p\) modulo 3 and 5 and using \(G_p\equiv1\bmod4\)
gives a negative Jacobi symbol at base 3 exactly for \(p\equiv5,7\bmod8\)
and at base 5 exactly for \(p\equiv3,7\bmod8\). No finite fixed
list of bases guarantees a negative symbol across all indices.
Take \(p\equiv1\) modulo 8 and modulo \(2\operatorname{ord}_r(2)\)
for each odd prime divisor \(r\) of a listed base. Dirichlet's theorem
gives infinitely many such \(p\). Then \(G_p\equiv1\bmod r\)
and \(G_p\equiv1\bmod8\) for \(p>3\), so every listed nonzero
base has symbol +1. The primality of these norms remains open.

## Factor screen and an independent congruence check

The two signs multiply to \(2^{2p}+1\). The norm is 1 or 3 modulo 5.
For any prime \(q\mid G_p\), the order of 2 divides \(4p\) and
does not divide \(2p\). Order 4 would require \(q=5\), so
\(\operatorname{ord}_q(2)=4p\) and \(q=4hp+1\). Ordinary
\(M_p=2^p-1\) has order \(p\) at its prime divisors. These properties
give disjoint prime divisors across the paired family, without implying
independence of primality.

For an odd prime \(q=a^2+b^2\), \(a\) odd and \(b\) even, choose
the sign of \(a\) with \(a+b\equiv1\bmod4\). The supplementary
law of quartic reciprocity for the primary Gaussian prime \(a+bi\)
gives, with \(i=-a/b\bmod q\),

\[
 (1+i)^{(q-1)/4}=i^{(a-1-b-b^2)/4}\pmod q .
\]

At least one orientation \(b,-b\) must give exponent 0 modulo 4
if \(q\mid G_p\), since then \((1+i)^p=1\) for a corresponding
root of \(-1\). This test is sufficient at \(h=1\). At \(h=3\),
\(p=3,q=37\) passes but \(G_3=13\).

Both signs agreed with direct modular powers for all 39,175 primes
\(q\equiv1\bmod4\) through one million. There were 9,803 eligible
at \(5\bmod8\) and 7,344 at \(1\bmod8\). At the 2,304 positions
with \(h=1\) and odd prime \(p\), 1,147 hit the norm and 1,157
missed. The direct divisibility screen in the ranking pilot avoids
charging any savings for this identity. Finding a sum-of-squares
representation has a cost.

## Frozen ranking pilot

The original pilot fixed both intervals, the same direct divisibility
sieve and one ranking before computing labels. For every prime index
in each interval, drop proper divisors \(q=4hp+1\) prime for
\(1\le h\le16\). Select the survivors with \(p\bmod8\in\{5,7\}\).
The prediction was enrichment relative to random selection of the
same size among these survivors. Require the one-sided exact
hypergeometric tail below .025 in **both** intervals. No fitting,
tuning or secondary winning class. The score uses two residue classes
of the index. Labels, witness search and the quartic diagnostic are
excluded from scoring. The exact tail enumerates the shuffled-label
null conditional on the margins.

| Prime indices | Dropped | All primes / survivors | Selected primes / selected | Lift | Upper tail | 95% odds ratio interval |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [11,257) | 17 | 13/33 | 7/18 | 0.9872 | .6640 | [.190, 4.869] |
| [257,1025) | 29 | 6/89 | 2/48 | 0.6181 | .9304 | [.035, 3.014] |

Reject this ranking for use. Recall was 53.85% and 33.33%.
The descriptive intervals invert the two inclusive noncentral
hypergeometric tails for selected versus unselected odds, assuming
exchangeability within each group. They are wide. Both bands are
now used, and these probabilities describe a random-ranking control
on fixed finite populations.

For each of 168 rows, including the 46 removed for the audit, take
the first odd prime witness with negative Jacobi symbol. The largest
was 19 in the first band and 17 in the second. Direct Gaussian integer
multiplication checked the norm. The signed GMP test agreed with
Python's direct half-power and GMP's primality predicate on every row.
The Proth witness is the proof. These are implementation cross-checks
on the same data. The positive indices were

- 11, 19, 29, 47, 73, 79, 113, 151, 157, 163, 167, 239, 241
- 283, 353, 367, 379, 457, 997

## Shift reduction and timing

Write \(t=x^2=t_0+2^p(qB+r)\), \(0\le x<G_p\),
\(0\le t_0<2^p\), \(0\le r<B\). Since \(2^p\equiv-1-2sB\)
and \(2^pB\equiv B+s\), a representative is

\[
 y=t_0+(q-2sr)B+sq-r .
\]

The bound \(x\le2B^2+2sB\) gives \(q\le2B+4s+\lfloor2/B\rfloor\).
For \(s=1\), the minimum is at least \(-(B-1)(2B+1)>-G_p\)
and the maximum is below \(2B^2+(2B+5)(B+1)<3G_p\).
For \(s=-1\), \(B\ge8\), \(y\ge0\) and
\(y<2B^2+(2B-4)(B-1)+(B-1)(2B-1)<3G_p\).
At most two corrections suffice.

On an Apple M4, compare against \(y=(t\bmod2^p)+\lfloor t/2^p\rfloor\)
and one correction for \(M_p\). Both use a generic full GMP product.
The first prime of each sign above each threshold was used.
Seed 51927 supplied five random points per method and exponent alongside
five edge cases. All 120 agreed with direct division. Four blocks
alternated method order, with paired starting inputs and eight chained
squares per method. Median Gaussian / Mersenne CPU ratios follow.

| Threshold | Negative / positive sign indices | Pilot ratios | Replay ratios |
| ---: | --- | --- | --- |
| 32,768 | 32,783 / 32,771 | 1.062 / 1.049 | 1.049 / 1.037 |
| 65,536 | 65,537 / 65,539 | 1.033 / 1.040 | 1.026 / 1.040 |
| 131,072 | 131,111 / 131,101 | 1.037 / 1.035 | 1.049 / 1.047 |

On replay, individual ratios above the two larger thresholds ranged
from 1.012 to 1.119. This measures reduction overhead in a short CPU
loop. A specialized cyclic Mersenne transform may avoid the full
product. The cost model gives no speed credit for these timings.

## Conditional supply and costs

Use the [existing exponent sieve and Mersenne model](mersenne.py).
The digit threshold is \(p=332{,}192{,}807\) at either sign.
Here \(p\log_{10}2\) exceeds 99,999,999 by .2508 and the correction
to the logarithm is negligible at both adjacent indices.
The stipulated raw probabilities are

\[
 r_G=e^\gamma\log_2(4p)/p,\qquad
 r_M=e^\gamma\log_2(ap)/p,\quad
 a=6\text{ if }p\equiv1\bmod4,\quad a=2\text{ otherwise}.
\]

The first is an uncalibrated analogy based on the lower bound on
factor size. In the measured-plan range through 369,177,120 there
are 1,879,714 prime indices, of which 939,817 pass the base-3 rule.
All supply estimates use **every** index. The sum of Gaussian raw
probabilities is .290349, an upper bound on discovery probability
at those marginals. Under independence the Gaussian probability
is .251998 and the paired probability is .439380. The larger paired
pool changes supply at short lengths, without increasing any
individual candidate's probability.

Extend whole prime-index prefixes until the sum of
\(-\log(1-r)\) first reaches \(\log 2\), adding both terms for
each pair. Assign both families the same conditional probability
\(83/(\gamma p)\) after trial factoring through 84 bits. This
assumes an idealized survival fraction \(r\gamma p/83\).
Charge every survivor the [archived T4 rate](mersenne.py) of
\(p\,\mathrm{RATE}\,(p/337223773)\log(p)/\log(337223773)\)
seconds, with \(\mathrm{RATE}=27.401922131/4096\).
The paid Gaussian test includes the proof. Allow another test for
independent replay, or two for Lucas–Lehmer proof and replay on a
Mersenne success. Reserves use the largest index in the prefix.

| Pool | Last index | Raw candidates | Expected survivors | Test T4-years | Extra days |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gaussian | 427,419,437 | 4,821,210 | 1,821,158 | 167,190.81 | 42.45 |
| Ordinary Mersenne | 428,158,981 | 4,858,425 | 1,822,803 | 167,689.49 | 85.21 |
| Both | 376,961,909 | 4,548,650 | 1,706,936 | 135,538.39 | 65.63 |

The matched prefix comparison gives 1.2372× or 19.17% less test work.
Of the paired cost, 68,001.62 years are Gaussian. A Gaussian test
cost multiplier of 1.4728 erases the saving at fixed density and
prefixes. The model assumes free candidate preparation, screening
and witness selection, no previous assignments or exclusions, no
retries, and perfect reliability. There is no trained model or
paid inference in these scenarios. Real end-to-end cost remains
unmeasured. The next discriminating checks are a separate
survivor and density census at larger untouched indices and a
matched full-transform comparison with the same error checks.

## Reproduction

Run [the pilot](gfn_gaussian_pilot.py) from the project directory.
Use the raw timing wrapper to retain CPU, wall and memory receipts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with numpy==2.5.5 --python 3.12 \
  python -B gfn_gaussian_pilot.py
~~~

Original separate runs consumed .16 CPU seconds for quartic checks,
.20 for the full pilot with label audits, .53 for supply and .12 for
the arithmetic benchmark. The combined replay used .74 CPU / .80
wall seconds and 56,213,504 bytes peak RSS. No GPU or cloud work.
