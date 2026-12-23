# Replacing radical cuts by ordinary interval counts on one sampled panel

## Protocol before controls · December 21, 2026

Can one replace both sides of the [radical
split](gfn_theta_line_radical.md) at the actual start
by ordinary comparisons on the coefficients k?
Try to certify simultaneous squarefreeness on a random
panel with \(W>2^{110740000}\), including the
[six-million-bit reduction](gfn_theta_line_rays.md#physical-choices-and-supply).
At the large-square cutoff \(f>2^{110732000}\)
the previous count of possible roots charges an
extra factor about \(2^{3957808}\). Try to cancel
it by summing only over cofactors which are squares
modulo all odd wheel primes. Use a complete-period
bound even at a partial endpoint. Include repeated
prime powers and the congruence at eight.

For 5,420,000 slots test the weaker condition of
agreement only on the total prime indicator, using
the [ordinary parity bound](gfn_theta_line_linear.md#risk-from-ordinary-false-marks).
For simultaneous equality at *every cutoff*, start
with 5,560,000 slots under the .15 group cap and the
same .99 density law. Bound the prime-square tail
by partial summation using only the known prime count
and Rosser–Schoenfeld, with no new large sieve.
Compute the first passing panel for this certificate
if it crosses before \(3n-2=2^{24}\). Charge every
sampler, execution, construction and proof allowance,
and all remaining residue groups.

Check cofactor classes and roots on entire periods
of the 5, 7 and 11 wheels including partial endpoints.
Compare radical pairs, ordinary counts and the
coefficient version at all small prefix ends on
a fully checked panel. Keep a fresh higher wheel for
transfer and require a failed comparison off the
squarefree event. The small tests check identities,
never transfer of the calibrated rates. Target under
one low-priority M4 CPU second, no GPU or cloud.

## Summing the root multiplicity over its actual support

For \(Y=2^{26}\), put \(P=\prod_{5\le p\le Y}p\)
over primes, \(m=\omega(P)\). Consider the
[positive progression](gfn_theta_line_linear.md#two-complete-progressions)
\(N=1+Fwk\), with \(w=w_0+6i\) uniform over W
consecutive valid indices, \(F\) divisible by
\(2^sP,\ s\ge110000000\), and all prime factors
of \(6Fk\) at most Y. Assume \(N<2^{332192835}\)
and \(W>2^{110740000}\). These hold in the [band
construction](gfn_theta_line_rays.md#physical-choices-and-supply)
at \(h=160096403\) with \(s=112000000\) and over
\(2^{111084374}\) starts. They also hold at its
52-million and 43-million common shifts. The
56-million example has a weaker W guarantee.

For \(N=c f^2,\ f>2^{110732000}\), we have
\(c<Q=2^{110728835}\). At a fixed c the number
of possible f is at most \(4\cdot2^m\), since
\(cf^2=1\bmod 2^sP\) and \(f<2^{166096418}<2^sP\).
The last inequality uses the
[25-bit product](quadratic_heath.md#full-target-size-preparation)
and the 1,894,120 primes in the next band, each
above \(2^{25}\), so \(\log_2 P>95000000\).
At each odd p there are at most two roots. The
dyadic modulus gives at most four for odd squares.

Every allowable c is one modulo eight and a nonzero
square at every p in P. There are exactly
\(\varphi(P)/2^m\) eligible classes modulo \(8P\).
Cover the possible c values by complete periods,
including an extra period at the end. Thus the
total number of pairs \((c,f)\) for one k is below
\[
 \left(\frac{Q}{8P}+1\right)
 \frac{\varphi(P)}{2^m}\,4\cdot2^m
   \ \le\ Q/2+4P<Q ,
\]
using the [upper wheel bound](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial).
Each pair fixes at most one w. This cancellation
of all m binary losses uses no primality assumption
on c. The large-square risk is below \(2^{-11165}\).

For \(2^{192}<f\le2^{110732000}\), a hit requires
coprimality to \(6Fk\), so at most one index class
modulo \(f^2\) contributes. Summing \(1/f^2+1/W\)
costs at most \(2^{-192}+2^{-8000}\). Both ranges
together therefore cost below \(2^{-191}\) per slot.
The result is over the specified random start.
It is independent of the subsequent prime model.

## Two different guarantees on the same line

**Ordinary labels alone.** For a false ordinary
one the integer has a unique prime of odd valuation,
so \(c\) can be taken prime. Use the
[small-f Brun–Titchmarsh bound](gfn_theta_line_linear.md#risk-from-ordinary-false-marks)
with the new W guarantee, since the distinct prime
support of \(6Fk\) is exactly the full wheel. The
chance of any false label on 5,420,000 slots is below
\[
 n\left(\frac{1}{.031Y(110740000-384)\cdot.69314}
                 +2^{-191}\right)<3.395\cdot10^{-8}.
\]
This permits the ordinary pair count for the final
interval answers with that probability debit.
Individual subcounts can disagree on a squareful input.

**Simultaneous validity at every cutoff.** For the
lower range take f to be a prime above Y and ignore c.
Use \(1/f^2+1/W\) through \(2^{192}\) and keep
the tiny W rounding term in the same \(2^{-191}\)
tail allowance. By partial summation and the
[Rosser–Schoenfeld estimate](https://doi.org/10.1215/ijm/1255631807),
\[
 \sum_{p>Y}\frac{1}{p^2}
 =-\frac{\pi(Y)}{Y^2}
 +2\int_Y^\infty\frac{\pi(u)}{u^3}\,du
 \le \frac{2\cdot1.25506}{Y\log Y}
       -\frac{3957809}{Y^2}.
\]
The exact prime count comes from the earlier quotient
sieve. The per-slot probability of any square divisor
is below \(1.196679\cdot10^{-9}\). A union bound over
the n slots covers all intervals and cuts, even when
chosen from earlier answers. No independence of square
events across slots is required.

On the squarefree event the radicals equal the ordinary
factors. For any \(1\le X<\sqrt{N_{\min}}\) the double
small term B vanishes in
\(2^{\omega(N)-1}=L_X+A-B\). On any requested interval
I of coefficients the high term summed over I is
\[
 \sum_{\substack{\max(X,Y)<d\le\sqrt{1+H\max I}\\(d,H)=1}}
         [r_d\in I]\,[d^2\le1+Hr_d],\qquad
            r_d=-H^{-1}\bmod d .
\]
Indeed a proper factor exceeds every coefficient, so
the residue determines it exactly. The low term is
\(|I|\) plus the same sum for \(Y<d\le X\).
The trivial one appears once per slot. The complement
therefore has the ordinary smaller-factor boundary
without a radical computation. The [one-row method](gfn_theta_line_rays.md#one-row-of-the-short-congruence)
can impose the same cut after recovering A and B as
actual factors. Counting every surviving pair still
requires the sum over d or its grouped counterpart.
The conditions only justify omitting the gcd or radical
inside these counts when paying the relevant debit.
No unconditional composite exclusion relies on them.

## Costs at calibrated odds

Apply the [25-answer comparison](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
with fresh independent prime columns, independent
terminal decisions, lower mean \(np_{26}\), upper 1.2,
squared group concentration at most .15, plus the
execution, sampling and gate debits there. Subtract
the chosen square-event bound once for the entire panel.
Uniform sampling proves the arithmetic debit. Rate
transfer and concentration remain assumptions.

| Rule | Slots | Nominal floor | .99 floor |
| --- | ---: | ---: | ---: |
| Ordinary replies | 5,420,000 | .504189311591 | .500894676410 |
| Every cutoff | 5,420,000 | .497703349952 | .494408714771 |
| Every cutoff | 5,560,000 | .505925864605 | .502614386622 |

With the unrounded per-slot bound at .99 density the
first passing every-cutoff size in the search range
is 5,516,580 against .500087571661. Adjacent lower
scores are .500087563871 and .500087622251. The
derivative with n of the quadratic comparison before
the square debit is at least
\(p_{26}(1-.15\cdot1.2)e^{-1.2}>3\cdot10^{-8}\),
which exceeds the per-slot debit. Earlier sizes
cannot pass the same formula. The 5,560,000 design
has \(3n-2<2^{24}\), preserving the digit bounds.
Prices use zero prior exclusions and the 112-million-bit
shift with the [deterministic proof and discriminator](gfn_theta_line_linear.md#certificate).
At twice the generic unit tariff, reserves of 75 days
for setup, checkpointing, handoff, retries and incidents,
one proof and separate replay leave 10,295,930.931
seconds for excess setup and all answers. At the
three sizes 5,420,000, 5,516,580 and 5,560,000 this
allows respectively 1.899618, 1.866361 and 1.851786
seconds per purely marginal visit. The generic
direct quotas still cost 1,183,752.515 / 1,195,709.668
modeled T4-years including replay. No interval timing
or saving against the [matched campaign](gfn_wave_quantile.md).

## Reproduction

The [checker](gfn_theta_line_square_tail.py) counted
2, 6 and 30 allowed classes with 8, 16 and 32 roots
respectively for P equal to 5, 35 and 385 on the
reduced \(8P\) modulus. It checked 13,600 cumulative
endpoints including partial periods. Across 54
panels and 160 input occurrences, direct oriented
division and the coefficient rule agreed for every
slot and hence every prefix. All 620 squarefree
cut comparisons matched. At the five squareful
inputs 20 cuts disagreed and four ordinary labels
were false. Twenty occurrences at the 13-wheel
were held for transfer. These are algebraic fixtures.
The hand review independently reproduced the period
count and tail exponents.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_square_tail.py
~~~

M4 .22 CPU / .23 elapsed seconds, peak 20,217,856
bytes. No GPU, cloud or target labels. The next
opportunity is a single-start computation using
the ordinary boundary directly without reading one
answer per residue.
