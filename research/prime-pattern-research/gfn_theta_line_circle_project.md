# Recovering a prime address from ordinary circle sums

## Protocol before the replay · December 21, 2026

Use the [projection protocol](gfn_theta_line_circle_cofactor.md#follow-up-protocol-for-residue-projections)
on twelve ordinary forms. Check the mixed large sieve
over one to ten distinct ranks and the equality partitions
for two through ten groups. Test a common residue modulo
a power of two and a local rank sum. Also check the
simplification suggested during independent review.
Let the first slot be a prime and the second a Gaussian
hit in the same block. Select any block of odd ordinary
Gaussian mass. Recover a zero-based offset by a single
weighted Gaussian sum there. Charge every squareful
Gaussian hit in the entire panel. Charge any additional
term that can disturb the local sum in a prime-bearing
block, even if the block is never read.

At width \(2^r\) the weight of a second offset a
vanishes modulo \(2^r\) if its valuation plus the
number of distinct prime divisors exceeds r. Compare
a direct split-prime product bound with thinning the
allowed primes and with conditioning on the complete
list below \(2^u\) where \(u=\lfloor B/(3k)\rfloor\),
\(k=r-v_2(a)\). When \(k-1\) small factors occur the
remaining cofactor is prime. This last case came from
the second review after the initial conditioning pilot.
Test r equal to four through seven. Require .500087571661
at .99 density for six with all block parities. Try
five with an adaptive parity tree under a .34 group
concentration bound. Charge the final affine sum and
every visit. Compare to the original 23 replies on
the same starts with the same generic tariff. Use
only exact or outward bounds on the sieve constants.

Check complete tiny supports, heterogeneous sieve
denominators, contaminated, blank and multiple-prime
blocks, independent label truth by division and
direct counts, lost high-valued terms and a last
cofactor of composite type when one factor is absent.
Use no fit, GPU or target test. Aim at one low-priority
M4 CPU second plus independent review and replays.

## A mixed large sieve for the same start

Take the [long interval and notation](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts),
\(n=8388608,\ Y=2^{25},\ B=85849936,\ \lambda_0=.0224,\)
\(L=1+2^{-128}\) and \(D=\lambda_0 B\). Let t distinct
slots each have its own set of forbidden primes above
Y. It suffices to specify the sets through \(2^B\).
At any p there are \(t_p\) forbidden residues of j,
one per slot forbidding that p, since all rank
coefficients are distinct positive integers below Y.
Let \(C_i\) upper bound the reciprocal Euler product
over nonforbidden primes in this range for slot i.
Then the probability over the actual uniform start
that every slot avoids its forbidden primes is at most
\[
               L\,\frac{t!}{D^t}\prod_i C_i .
\]

Indeed, the [additive large sieve](gfn_theta_line_circle_occupied.md#simultaneous-survival-of-several-slots)
uses the local weight \(t_p/(p-t_p)\) for each p
with a forbidden residue. Consider ordered t-tuples
of integers of product at most \(2^B\), with entry i
supported on the primes forbidden in slot i. Group the
harmonic sum by the radical of the product. At p the
possible positive valuations contribute at most
\((1-1/p)^{-t_p}-1\le t_p/(p-t_p)\), so the sieve
denominator dominates the tuple sum. The harmonic mass
through \(2^x\) for entry i is at least
\(\lambda_0 x/C_i\) for \(0\le x\le B\) by splitting
each rough number into two parts. Integrating these
linear lower bounds over the [product simplex](gfn_theta_line_circle_joint.md#recovering-the-whole-simplex)
by successive partial summation gives \(D^t/(t!\prod C_i)\).
In particular a prime slot can use \(C_i=1\), because
every candidate exceeds \(2^B\). This is a joint bound
on arithmetic events. It uses no independence of hits.

## Projecting groups of ordinary forms

Keep both binary signs in each group. Assign the ten
[odd signs](gfn_theta_line_circle_cofactor.md#the-simultaneous-norm-condition)
round-robin to g groups. Write \(C(s)\) for the
reciprocal upper bound computed using the largest s
odd conductors in increasing order. It works for every
union of s signs. For a fixed number of prefix
conductors the integer-count bound increases in each q,
since both the fractional density and the number of
classes increase. The Brun–Titchmarsh bound increases
with the conductor ceiling, or becomes unavailable.
Taking the minimum preserves the comparison.

For each group project the support of its joint count
to the m residue classes of the ranks, each of size
\(b=n/m\). Take the first residue which is positive in
all groups. If every witness assignment to the groups
there uses just one distinct rank, the rank is unique,
even across all assignments. Read its offset by an
ordinary weighted sum modulo b from one group in that
residue. Indeed after charging any surviving full
composite, the unique witness must be prime and has
weight one. A missing common residue on a prime-bearing
panel is impossible with exact projections.

Charge the all-allowed composite bound for twelve
forms and the [nonsquarefree debit](gfn_theta_line_circle_cofactor.md#ordinary-representations)
for each group. For the remaining aliases partition
the groups by equality of their witness ranks. For a
partition \(\mathcal P\) with \(t\ge2\) blocks, a rank
witnessing block J has to satisfy the union of its
signs, say \(s_J\) odd signs. By the mixed sieve the
cost for this partition is at most
\[
          m(b)_t L\frac{t!}{D^t}
          \prod_{J\in\mathcal P} C(s_J).
\]
Here \((b)_t\) counts injections of the blocks into
the residue, with value zero if \(t>b\). Sum over
partitions. Multiplying separate mean list sizes has
no such justification. The [checker](gfn_theta_line_circle_project.py)
builds each partition once by choosing the block
containing the first group and memoizing the rest.

| Groups | Maximum forms per group | First passing binary m | Alias upper | .99 net lower |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 7 | 1,024 | .070533 | .507102 |
| 3 | 6 | 8,192 | .039860 | .537774 |
| 4 | 5 | 16,384 | .066333 | .511298 |
| 5 | 4 | 32,768 | .071751 | .505879 |
| 6 | 4 | 131,072 | .057944 | .519674 |
| 7 | 4 | 262,144 | .056491 | .521115 |
| 8 | 4 | 524,288 | .047570 | .530024 |
| 9 | 4 | 1,048,576 | .037147 | .540435 |
| 10 | 3 | 1,048,576 | .062174 | .515396 |

These m minima refer to this bound and these group
sizes. Exact positive sums would suffice for the masks.
A modular zero need not signal an empty residue.
One independent calculation used the actual groups
\(5,7,43,67,163\) and \(11,13,19,29,37\) for a tighter
two-group estimate near .5131 at 1,024 residues.
All these methods still require a joint product within
each group. The next construction drops that operation.

## A single ordinary circle

Let \(A(N)\) count positive representations as an odd
square plus an even square, in that order. Use the
ordinary count, with no gcd restriction. Charge every
nonsquarefree input having \(A(N)>0\) once for the
whole panel. Otherwise the count is zero if any prime
divisor is three modulo four and \(2^{\omega(N)-1}\)
if all split. Thus its parity is the prime bit.

Use contiguous blocks of \(2^r\) ranks, indexed inside
a block by \(a=0,\ldots,2^r-1\). Select a block of
odd total mass, then read
\[
                 V=\sum_a a A(N_a)\pmod{2^r}.
\]
Each prime contributes its address. For a prime i
charge a distinct slot j in the same block if it
can contribute a nonzero term. Necessarily \(a_j>0\)
and all its prime factors split with
\(\omega(N_j)\le k=r-v_2(a_j)\). For each k there
are at most \(2^{k-1}\) such possible addresses per i.
Two primes in one block are charged in at least one
orientation since at most one address is zero. Outside
the charged events every prime-bearing block is odd
and the moment returns precisely its sole prime address.
Every odd block contains a prime. This covers arbitrary
selection from the odd blocks.

### Split-prime constants without a progression asymptotic

For \(25\le l\le h\le B\) let \(C(l,h)\) denote the
product of \((1-1/p)^{-1}\) over primes one modulo four
between \(2^l\) exclusive and \(2^h\) inclusive.
With \(\eta_u=1/[2(.69314u)^2]\) use
\[
 \log C(l,h)\le\frac12\left(
 \log\frac{1.782h(1+\eta_h)}{1.781l(1-\eta_l)}
 +\frac{6.4}{.69314l}+\frac7{2^{l/2}}\right).
\]
The unsigned log uses [Rosser–Schoenfeld Theorem 8](https://doi.org/10.1215/ijm/1255631807).
For the signed log let \(\chi=\chi_4\) and
\(F(x)=\sum_{d\le x}\chi(d)\Lambda(d)/d\), using
the von Mangoldt function. Expand
\(\sum_{n\le x}\chi(n)\log(n)/n\) by divisors.
The inner sum through \(x/d\) of \(\chi(m)/m\)
differs from \(\pi/4\) by at most \(d/x\) by
alternation. The original sum has absolute value at
most \(\log(3)/3\). Further
\(\psi(x)=\sum_{d\le x}\Lambda(d)\le2x\) by induction
on integers using
\(\psi(n)-\psi(\lceil n/2\rceil)\le
\log\binom n{\lfloor n/2\rfloor}\le n\log 2\)
for \(n\ge4\) and direct smaller cases. Each prime
power above the midpoint contributes its prime to
the binomial coefficient. Thus \(|F(x)|<3.2\).

Partial summation with \(1/\log x\) gives an upper
bound \(6.4/(l\log 2)\) for the signed sum over prime
powers \(2^l<p^a\le2^h\) of \(\chi(p)^a/(ap^a)\).
Changing a cutoff U from powers to their prime bases
costs at most \(2/\sqrt U+1/\lfloor\sqrt U\rfloor\).
For each base through \(\sqrt U\) sum the geometric
tail beyond U, and for larger bases sum \(1/(p(p-1))\).
The two endpoint errors fit under \(7/2^{l/2}\).
Averaging unsigned and signed logs keeps all split
terms and extra nonnegative even powers of inert primes.
The checker rounds the square root in this error down
to \(2^{\min(32,\lfloor l/2\rfloor)}\). Hence
\(C(25,B)<2234\). The same square-progression bound
as before now costs **less than .000291 per panel**.

### Conditioning on the small split divisors

For a fixed pair i,j with i prime, j squarefree and
potentially disturbing at level k, put
\(u=\lfloor B/(3k)\rfloor\). Let f be the product of
all t prime factors of \(N_j\) through \(2^u\).
Then \(t\le k-1\) since \(2^{ku}<N_j\). Condition on
the single start residue for \(f\mid N_j\), keeping
only the other forbidden primes. In the resulting
progression use the following exclusions.

* for i forbid all remaining primes above Y through
  the sieve limit,
* for j forbid the remaining primes through \(2^u\)
  and every inert prime through the limit,
* if \(t=k-1\), the remaining cofactor has exactly
  one prime factor and is greater than \(2^B\), so
  forbid **all** remaining primes through the limit
  for j too.

Set \(B_t=B-tu/2\). The length minus one is at most
\(W/f\), and \(2^{2B_t}\le2^{-128}W/f\). Omitted
primes of f cost at most \((Y/(Y-1))^{2t}\) in
the two harmonic products. All other forbidden
residues remain distinct by the invertible change
of parameter. Summing \(1/f\) over distinct split
factors through \(2^u\) costs at most \(H^t/t!\)
with \(H=\log C(25,u)\). Thus the probability of
this pair is at most \(2L K_k/D^2\), with
\[
 K_k=\sum_{t=0}^{k-1}
   \left(\frac{B}{B_t}\right)^2
   \left(\frac{Y}{Y-1}\right)^{2t}
   \frac{H^t}{t!}
   \begin{cases}
      1 & t=k-1,\\
      C(u,B) & t<k-1.
   \end{cases}
\]
Using upper bounds on H and C the factors at k from
one through seven are at most 1, 10.562, 52.919,
173.079, 415.512, 786.463 and 1,236.707. The panel
loss is at most \(2nL\sum_{k=1}^r2^{k-1}K_k/D^2\).
It charges errors in every possible selected block.

For a comparison, the direct mixed bound uses
\(K_k=C(25,B)\). A second argument retains each split
prime through the sieve limit independently with
probability \(z=k/8\), forbidding the rest at j.
A disturbing pair remains with probability at least
\(z^k\). The expected reciprocal product is
\(\prod_p(1+z/(p-1))\le
\exp(z\log C(25,B)+1/Y)\) by summing the higher
terms against \(1/(p(p-1))\). Divide by \(z^k\)
to get the thinning comparison. The thinning exists
only inside this proof.

## Selection costs and evidence

The full parity vector needs \(n/2^r\) bits. Its
score uses the [same label, gate, sampling and execution assumptions](gfn_theta_line_circle_cofactor.md#paying-for-one-or-two-nominations)
with no prior exclusions, then deducts the square
and pair risks. An alternative applies the [adaptive
parity rule](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies)
to whole blocks. On the all-even path take successive
groups of half the remaining blocks with an implicit
last singleton. Upon an odd result bisect its group
to an odd block. Otherwise use the last block.
This needs at most \(23-r\) parity calls with a
total of at most \(n-2^r\) rank visits. If the
group means have squared sum at most .34 times
the squared total, replace \(1-e^{-t}\) in the score
by \(1-e^{-t+.17t^2}\) for the assumed lower mean t.
The group assumption holds at equal rates. It is
additional for unequal rates, and the full vector
needs no such condition.

| r | Direct pair loss | Thinning loss | Conditioned loss | Full .99 lower | Adaptive .99 lower |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | .151986 | .034740 | .007343 | .658118 | .581487 |
| 5 | .314104 | .129052 | .037504 | .627957 | .551326 |
| 6 | .638340 | .394056 | .151679 | .513782 | .437151 |
| 7 | 1.286813 | 1.023872 | .510759 | .154703 | .078072 |

Values over one are untruncated union bounds. The
last two columns use conditioning. At r equal to
six a complete vector has 131,072 bits, then one
six-bit sum. At r equal to five the adaptive route
needs **18 parity replies and one five-bit affine
sum**. Nominal floors are .517457 for the first
and .554146 for the second. The latter trades five
late parity calls for one wider call. The total
answer size remains 23 bits.

For a [one-year price](gfn_theta_line_circle_cofactor.md#price-and-validation)
after proof, independent replay, generation and the
other 75-day reserves, let S cover all extra setup,
handoff, computation and verification outside the
reader. If Q is the fixed time of a parity request,
V its time per rank, and A the full cost of the final
32-rank weighted request, require
\[
      S+18Q+(n-32)V+A\le10295930.931\ {\rm seconds}.
\]
At identical parity costs the new upper budget beats
the 23-call all-parity comparison at these starts
when \(A<5Q+31V\). Sequential calls fall 17.39%
(1.2105× fewer). The zero-marginal equal-call
ceiling rises from 447,649.17 to 541,891.10 seconds.
The final affine query needs only 31 nonzero weights
but their coefficient values need up to five bits.
A vector or a table of projections also requires
paying for every input read, output and intermediate
operation. No measured price for extracting the
circle coefficients. End-to-end saving 0%, 1.0000×.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_project.py
~~~

The checker matched direct witness assignments for
four group layouts at three widths, and 4,864 tuples
of masks including ten unambiguous cases. All 512
two-slot harmonic denominator tests passed. Among
59,344 local boards containing a prime bit, 2,280
were clear of the specified hazard and all succeeded.
There were 48,602 failures outside the guarantee.
The parity walk passed all 65,812 small trees. Of
1,024 small integers five modulo twelve, 345 were
prime by direct division and 74 had a positive
nonsquarefree circle count. After removing those
74 the four widths supplied 269 clean positive blocks
and 389 with a potential collision. At \(17\cdot11^2\)
the ordinary counts are one and three at −4 and −8.
At \(2405=5\cdot13\cdot37\) and cutoff eight a single
small divisor leaves two split primes. The last
cofactor rule requires its full hypothesis.

An independent derivation checked the two-slot
bound, signed harmonic constant, thinning, the
last prime cofactor and the endpoint budgets.
Separate enumeration passed 187,278 address and
valuation combinations, including 21,590 ordered
two-prime cases. These are arithmetic controls.
No calibration used the small labels. The final
low-priority M4 run took .31 CPU / .33 elapsed
seconds. With the pilot and previous checks the
total was .90 CPU / 1.00 elapsed, peak 21,856,256
bytes. Small exploratory and independent arithmetic
was additional and unmetered. No GPU or cloud use.
