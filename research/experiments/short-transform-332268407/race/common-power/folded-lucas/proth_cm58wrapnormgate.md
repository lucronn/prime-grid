# Candidate-dependent rational screens have a common set of possible divisors

For the family
\[
 M=332192807,\quad C=29\cdot2^M,\quad F(X)=1+CX^2,\quad
 n_i=F(s_i),\quad s_i=3073+6i,\quad 0\le i<2^{26},
\]
even a formula that uses the candidate's own \(s_i\) can have a
fixed set of possible prime divisors. The construction below gives
this set for rational circuits, including failed modular inversions.
Under the [independent sieve model](proth_cm58wraprange.md), testing
**every** shifted Lucas expression in (4) up to the common period
has modeled odds gain below **20.898**. The general circuit bound
also covers predeclared tables with an entry for every index.
[Replay](proth_cm58wrapnormgate.py)

## Eliminate the input once

Let \(W^2=-58\), \(D=58\cdot2^{(M-1)/2}\). Then
\(D^2=58C\) and \(F(W/D)=0\) exactly. Work with elements
\(a+bW\) in \(\mathbb Z[W]\), of norm \(a^2+58b^2\).
For each label there is a ring map
\[
          W\longmapsto Ds_i\bmod n_i .                          \tag{1}
\]
Indeed \(D^2s_i^2+58=58n_i\). Both \(D\) and 6 are units
modulo every \(n_i\). The same symbolic inputs
\((W:D)\) and \((W-3073D:6D)\) therefore represent \(s_i\) and
\(i\) on all labels, where a pair denotes numerator and denominator.
If a prime \(p\mid n_i\) kills an element under (1), it divides
that element's integer norm.

Take a fixed circuit with at most \(r\) binary gates and \(2r\)
input pairs, including constants. Allow \(+,-,\times,/\) modulo
the candidate, with division requiring an invertible divisor.
GCDs of the inputs or computed values may expose a proper divisor.
The circuit can use the outputs of any previous gate. For two
pairs \((A:B),(E:J)\), use
\[
     (AJ\pm BE:BJ),\qquad (AE:BJ),\qquad (AJ:BE)
\]
respectively. Keep these representations without canceling.
Until an inversion fails, every active denominator is a unit.
Failure while inverting \(E/J\) can expose a prime dividing the
image of \(E\). All later denominators are products of input
denominators and earlier numerators.

Form \(H\) from the norms of both components of each input and
the numerator of each gate, omitting algebraic zeros. An algebraic
zero specializes to zero everywhere and gives the full GCD on a
valid path. Division by such a value is undefined. Every proper
GCD obtained in the stated computation has all its prime divisors
in \(H\). The assertion concerns factor detection. A separate
rejection rule using other information needs its own analysis.

## Circuit size and branching

Suppose each initial component has complex magnitude at most \(2^h\)
with \(h=M+100\). This allows the inputs above and constants as
large as \(C\). If the current magnitude bound is \(b\ge2\), the
next bound is \(2b^2\). Thus gate \(j\) has log-base-two magnitude
at most \((h+1)2^j-1\). Each norm doubles that logarithm. Summing
the individual gate bounds gives
\[
 \log_2 H\le 8rh+4(h+1)(2^r-1)<2^{r+31}\qquad(r\ge4).             \tag{2}
\]
Here \(r/2^r\le1/4\) and \(6(h+1)<2^{31}\). Smaller circuits
can use the four-gate ceiling. A fixed menu of at most \(2^b\)
complete circuits uses the product of their supports, so one can
take \(y=\max(70,r+31+b)\) in the bound for
\(\log_2 H\le2^y\). This includes adaptive paths through a decision
tree with at most \(2^b\) leaves, provided the complete menu and
its constants are fixed in advance.

The probabilistic interpretation uses independent uniform local
residues \(S_p\bmod p\) for a modeled composite, one for each
trial prime \(p>B=947918838\). A hit at \(p\) requires
\(F(S_p)=0\). Give a screen both roots at every split prime
dividing its support and retain all primes.

* A table with \(2^{26}\) entries qualifies for the per-row
  estimate if the chosen row is independent of the local draws.
  Condition on the row and use (2).
* Even when row selection uses the draws, an entire menu fixed
  independently of them qualifies for the union estimate with
  \(b=26\). A successful row still needs a hit in that fixed union.
  The bound also permits evaluating every row.
* A menu constructed from the sampled factors lacks this
  independence. For instance, a table populated with a proper
  factor of each known composite can recover those factors by one
  GCD each. Saving it before the GCD pass changes nothing about
  the selection. The actual finite pool has \(s_i\bmod p\)
  determined by \(i\). The independent draws are an assumption
  for estimating odds. The norm divisibility statement itself
  holds for each fixed circuit on the actual pool.

With unrestricted new constants, integer rounding or other
candidate-dependent steps, one must bound the resulting family
of circuits before using the menu estimate. Counting only gates
on the observed path can omit the other possible supports.

| Gates allowed per row | Menu size | \(y\) | Upper bound on modeled odds gain |
|---:|---:|---:|---:|
| 2,000,000 | \(2^{26}\) | 2,000,057 | 105,456 |
| 7,000,000 | \(2^{26}\) | 7,000,057 | 369,056 |
| 7,055,884 | \(2^{26}\) | 7,055,941 | 372,001.603 |
| 7,055,910 | 1 | 7,055,941 | 372,001.603 |

At the planning prior \(1.78825/11187309\), twelve independent
tests need an odds gain of \(372001.6241\ldots\) to reach 50%.
At the next integer \(y\) the upper bound becomes
\(372001.6556\ldots\), leaving the achievable gain open.

## A degree bound and the two roots

For an integer polynomial \(P\) of degree \(d\), take
\[
 R_P=\operatorname{Res}(F,P)=C^d |P(W/D)|^2,\qquad
 N(D^d P(W/D))=58^d R_P .                                      \tag{3}
\]
If \(R_P=0\), primitivity and irreducibility of \(F\) imply
\(F\mid P\) in \(\mathbb Z[X]\), so \(n_i\mid P(s_i)\).
For \(R_P\ne0\), the number of shared roots modulo each split
prime \(p>B\) is at most \(v_p(R_P)\). In fact if both roots
vanish, the two coefficients of \(D^dP(W/D)\) vanish modulo \(p\)
by evaluating at the distinct opposite roots. Then \(p^2\mid R_P\).

With \(\nu_p\) the number of distinct roots hit by any polynomial
in a list of nonzero resultants, the independent odds gain satisfies
\[
 \log G\le\sum_{p>B}\frac{\nu_p}{p-2}
 \le \frac{\sum_P\log_2 R_P}{(B-2)\log_2 B}.
\]
For \(|[X^j]P|<2^{64}\), \(|W/D|<1/2\) gives
\(\log_2 R_P<d(M+5)+130\). This bounds one linear polynomial's
modeled gain by 1.011822 and a ratio of two by 1.023783.

## Shifted Lucas values

Use \(U_0=0,\ U_1=1,\ U_{j+1}(t)=tU_j(t)-U_{j-1}(t)\). Consider
\[
       U_j\left(\frac{s+u}{s+v}\right),\qquad
       |u|,|v|<2^{64},\quad 1\le j\le J .                        \tag{4}
\]
Clearing \((X+v)^{j-1}\) gives polynomials
\(P_0=0,\ P_1=1,\ P_{j+1}=(X+u)P_j-(X+v)^2P_{j-1}\).
Their degrees are at most \(j-1\). At \(W/D\) the shifted inputs
have magnitude at most \(2^{64}\), so induction bounds
\(|P_j(W/D)|\le2^{65(j-1)}\), using \(1/2+1/4<1\).
Every nonzero resultant costs at most \((j-1)(M+135)\) bits of
logarithm and the denominator costs at most \(M+135\).

For one choice \(u=1,v=-2,j=T=\operatorname{lcm}(1,\ldots,41)\)
this gives \(y=86\) and modeled gain below **9.558**. All shift
pairs and all \(j\le J\) together cost at most
\[
       2^{130}(M+135)(1+J(J-1)/2)\le 2^{159}J^2.
\]
At \(J=T\), \(y=275\) suffices. This bound covers any choice
from the whole family, including choices made after observations.

## Direct controls

With odd exponents 5 through 21, \(s=1\bmod6\) and
\(29s^2<2^m\), the replay checked all 94 positive multipliers.
For the ratio \((s+1)/(s-2)\), two failed inversions exposed
107 at \((m,s)=(19,109)\) and 191 at \((21,193)\).
The remaining 1,104 evaluations at \(j=2,\ldots,13\) gave 21
proper GCDs, each dividing its resultant. Direct polynomial
resultants agreed with (3), including 18 zero cases. Among
1,755 comparisons at split primes below 200, 102 hit one root
and three hit both.

At \(M=332192807\) the replay used the 14 previously known
[chirp divisors](proth_cm58wrapchirp.md). It computed the Lucas
value for \(u=1,v=-2,j=T\) in the quadratic ring modulo \(p^3\)
and independently at the two roots modulo \(p\). Five divisors
hit just the observed root, three just its opposite, three both
and three neither. The norm valuation equaled the number of
roots hit in all 14 cases. Denominator norms were units at each
tested prime. These are projections on known divisors. The
calculation removes zero additional labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapnormgate.py
~~~
