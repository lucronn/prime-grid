# Jacobi signs along a Proth power

## Protocol before the finite tests · December 21, 2026

For \(N=k2^s+1\) with odd k and a Jacobi nonresidue a,
inspect \(x_j=a^{k2^j}\bmod N\) before finishing the
[Proth proof](relations_lift.md#sharp-local-certificates).
Unlike the [fixed equality menu](prime_early_equality.md),
this reuses the actual variable exponent. A reliable early
sign decision after \(x_0\) could save almost half the
squares on the rows it rejects. The [generalized Fermat
sign calculation](character.md) has a different root
and different conductor conditions.

* Test the prediction that every nonzero transcript of
  \(\chi(1\pm x_j)\) through \(j=s-3\) consistent with
  multiplication occurs for fixed s at infinitely many
  primes in the progression. Require even the first
  nonresidue \(a=3\) and arbitrary signs of
  \(\chi(2\pm x_j)\). Prove or retract the field-level
  claim. Check s=5 and 6 for all primes with odd
  \(k\le65535\) and this base. Require all 128 patterns
  on the first two levels, including their three free
  one-shift signs and four two-shift signs, in each
  census. These progressions extend outside Proth bounds.
* Separately fix actual primes in the upper-half Proth
  interval at each s=5 through 15. Among primes surviving
  trial division through 17, take the first prime for each
  available terminal sign \(\chi(1-x_{s-2})\). Vary
  the primitive root by the powers of five and their
  negatives. Compare the affine rank of the one-shift
  sign columns with a cyclic-shift formula and require
  full rank on the early columns when the terminal
  sign is negative. Count distinct first four signs
  where s allows, to distinguish rank from support.
  Any failed equality falsifies the implementation or proof.
* Test the remaining zero-symbol rejection on every odd
  k in \([2^{s-1},2^s)\) at s=5–9 and 10–15 after
  trial division through 17. Stop if any \(1\pm x_j\)
  has Jacobi zero through \(j=\lfloor s/2\rfloor-1\).
  Compress the observations to one coprimality decision
  on \(1-x_{\lfloor s/2\rfloor}\). Verify agreement
  with all individual symbols and independent prime labels.
  Compare identical full tests using the first Jacobi
  nonresidue and a full power replay on success. Charge
  generation, sieve, seed, gate, remaining squares and replay.
  Require zero prime losses, at least 1% fewer forward
  modular products and lower total CPU time in the larger
  range for the gate to advance. Compare both orders.
  Count exact finite outcomes. No training, new ranking
  holdout or extrapolated timing claim. Use one priority-19
  M4 thread, a few CPU seconds, no GPU or cloud work.

### Follow-up protocol before using s above 15

The TF17 gate passed the first threshold at s=10–15,
cutting 3,913 of 193,389 products and 45.907 to 44.281
ms over the two orders. Challenge the transfer to larger
inputs. A second gate at fixed depth four might save
more squares when early zero symbols dominate.

* Use 2,048 distinct uniform odd upper-half multipliers
  per s from 16 through 20. Use Random(20261221053),
  sample the indices in increasing s and freeze them for
  every arm. Validate labels independently with the
  bounded deterministic strong-prime test. Charge each
  generation pass and the same trial sieve through
  17, 97 or 1,009. Include first-nonresidue selection
  and an independent power replay on every proof.
* Use built-in full powers for the control. Compare to
  the actual split at four and halfway down the tail
  in all six orders on each sieve. Report early exits
  by s and identify how many TF17 exits are already
  eliminated at TF1009. Require full proof agreement,
  more than 1% fewer forward products and a lower total
  CPU time on TF1009 for a method to advance. No target
  rate follows from these timings. A second timing run
  would be required after a positive result.

## Which signs are possible at primes?

Fix \(s\ge3\), \(M=2^s\), \(p=1+kM\) prime and k odd.
Take \(a=3\) with \(\chi_p(3)=-1\). This is the first
nonresidue since \(\chi_p(2)=1\). Write
\[
 x_j=3^{k2^j}\bmod p,\quad
 u_j=\chi_p(1-x_j),\qquad v_j^\pm=\chi_p(2\pm x_j).
\]
**Every assignment of the \(3(s-1)\) signs**
\(u_j,v_j^+,v_j^-\) for \(0\le j\le s-2\) occurs
on infinitely many such primes. In fact all these
assignments have the same natural density among them.
Here k can grow without bound for fixed s. This argument
gives no bound for the first prime in a sign class and
no assertion of equiprobability inside the finite search.

At a prime the order of \(x_0\) is M. Thus \(u_{s-1}=1\)
and \(\chi_p(1+x_j)=u_{j+1}u_j\) for \(j\le s-2\).
Through \(j=s-3\) the only restrictions on the nonzero
signs of \(1\pm x_j\) are the adjacent multiplication
relations. These hold by Jacobi multiplicativity on
every odd input with these signs nonzero. At \(s-2\)
the new relation \(u_{s-1}=1\) leaves a single square
before the full Proth decision.

### Square classes and orientation

Let \(\zeta_r\) have order \(2^r\), with
\(\zeta_r^2=\zeta_{r-1}\), and \(K_r=\mathbb Q(\zeta_r)\).
In \(K_s^\times/K_s^{\times2}\) the following s classes
are independent,
\[
             \zeta_s,\quad 1-\zeta_r\quad(2\le r\le s).
\]
Indeed \(1-\zeta_r\) has absolute norm two and its
valuation above two is one. In the quadratic layer
\(K_r/K_{r-1}\) the norm of \(1-\zeta_r\) is
\(1-\zeta_{r-1}\) and that of \(\zeta_r\) is
\(-\zeta_{r-1}\). All lower terms norm to squares.
In a square relation for \(r\ge3\), taking norms
therefore forces the exponent of \(1-\zeta_r\) to be
even by valuation. The exponent of \(\zeta_r\) is even
as well, since \(-1\) is a square and \(\zeta_{r-1}\)
has no square root in \(K_{r-1}\). A lower element that
becomes a square in \(K_r=K_{r-1}(\sqrt{\zeta_{r-1}})\)
is a square or \(\zeta_{r-1}\) times a square downstairs.
Induct from \(K_2=\mathbb Q(i)\), where the same
valuation and absence of a primitive eighth root give
the assertion.

Add both \(2\pm\zeta_r\) at every r. Each has absolute
norm \(2^{2^{r-1}}+1\) in \(K_r\), an odd integer
strictly between consecutive squares. Some prime ideal
occurs to odd exponent and remains unramified up the
tower. The two signs cannot share such an ideal since
their sum is four. The norms at distinct r are coprime
by the product identity for Fermat numbers, and none is
divisible by three. These new classes are independent
from each other and the preceding classes, and adjoining
the class of three adds another independent dimension.

Adjoin the square roots of all displayed and added
classes except three to \(K_s\). Kummer theory gives
an elementary abelian extension of degree \(2^{3s-2}\).
Independently adjoin a \(2^s\)-th root of three.
This cyclic extension has degree \(2^s\) by Eisenstein
at a prime over three. Its only quadratic subextension
would require the class of three, so the two extensions
intersect in \(K_s\). Prescribe the following Frobenius
element over \(K_s\).

* Negate \(\sqrt{\zeta_s}\). At a degree-one prime
  this says \(p=1+M\bmod 2M\).
* Multiply \(3^{1/M}\) by \(\zeta_s\). Reduction gives
  \(3^{(p-1)/M}=\zeta_s\). Raising to \(M/2\) fixes
  the negative character of three.
* Choose the remaining square-root signs arbitrarily.
  Their reductions give exactly the prescribed symbols.

By the Chebotarev density theorem the chosen element
occurs at density \(2^{-(4s-2)}\) among prime ideals of
\(K_s\). Higher residue degrees contribute zero density.
Omit the finitely many ramified and zero-value primes.
For each rational prime with these properties there is
exactly one degree-one prime of \(K_s\) sending
\(\zeta_s\) to \(3^k\), since that is a specified
primitive root. Thus the density among all rational
primes is the same. Summing over the assignments gives
\(2^{-(s+1)}\), as required by the original two
congruence conditions.

For just the \(1\pm x_j\) signs, the same proof allows
any fixed odd prime a as the first nonresidue. Use a
in place of three and require positive signs on every
smaller odd prime by adjoining their square roots.
Their classes and a are independent by their distinct
odd valuations. Every smaller positive integer then
has positive character. The two-shift extension would
need a fresh disjointness check for these other bases.

## An exact test on a single finite prime

For a fixed prime in the search interval one can vary
the nonresidue base. Its k-th power ranges over all
primitive M-th roots because exponentiation by k maps
the cyclic group onto its order-M subgroup and the
primitive images have odd-index preimages. Here the
base may vary freely. An individual first-nonresidue
choice gives just one orientation.

Fix one primitive root x of order M. With
\(m=2^{s-2}\), all such roots are \(x^{\pm5^i}\),
\(0\le i<m\), by the usual unit group modulo M.
Encode a negative sign by one over \(\mathbb F_2\).
Let f be the m-bit column for \(\chi_p(1-x^{5^i})\),
and T the cyclic shift. For \(0\le j\le s-2\), the
column at level j on the same half of the orientations is
\[
 f_j=\sum_{b=0}^{2^j-1}T^{bm/2^j}f
     =(1+T)^{m-m/2^j}f .
\]
Indeed the exponents in a fiber run over all lifts
of \(5^i\bmod 2^{s-j}\). The product of \(1-y\) over
these \(2^j\) roots of \(y^{2^j}=x^{5^i2^j}\) is
\(1-x^{5^i2^j}\). The geometric polynomial simplifies
in characteristic two. Inverting a root reverses just
the first sign, since \(\chi_p(-1)=1\) and
\(\chi_p(x)=-1\).

View f as a polynomial modulo \((1+T)^m\). Let v be
its order at \(1+T\), taking v=m for zero. Every
nonzero shifted column has order \(v+m-m/2^j\).
The all-ones vector has order \(m-1\). Distinct
smaller orders give independent columns modulo constants.
Inversion separates the first column from all others.
Hence the affine rank on all orientations is exactly
\[
     1+\#\{1\le j\le s-3:m/2^j>v+1\}.
\]
In particular a negative \(\chi_p(1-x_{s-2})\) means
f has odd weight by the last fiber product. Then v is
zero and the rank is \(s-2\). This rules out **every**
nonconstant affine parity restriction on these early
signs valid for all nonresidue bases on that prime.
Higher-degree restrictions need separate tests.

Direct modular powering at s=5 and 6 gave 2,428 and
2,288 first-base-three primes on the prescribed ranges.
Both occupied all 128 cells, with 11–29 and 4–30
primes per cell. Binary Jacobi and Euler signs agreed.
The finite rank calculation covered 21 prime orbits
at s=5–15, including 11 with negative terminal sign.
The checker formed each orbit directly, verified the
fiber identities and compared binary elimination with
the order formula. The negative-terminal prime 2,753
at s=6 had full affine rank four but only ten of 16
patterns. Each of the 14 selected primes at s=9–15
attained all 16 first-four patterns.

## A single check for every earlier zero sign

For any odd input with the chosen Jacobi nonresidue,
the sequence \(x_{j+1}=x_j^2\) gives
\[
  1-x_t=(1-x_0)\prod_{j=0}^{t-1}(1+x_j)\pmod N .
\]
Consequently a nonunit among **any** \(1\pm x_j\)
for \(0\le j<t\) is equivalent to \(1-x_t\) being a
nonunit. The minus terms at positive j are prefix
products. At a prime \(x_0\) has order M, so this
early rejection is rigorous for \(1\le t<s\).
It shares the original exponentiation. It costs one
coprimality test and any pause and restart expense.
The bound on the order also gives the usual proof
at \(x_{s-1}=-1\bmod N\). Each prime divisor would
be at least \(M+1>\sqrt N\). Every accepted candidate
was checked again by a separate exponent evaluation.

The [checker](prime_prefix_character.py) compared the
unit gate with every earlier Jacobi pair, 333 and 39,067
pairs in the two ranges. Trial labels and all proofs
agreed. Forward products count binary squaring and
non-leading set-bit products. The CPU times include
replay, both timing orders summed.

| s | TF17 survivors | Primes | Early exits | Products full / gate | CPU ms full / gate |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5–9 | 89 | 46 | 9 | 1,631 / 1,600 | .555 / .560 |
| 10–15 | 5,824 | 1,678 | 611 | 193,389 / 189,476 | 45.907 / 44.281 |

Five larger survivors finished during parameter selection
in both arms. At s=10–15 the 2.0234% reduction in forward
work and 3.5419% lower CPU time (1.03672×) passed the
initial threshold. The smaller range took .90% longer.
Each timing pair on the larger range favored the gate.
This comparison uses a Python loop for the tail in
both arms.

An [independent implementation](prime_prefix_zero.py)
used Euler signs at the small prime bases, trial labels
and separate direct powers. It reproduced all 5,824
survivors, five seed exits, 1,678 primes, 611 early
rejections and 3,913 saved products on the larger census.

## Larger exponents and deeper common sieving

The independent six-base [deterministic test](structure.py)
applies to this entire sampled range below \(2^{40}\).
It confirmed the same 814 primes on all nine arms
among 10,240 distinct raw rows. The reference now
uses one built-in modular power and the gate splits
that power. CPU totals sum all six orders per sieve.

| Sieve | Survivors | Gate | Exits by s from 16 through 20 | Full / gate products | Fewer products | Full / gate CPU ms | Time saved | Speedup |
| ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 17 | 3,651 | Four | 81, 69, 80, 64, 67 | 156,810 / 152,150 | 2.9717% | 162.115 / 166.674 | −2.8122% | .97265× |
| 17 | 3,651 | Half | 90, 82, 91, 75, 78 | 156,810 / 153,419 | 2.1625% | 162.115 / 178.346 | −10.0120% | .90899× |
| 97 | 2,482 | Four | 11, 12, 10, 12, 18 | 106,790 / 105,957 | .7800% | 185.061 / 188.282 | −1.7405% | .98289× |
| 97 | 2,482 | Half | 15, 20, 14, 17, 23 | 106,790 / 106,053 | .6901% | 185.061 / 192.902 | −4.2370% | .95935× |
| 1,009 | 1,644 | Four | 1, 0, 1, 1, 0 | 70,526 / 70,488 | .0539% | 196.162 / 194.789 | .6999% | 1.00705× |
| 1,009 | 1,644 | Half | 1, 1, 1, 2, 0 | 70,526 / 70,485 | .0581% | 196.162 / 190.982 | 2.6407% | 1.02712× |

Trial division through 1,009 eliminated 358 of the
361 depth-four exits and 411 of the 416 halfway
exits. The prespecified product criterion failed
on both arms. Single-run CPU fluctuations with shared
generation and sieving can exceed these product
differences. The test gives no timing credit at target
size. Retention was exact by the identity. The extra
screen increases the prime fraction among remaining
TF1009 rows by at most \(1644/1639<1.003051\)
in this sample.

For sampling uncertainty use the equal-weight mixture
of the five exponent populations. Each stratum draws
uniformly without replacement. Its binary-count moment
generating function is bounded by the corresponding
with-replacement one by the elementary symmetric mean
inequality. Independence between strata in the sampling
model and concavity of log then give the binomial
Chernoff bound with the mixture mean. Invert
\(10240\,D(\hat p\Vert p)\le\ln360\) using natural
logs for each of three survival and six exit frequencies.
Union over 18 tails gives simultaneous 95% coverage.
Divide lower by upper endpoints and conversely. For
the TF1009 survivors the resulting exit intervals are
.0092%–.8796% (four) and .0363%–1.1189% (half),
rounded out. At TF17 they are 7.8719%–12.2985% and
9.1931%–14.0044%. These intervals concern the stated
finite populations under the sampling model.

## Projection and reproduction

At \(s=166096404\) the [binary plus estimate](relations_lift.md#price-and-a-small-prime-in-every-affordable-subgroup)
uses 5.6–6.9 million TF26 survivors in a random
100-million-row translate except for the stated supply
risk, 4,972,340 matched tests under its independent
density assumption and one replay. At 26.11 days
per power this gives 355,449.208789 T4-years before
overhead. Each halfway exit can skip roughly one
quarter of the original forward squares, depth four
roughly half. Neither observed exit rate transfers
to TF26. The required next comparison bounds the
target exit frequency against the full-width unit
test, transfer and protected resumption cost. Any
actual discovery also needs independent deterministic
verification and compliance with the award rules.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_prefix_character.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_prefix_character.py --transfer
~~~

The original census and orbit run used .79 CPU and
.82 elapsed seconds with peak RSS 19,415,040 bytes.
The transfer used 1.78 CPU and 1.92 elapsed seconds
with peak 20,381,696 bytes. The interval arithmetic
was then added and checked separately on the observed
counts in .07 CPU and .12 elapsed seconds with peak
19,873,792 bytes. One low-priority M4 thread, no GPU
or cloud. The first run inlined the same base selection
that is shared by both modes in the saved checker.
