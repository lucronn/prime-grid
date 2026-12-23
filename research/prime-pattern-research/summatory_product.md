# Adjacent products, short prefixes and a regular index

## Protocol · 2026-12-17

Continue the [one-product test](divisor_product.md)
on the same [minus progression](word_sigma.md).
At first keep the TF25 sample and guards. Test the
quotient of adjacent cumulative products for all
three projected components of \(U(M)=\prod_{d\mid M}d^d\).
Use \(Q=18446735818782408707,\ P_i=m_iQ^2+1\),
\(m_1=4,\ m_2=222\). The moduli are \(Q^3,P_1,P_2\),
and the powers are \(Q-1,m_1,m_2\), respectively.
For each component with modulus \(v\) and power \(c\)
define
\[
 w(d)=
 \begin{cases}d^{cd}\bmod v& (d,v)=1,\\1&\text{otherwise},\end{cases}
 \qquad
 G(x)=\prod_{d\le x}w(d),\qquad
 F(x)=\prod_{d\le x}w(d)^{\lfloor x/d\rfloor}.
\]
Take products over positive integers. Require correct
handling of nonunits and transitions at squares.

1. Collapse complete blocks in \(G\) at the base prime.
   Test the proposed quadratic dependence on the block
   number for \(Q^3\) and geometric dependence for each
   auxiliary field. Check primary primes 5, 7, 11, 23
   and 47 through at least two full base-prime blocks
   and all remainders at selected much larger block
   numbers. Verify both auxiliary components for
   \(q=11,23,47\) through at least two full blocks.
   Compare with independent literal multiplication.
   Derive an exact degree or rank requirement for a
   linear table compression and check small instances.
2. Compute one remaining weighted factorial below the
   base prime by products of linear factors selected
   by binary digits. Test monic multipoint remainders
   over a prime and a prime cube, including truncated
   tails. Also check that a regular progression
   product can be evaluated by the same method.
   Charge the work to produce the polynomials and
   points. Use inputs through 4096, and use powers
   of two near the target via bit counts only.
3. Compare adjacent \(F\)'s, a Dirichlet hyperbola
   split, and a common-cut difference with direct
   divisors for \(q=11\), endpoints through 1024 and
   all three components. Test factoring out a known
   lower sieve, proper factors at the cutoff, and
   square endpoints. Time direct and differenced
   calculations on the 108 old blocks through proof
   and replay. Reject a gain if the remaining work
   enumerates a complete period, a square-root
   range or every divisor. Also price a scan
   truncated to trial primes at the same depth.
4. Try replacing the irregular product of survivors
   by the product of every raw member of the AP,
   the lcm, or a factorial-adjusted integer. Prove
   which local zeros survive repeated small primes.
   Test every complete toy block before deduplication
   that meets the old proof-size bound. Compare raw,
   screened and adjusted products by exact
   factorization, checking the valuation guard.
   Keep timing comparisons on the original 108
   deduplicated blocks. Price a uniform draw including
   all actual survivors with conditional count moments,
   the tag-loss bound, one Lucas proof and replay.
   Include memory, input generation, retries and
   full tag recovery. Require an affordable evaluator
   before changing the direct-search estimate.

All checks are arithmetic or on reused controls.
No new ranking holdouts, GPU or Colab runs.

### Additional hypotheses before measurement

* Give an ordinary TF25 survivor a free trial screen
  up to \(2^{80}\). Bound the number of candidates
  still indistinguishable by a symmetric truncated
  divisor list. Use only the old conditional moments
  and random ordering among the new survivors. Do
  not assume the new prime labels are independent.
* For a directly screened progression put the whole
  odd primorial \(P\) through \(2^{25}\) into the
  multiplier step. Keep the same \(K,H,Q,C,s\)
  and smallest allowed multiplier at least \(K\),
  now solving \(Hk_0-1=C\bmod P\). Check \(h=7000000\),
  \(2^{23}\), both integers nearest the Poisson
  optimum \(\sqrt2/p_-\) for one or two hits, and
  \(h=2^{25}\) for the full bisection. Prove the
  free start interval, the guard probabilities,
  known factors and proof envelope before pricing.
  Include the full primorial and the CRT operation
  in the setup budget. Compare the projected answers
  to ordinary rising products on small full-sieve
  blocks and check the target residues symbolically.
* For the principal prefix test the exact second-digit
  formula, complement identities and first-digit
  interpolation degrees. For auxiliary prefixes count
  the distinct geometric bases and verify the
  corresponding rank and recurrence bound. Independently
  compare the adjacent-endpoint algorithm to a fixed
  cut at each small input.

## Exact adjacent differences

For \(n=X,X-1\), fix the same positive \(L\le X\)
and \(K'=\lfloor X/(L+1)\rfloor\). Splitting pairs
\(dk\le n\) at \(d=L\) gives
\[
 F(n)=\prod_{d\le L}w(d)^{\lfloor n/d\rfloor}
       \prod_{k\le K'} G(\lfloor n/k\rfloor)/G(L)^{K'} .
\]
The denominator is outside the second product. Even
at \(X=k(L+1)\), the old endpoint contributes \(G(L)\).
Division at adjacent endpoints selects \(d\mid X\)
on the first side and \(k\mid X,\ X/k>L\) on the
second. The latter condition follows from \(k\le K'\).
Taking \(L=\lfloor\sqrt X\rfloor\) gives the ordinary
divisor pairs, squares once. For a unit input this
equals the projected power product. Dropping the
nonunit guard makes the quotient disagree with a
zero product. The common cut removes duplicate work
but still requires on the order of \(2^{166096403}\)
probes for just one target. Any symmetric truncation
at \(Y<\sqrt X\) has only the two endpoints exactly
when \(X\) passes trial division through \(Y\).
Its projection is then a function of the known input
alone, the same formula as for a prime.

## Short prefixes

For the principal unit set \(q=Q\), omit multiples of
\(q\), and take
\[
 f(i)=(i^{q-1}-1)/q,\quad b(i)=i(f(i)-qf(i)^2/2)
 \bmod q^2,\quad A_2(x)=\sum_{i\le x}b(i).
\]
The degree-two logarithm and exponential give
\(G(x)=1+qA_2(x)+q^2A_2(x)^2/2\bmod q^3\).
Taylor expansion at a unit gives
\[
 b(i+qu)=b(i)+quf(i)+(q-1)u+
             q(q-1)u^2/(2i)\pmod{q^2}.
\]
Write \(W(r)=\sum_{i\le r} f(i)=f(r!)\bmod q\),
\(H_r=\sum_{i\le r}1/i\bmod q\) for \(r<q\).
Putting \(i\mapsto-i,\ u=1\), and summing the last
\(r\) entries gives
\[
 A_2(q-1-r)=A_2(q-1)+A_2(r)-qW(r)-(q-1)r+
                    q(q-1)H_r/2 .
\]
Also \(H_{q-1-r}=H_r,\ W(q-1-r)=W(q-1)-W(r)-H_r\).
Thus \(2A_2(q-1)=(q-1)^2+qW(q-1)\) and summing
complete blocks gives
\[
 A_2(uq+r)=A_2(r)+u^2A_2(q-1)+quW(r)
              +(q-1)ur+q(q-1)u^2H_r/2 .
\]
This removes all complete blocks. The remainder can
still range over half a 64-bit field.

### Why the first digit remains difficult to interpolate

For canonical residues \(i\) write
\(a(i)=(i^q-i)/q\bmod q,\ A(r)=\sum_{i\le r}a(i)\).
The preceding identities give
\(\sum a=1/2,\ A(uq+r)=u^2/2-ur+A(r)\).
Here the latter expression extends the prefix over units.
For \(t_i=\lfloor2i/q\rfloor\),
\(a(2i\bmod q)=2a(i)+ia(2)+t_i\).
Permute the weighted sum \(S=\sum i a(i)\) by doubling
to get \(S=4S+2\sum_{i>q/2}i=4S+1/4\bmod q\)
for \(q>3\). Thus \(S=-1/12\), \(\sum A=1/12\),
and both reduced interpolants have degree \(q-1\).

There is also a sparsity restriction for this safe
prime. For nonzero \(i\),
\(a(i)=A(i)-A(-i)+i-1/2\). Therefore
\(h(i)=2t_i-1\) is a linear combination of the odd
powers in \(A(\pm i),A(\pm2i)\) and \(i\).
Let \(m=(q-1)/2\) and form the sign matrix
\(h(cx\bmod q)\) for \(1\le c,x\le m\).
Each odd monomial contributes rank at most one.
The matrix is nonsingular over the complex numbers.
Indeed extend to odd functions on the multiplicative
group. Multiplicative characters diagonalize the
convolution after column inversion. Its eigenvalues
are proportional to lower-half character sums.
An odd character has order 2 or \(2m\), since \(m\)
is odd prime. A sum of \(m\) signs is nonzero. In the
other case represent the lower half by
\(\epsilon_j g^j,\ 0\le j<m\), for a generator \(g\)
and signs \(\epsilon_j\). Vanishing requires
\(\sum\epsilon_j X^j=\pm\Phi_{2m}(X)\) by degree.
The alternating coefficients would make the Legendre
symbols of all representatives identical, contradicting
those of 1 and 2 for \(q=3\bmod8\).
If the rank modulo \(q\) is \(r\), integral elimination
or Smith form and Hadamard give
\(q^{m-r}\le|\det|\le m^{m/2}<q^{m/2}\).
Hence \(A\) needs more than \(m/2-1\) odd monomials.
The nonsingularity argument also works if 2 is a
square but another lower-half representative is a
nonsquare. Only the displayed target case is needed.

### Auxiliary fields

For \(p=mq^2+1,\ \psi(i)=i^m\), pairing \(i,p-i\)
gives \(G(p-1)=1\) since \(\psi(-1)=1\) and the full
product of \(\psi(i)\) is one in odd order. Thus
\[
 G(up+r)=G(r)\lambda_r^u,\qquad \lambda_r=\psi(r!).
\]
The consecutive ratios exhaust the subgroup of
order \(q^2\). The number \(k\) of different bases
satisfies \(k(k-1)+1\ge q^2\), so \(k\ge q+1\).
The matrix of complete blocks versus remainders has
rank \(k\) by Vandermonde. Moreover
\[
 \sum_{n\ge0}G(n)X^n
   =\sum_\lambda\frac{\sum_{\lambda_r=\lambda}G(r)X^r}
                         {(1-\lambda X)^p}
 \quad\text{over }\mathbb F_p .
\]
For each nonempty numerator with \(v\) terms,
multiplicity at \(\lambda^{-1}\) is at most \(v-1\)
by applying the first \(v\) Euler derivatives. The
exponents are distinct below \(p\). The poles differ,
so a constant-coefficient recurrence needs degree
at least \(k(p+1)-p\). Even a recurrence of order
\(l\) on the single list \(\lambda_0,\ldots,\lambda_{p-1}\)
requires \(ml\ge p-l\). Division by \(\lambda_i\)
would otherwise give a nonzero polynomial of degree
\(ml\) vanishing at \(p-l\) points. These bounds apply
to the stated linear representations.

### Polynomial blocks

For a remainder \(r\) below the base prime, take
\(w=\lfloor\sqrt r\rfloor,\ F(X)=\prod_{1\le j\le w}(X+j)\)
and \(F_i(X)\) restricted to \(j\) with bit \(i\) set.
At block start \(z=kw\) the weighted product is
\(F(z)^z\prod_i F_i(z)^{2^i}\), the ordinary product
is \(F(z)\), and the reciprocal sum is \(F'(z)/F(z)\).
Finish the tail directly. Monic evaluation also gives
a regular product by evaluating \(\prod_{j<w}(X+j\Delta)\)
at \(A+kw\Delta\), even for a nonunit step. Using fast
polynomial multiplication, product and remainder trees
take \(\widetilde O(\sqrt r)\) ring operations and space
including construction. The [small code](summatory_blocks.py)
uses schoolbook arithmetic to check these identities.
Worst-case widths for \(Q,P_1,P_2\) are about
\(4.29\cdot10^9,\ 3.69\cdot10^{19},\ 2.75\cdot10^{20}\).
Access to an ordinary product modulo a small integer
still leaves the divisor observable to compute.

## Using a regular progression

For the original raw AP \(A+j\Delta\) of length \(B\),
a prime \(p\nmid\Delta\) hits one root \(c_a\bmod p^a\).
Its count is \(\lfloor B/p^a\rfloor+[c_a<B\bmod p^a]\).
Thus the product divided by \(B!\) stripped of all primes
dividing \(\Delta\) is an integer dividing the lcm.
The product-to-lcm valuation is
\(\sum_{p^a<B}\max(0,\lfloor(B-1-c_a)/p^a\rfloor)\).
Only small factors change. A singular prime \(-1\bmod Q\)
is larger than the entire width. Every prime position
is unique, and even the crude bound \(B\cdot332192809+1<R\)
guards all local orders. Thus the raw, adjusted and lcm
products retain the same singular factors. On the event
that **no** raw composite has such a factor, the
[normalization](divisor_product.md) cancels the unit
cofactor for all three choices. Dividing the observables
themselves is unjustified for noncoprime parts.

Use all actual TF25 survivors for the tag list. Apply
the old variance bound with the upper density 0.22826339.
The chance of at least 7,900,000 survivors is below
0.000132145. The lower tail below seven million is
below 0.000250787. Assume the same prime-count moment
bounds conditional on **each count** in this interval.
Bound positive terms at the bottom and negative terms
at the top of bins of 10,000 positions. The worst
one-or-two probability is at least 0.53789833.
Subtract both tails, the original raw composite
and alias bounds, and draw failure to get **53.70965%**.
This requires up to 300.2 MB of packed tag records and
4.203 billion modular products for the tag powers, plus
inversions, matching and the sieve. The raw index takes
up to 1.394 PB and factorial adjustment saves fewer than
838,860,800 bits. The block mask takes 4 MiB.

Alternatively put the full odd primorial \(P\) through
\(B\) in place of \(J\), and \(h\) in place of \(B\)
in the AP step. Every position survives and pairs
are coprime since \(h\le B\). The same \(C\), proof
envelope and digit bounds apply. With
\(P<2^{49323715}\) there are more than
\(2^{170869003}\) disjoint full blocks. At each offset
the slope is a unit at any divisor of a candidate.
For starts uniform over these \(W\) blocks the false
factor allowance is \(2h((1+\log T)/(Q-1)+T/W)\),
\(T=2^{166096405}\). The tag comparison proof still
applies since both auxiliary primes and \(Q\) exceed
\(h\) and the sieve bound. Apply the conditional moment
hypothesis separately to these new positions.

| \(h\) | Decoder | Adjusted chance | Days per query |
| ---: | --- | ---: | ---: |
| 7,000,000 | one or two | 53.93048% | 203.32 |
| 8,388,608 | one or two | 57.05019% | 203.32 |
| 10,550,757 | one or two | 58.68039% | 203.32 |
| 10,550,758 | one or two | 58.68039% | 203.32 |
| 33,554,432 | bisection | 98.84270% | 7.82 |

The middle choices bracket the Poisson optimum
\(\sqrt2/p_-\). Allow 76 days plus one ms per original
raw slot, two 42.771-day proof paths and the remaining
203.32 days for everything else, including building
\(P\) from 2,063,688 odd primes via a product tree,
the inverse and CRT, random draw, tag powers, sorting,
retrieval, logging and evaluation. The optimum needs
up to 401 MB packed tags, 5.614 billion modular products
for the powers and up to 438.12 TB for the literal
index. Allowing a failed proof and a second full query
leaves 80.27 days each. The bisection line uses a
root and 25 splits without tags. For its retry option
divide 80.27 by 26. No timing at this scale is verified.

## Giving truncation a free TF80 screen

Condition on the *original* TF25 mask and sufficient
supply. The first \(h=7000000\) survivors are now fixed.
Over the remaining uniform starts there are more than
\(2^{153000000}\) choices. Skip \(p=Q\), which divides
the step and never divides a position. For all other
\(B<p\le 2^{80}\) the offsets are distinct modulo \(p\).
In the ideal CRT
law each prime kills at most one chosen slot. The
[Rosser–Schoenfeld product bounds, Theorem 8](https://doi.org/10.1215/ijm/1255631807)
give the following lower bound even with the extra
factor \(1-1/Q\) included in the product
\[
 \rho\ge\frac{25}{80}
 \frac{1-1/(2\log^2 B)}{1+1/(2\log^2 2^{80})}>0.3119.
\]
For \(k\) specified slots the probability all survive
is at most \(\rho^k\). The analogous all-killed
bound follows by induction. If the previous marginal
kill probability is \(r\), the new joint probability
is at most \((1-k/p)r^k+(k/p)r^{k-1}
\le(r+(1-r)/p)^k\). Expanding the two exponential
moments in survivor or kill indicators therefore bounds
them by the corresponding independent binomial moments.
For the survivor count \(Z,\ \mu=h\rho\), both centered
MGFs are at most \(\exp(\mu(e^\lambda-1-\lambda))\)
for \(\lambda\ge0\). Use \(\lambda=4/\sqrt\mu\)
and the sixteenth term of cosh to bound
\(E(Z-\mu)^{16}\le1.5\cdot10^7\mu^8\).

For at most 16 distinct slots, the sum of the excluded
local densities is below \(16\log(1/0.3119)<19\).
Bonferroni orders 255 and 256 transfer the joint
survival probabilities to actual starts with error at
most \(19^{256}/256!+257(16\cdot2^{80})^{256}/2^{153000000}\).
Even after multiplication by \((2h)^{16}\) the error
is below \(2^{-200}\). Thus \(\Pr(Z<L)<10^{-9}\)
for \(L=2168000\).

Let \(X\) be the true prime count among the chosen
TF25 slots. Given \(Z\ge L\) and \(X\le L\), the
success probability in \(t\le L\) uniform trials
without replacement is bounded above by
\[
 B_{19}(X)=\sum_{j=1}^{19}(-1)^{j-1}
 \binom Xj\binom tj/\binom Lj .
\]
This uses thinning to the worst size \(L\) and odd
Bonferroni. It stays nonnegative on shortage. For
\(X>L,\ t\ge37\) the first term exceeds one and
each following odd term dominates the preceding even
term. Average using the old first 19 conditional
moments and add the shortage bound. The numerical
upper bound increases with \(t\) since in its forward
difference each even magnitude is below 0.94 times
the preceding odd magnitude. Below 37 trials use
the first moment alone. The bounds at **1,601,604**
and **1,601,605** tests are 0.49999990109 and
0.50000011748. Even this free screen therefore needs
at least **187,549 modeled T4-years** through replay
for uniform testing at the historical unit price.
Five tests give at most \(2.165\cdot10^{-6}\).
Listing the trial primes alone exceeds 204 days
at \(10^{15}\) per second by \(\pi(x)>x/\log x\).
This bound is specific to uniform selection after
that truncation and the assumed moments.

## Reproduction and decision

Run on one low-priority core with Python and NumPy.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B summatory_product.py
/usr/bin/time -l nice -n 15 python3 -B summatory_blocks.py
/usr/bin/time -l nice -n 15 python3 -B summatory_price.py
~~~

The [prefix checks](summatory_product.py) matched 470
principal endpoints, 93 reflections and 121,242 auxiliary
endpoints. Odd monomial counts were 2, 3, 5, 11 and 23.
For the six auxiliary fields at \(q=11,23,47\), the
numbers of bases were 121, 121, 529, 529, 2171, 2209.
All 12,210 common-cut pairs matched. There were 2,978
unit endpoints and 94 requiring the nonunit guard.
Of 4,522 truncation checks, 1,351 were composites with
the two-endpoint transcript. All 150 factorial triples,
450 rising products and 24 regular full-sieve blocks
matched. Among 175 original blocks before deduplication,
57 shared factors. The 700 raw, lcm, adjusted and
screened checks gave 687 guarded comparisons and two
unguarded mismatches. Three guarded raw blocks added a
zero from a discarded composite.

On the old 108 blocks with 60 positives the final run
included setup, candidate proof and independent replay.

| Method | Tests | Positive blocks found | Missed | ms |
| --- | ---: | ---: | ---: | ---: |
| First verified prime | 193 | 60 | 0 | 1.58 |
| Streamed product | 44 | 44 | 16 | 26.05 |
| Adjacent difference | 44 | 44 | 16 | 133.02 |
| TF7 truncation | 64 | 17 | 43 | 4.59 |

These are implementation checks on reused controls.
An earlier timing of the difference was 73.48 ms.
The [price calculations](summatory_price.py) are
conditional projections. No available evaluator
earns a target search discount. Next remove the
weighted prefix entirely by [coding the offsets](coded_sigma.md).
