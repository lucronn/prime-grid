# One masked parity per banded draw

## Protocol · 2026-12-19

Use the [banded grid law](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md),
including its 256 slices, joint moment bounds, full signed
tag and allowed widths. Ask for parity after multiplying by
the lowest binary coordinate of \(c a^u\) over a binary
field, with fresh independent 50-bit \(a,c\) and tag \(u\).
Restrict the same mask to one physical child per descent.
Predict almost fair parity for **every** nonempty set of
odd tags and a conditional floor above .50 in fewer than
1,500 calls. Compare a table of independent mask bits, the
original unweighted parity and the same random projection
before and after a conventional strike through 65,536.

As a second test, avoid any strike before a leaf. On a
rejected leaf delete the tag and allow up to six fresh
projections of the same grid to find a new odd parent.
Stop after a fixed number of fresh grids or rejected leaves.
Price cap overflow and the chance of getting even answers
on every retry. Use the prior .505 threshold before the
global .002 acquisition debit, the same proof and replay
costs, 75 reserve days and two setup hours. Charge every
query and screen. Compare all allowed widths analytically
and rank by worst-case calls, then by floor. Use at most
32 rejected leaves in the second test. No fitted model.

On four tags over the field of order 16 and eight tags over
the field of order 256 check every nonempty support and
every evaluation point. Check the scalar projection balance
on every field element. Include an affine-only mask as a
negative control. Repeat on all legal grids at
\((K,d,s,b)=(7,4,3,1),(8,3,4,2)\) with precommitted
seed 8675309. Use 16 paired masks per grid and compare
direct integer tuples to product coefficients, with and
without a strike through seven, through every odd descent.
Check all retry deletions against the direct support.
Reject a claimed identity on any discrepancy. Use one
low-priority local core and no production powers.

### Further test after pricing

For the route with only leaf screens, replace the
tag mask by twisting the two final coefficient folds.
Use a preliminary ordinary fold of the Laurent address
modulo \(T\), because the address tag uses the unsigned
representative of the signed slot. On the same two
complete small grids check every root and every possible
physical descendant at \(a=0,1,103\) over the field of
order 256, comparing the **full field element** against
direct evaluation before taking a binary coordinate.
Test omission of the unsigned conversion. Reject on
one discrepancy in the specified twisted rule.

## Projecting the odd tags

Write \(q=2^s,B=2^b,m=s+b+2\), and
\(u=j+B(i\bmod4q)\in[0,2^m)\) for the tag. There is
one slot per tag. Use the polynomial basis of
\(\mathbb F_{2^{50}}\) with modulus
\(X^{50}+X^4+X^3+X^2+1\). The replay checks irreducibility
by Frobenius powering and polynomial gcds. For every
new projection take two independent uniform field
elements \(a,c\), including zero, and use the weight
\[
                 w_u=\operatorname{bit}_0(ca^u),\qquad 0^0=1 .
\]
Represent the surviving odd tags by \(S\). For
\(S\ne\varnothing\), the polynomial \(\sum_{u\in S}X^u\)
is nonzero of degree at most \(2^m-1\). Except on at
most that many values of \(a\), multiplication of its
value by uniform \(c\) is uniform in the field. Hence
\[
 \rho=\tfrac12\left(1-\frac{2^m-1}{2^{50}}\right)
 \ \le\Pr\left(\bigoplus_{u\in S} w_u=1\right)\le\tfrac12 .
\]
Both bounds hold conditionally on any fixed past before
a new seed. A table of independent binary weights gives
exactly \(1/2\). An affine function of the tag bits fails
on \(\{0,1,2,3\}\), whose constant and linear terms all
cancel. No independence of slots within a grid is used.

Keep the seed fixed throughout descent. Query one physical
child, infer its sibling by XOR and continue to the odd
one for \(m\) queries. The leaf is an odd tag with
\(w_u=1\). A rejected leaf is known to have raw parity
one. To delete it on a new projection, XOR its new weight
out of any queried subgrid containing the tag. This uses
at most six stored tags in the plan below.

### Twisting the original folds

Use \(T=2^K,\ C=3T/(4B),\ R=T/q,\ H=C/2,\ L=R/4\)
and the original bivariate product. First truncate its
output to \(T/8-1\le\deg_U<T/2-1\), shift the height
exponents by \(1-T/8\), and reduce each Laurent exponent
of \(V\) to the representative in \([0,T)\) modulo
\(T\). Call the resulting polynomial \(P_0\). Set
\[
          \alpha=(y_0-T/4)/2,\qquad \beta=(x_0-1)/4 .
\]
Then \(0\le\alpha<H,\ 0\le\beta<L\). A contributing
slot has exponents \((\alpha+Hj,\beta+L(i\bmod4q))\),
since \(4qL=T\). This first unsigned reduction is
required for the stated tag. All folded exponents are
now nonnegative, including at \(a=0\).

For \(j=j_0\bmod2^h\) and \(i=i_0\bmod2^k\), take the
nonnegative representatives \(j_0<2^h,\ i_0<2^k\).
The requested bit is the lowest coordinate of
\[
 c a^{j_0+Bi_0}
 [U^{\alpha+Hj_0}V^{\beta+Li_0}]P_0
 \pmod{U^{H2^h}-a^{2^h},\ V^{L2^k}-a^{B2^k}} .
\]
Indeed each quotient exponent supplies the remaining
powers in \(a^{j+B(i\bmod4q)}\). The root takes
\(h=k=0\). Increase \(h\) through \(b\) first, then
\(k\) through \(s+2\). The leaf-screen route needs no
arbitrary preliminary bitmap inside this operation. The
struck route must also remove the rejected positions
**before** the last two folds.

## False stops and the retry cap

Let \(A,D_2,F,L_*,e\) be the [joint bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
for the first moment lower, second factorial moment
upper, false and late false expectations and exception
probability. These use Dirichlet GRH for the progression
counts. With \(r=1+\lfloor D_2/A\rfloor\) put
\[
 H_*=\frac{2rA-D_2}{r(r+1)}\le\Pr(Z>0).
\]
This follows by taking expectations of
\(Z(2r+1-Z)/(r(r+1))\le[Z>0]\) for integer \(Z\).
On a grid with a credited prime the initial parity is
odd with probability at least \(\rho\), even when other
odd tags occur. If any late false or exceptional tag
exists, pessimistically stop in failure on an odd root.
The bad-stop probability is at most \(b_*=(L_*+e)/2\)
by the uniform upper bound on the first projection.

* With a preliminary strike through 65,536 every credited
  prime survives. The good-stop lower is
  \(g=\rho H_*-b_*\). Without any strike or retried leaf
  replace \(L_*\) by \(F\) in both expressions.
* With a leaf screen through 65,536, on every rejected
  leaf delete its tag and take up to six fresh projections
  on the remaining grid. Descend on the first odd answer.
  After six evens abandon this grid and take a fresh one.
  In a grid containing a prime and free from the charged
  bad event, each deletion leaves that prime until a prime
  is selected. The conditional abandonment probability
  after a deletion is at most \((1-\rho)^6\).

For the second policy first consider unlimited deletions.
Given a fixed grid, the number of deletions is at most
its number of false tags times the indicator of an odd
first projection. Thus their mean is at most \(F/2\).
The union bound for premature abandonment gives
\(g=\rho H_*-b_*-(1-\rho)^6F/2\). Even on a charged
bad grid this pessimistic coupling is safe, because it
discards all possible successes from the first odd root.

Stop on the \(J\)-th rejected leaf anywhere in the plan.
For \(n\) fresh grids let \(G,B_*\) be the actual ideal
good and bad probabilities per grid and \(p=G+B_*\).
The expected number of reached grids before truncation
in the unlimited process is \((1-(1-p)^n)/p\). Multiply
by \(G\) for its success probability and by \(F/2\) for
an upper on expected deletions. Markov's inequality
therefore yields, with \(d_*=F/(2J)\),
\[
 \Pr(\text{success})\ \ge\
 \frac{g-d_*}{g+b_*}\big(1-(1-g-b_*)^n\big)-.002 .
\]
For fixed \(B_*\), the expression before substitution
increases with \(G\) since both \(1-(B_*+d_*)/p\)
and \(1-(1-p)^n\) increase. For fixed \(G>d_*\)
the geometric sum decreases with \(B_*\).
Thus \(G\ge g,\ B_*\le b_*\) suffice. The global
.002 debit couples all adaptive calls to the exact
process. The nonretry cases use \(d_*=0\).
The cap permits at most \(n+m+(J-1)(m+6)\) calls.
The last rejection or a successful leaf uses the reserved
\(m\) calls. Earlier rejections use up to \(m+6\) each.

## Conditional schedules and cost

The replay minimizes calls over the registered widths
and caps, with the previous .505 stopping floor before
the global debit. It uses upper-rounded binary powers
for missed draws and checks the preceding integer count.

| Root and recovery | \(s,b\) | \(r\) | Fresh grids | Maximum calls | Floor |
|---|---:|---:|---:|---:|---:|
| Original unweighted | 14,3 | — | 2,324 | 2,343 | .50303671 |
| Projected, no retry or preliminary strike | 15,3 | 1 | 2,312 | 2,332 | .50301463 |
| Table and preliminary strike | 19,5 | 61 | 558 | 584 | .50343453 |
| Projected and preliminary strike | 19,5 | 61 | 558 | 584 | .50343451 |
| Projected, leaf screen and retry | 16,4 | 4 | 849 | 1,039 | .50332001 |

For the struck projection \(H_*=.00254201799559\),
\(g=.00126410354676\) and \(b_*=.00000690537528\)
rounded adversely. The leaf-screen plan has
\(H_*=.00205901151682,\ g=.00101515904970\),
\(b_*=.00000043159233,\ J=7,\ d_*<.000127223884\).
The call reduction against unweighted roots requires
accounting for false positives. Counting a false
leaf as the end of the search nearly erases the gain.

Use \(2K-d-m\) independent bits per fresh grid and
100 separate bits per seed. The struck plan takes
558 seeds and 123,591,821,760 total bits. Independent
tables need 161,038,512,072 total bits and an 8 MiB
table per grid. The retry plan takes at most 885 seeds
and 188,045,628,276 total bits, plus up to six saved
22-bit rejected tags. Prefix choices follow the fixed
descent convention. Fresh draws have the previous supply
and proof geometry. There is no training or label input.

For explicit strike pricing, reduce both \(x_0,y_0\)
once per odd prime, then progress by \(C,R\) modulo
that prime. The step \(R\) is a unit, so each row has
at most two forbidden classes even for \(p\mid y_j\).
Across the signed index range the number of individual
strikes is bounded by
\[
         4qB\sum_{3\le p\le65536}\frac2p+2B\cdot6541 .
\]
The sum runs over primes. Rounding every summand up to
a billionth and rounding the count up gives at most
291,379,253 strikes per selected grid. At the earlier
projected 52 microseconds per long reduction, 10 ns per
odd scanned and 50 ns per strike this reserves 15.24955433
seconds per grid, 8,509.252 seconds total rounded up.
One 8 MiB strike table can be reused during descent.
Charge all class calculations, table setup, clearing and
access beyond these rates inside the remaining budget.
The retry plan instead pays up to seven 6,542-prime
leaf screens at 52 microseconds per prime, 2.381288 seconds.

With 75 reserve days, two setup and decoding hours and
86.06894–109.21294 T4-days for proof and independent
replay, the original remaining 180.70372–203.84772 days
less those screens allow **26,719–30,143 seconds per
struck query** or **15,026–16,951 seconds per leaf-screen
query**. Both budgets include random input generation,
root lifting, all coefficient work, masks, full field
arithmetic, validation and retries. Direct mask evaluation
needs the first \(m\) successive binary powers of \(a\)
and at most \(m\) field multiplications starting at \(c\)
per tag. The twist instead operates on full extension-field
coefficients. A single reported bit gives no bound on
the work of an implicit fold. There is no measured
acquisition algorithm or production speedup. The decisive
comparison is the cost of the twisted folds, including
their intermediate sizes, against a binary unweighted read.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisrandommask.py)
found maximum root counts three and seven on the two
complete support checks. Affine masks missed one of 15
and 15 of 255 supports identically. Direct tuple counts
agreed on 296 and 2,400 small tags. Across the 48 grids,
768 paired trials gave 399 full and 394 struck descents.
There were 39 deletions, 88 retry questions and 38 more
odd descents. All 831 descents reached a valid weighted
tag. On the two widths the additional fold check agreed
on 6,096 and 49,056 field coefficients. Using signed
instead of unsigned exponents changed all 48 root field
values at \(a=103\). The two implementations share
the draw law and finite-field arithmetic. Independent
validation of the production cost and the schedule
argument remains open.

The initial replay consumed 4.66 M4 CPU seconds, the
additional folded comparison .14. Total **4.80 M4 CPU
seconds**, 4.84 summed wall, peak RSS 34,127,872 bytes.
No production powers, GPU or cloud.
