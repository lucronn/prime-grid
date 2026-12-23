# Critical Gaussian cutoffs in a single parity query

## Protocol · 2026-12-18

Use the [rotated Gaussian series](quadratic_line_radius_rotation.md)
with the exact finite truncation of each factor at the requested
index. Test whether cyclic or negacyclic folds, reflection of
the two factors and knowledge of both moving endpoints can
recover the root bit. The [older table bound](quadratic_line_radius_section.md)
uses only residues of the seed. Here the endpoints involve
the floor of a real square root depending on the entire seed.

* Predict that the two complete periods have a product supported
  only on divisibility for odd moduli and zero for even moduli.
  Check every period from 1 through 64. Test a known prime
  label at height seven. For the exact critical windows,
  predict dependence only on the multiplier modulo the period
  and the common square root floor modulo 16 periods.
* Use all nonempty batches at odd heights 7 through 13 with
  \(U=1,3,5,7,9,11,21,35\). Check direct positive odd points,
  bilateral coefficients and the full root query. Test periods
  \(1,2,3,4,5,7,8,15,16,31,32,63\), including the two
  child masks with the same cutoff. Require exact agreement
  of the window law. Count errors of the folded bits. At
  height 15 seek two primitive draws with the same width
  in \(1,2,4\), equal observations and opposite root bits
  at periods 2, 3, 5 and 7.
* For the production scalar allow arbitrary processing of
  these data with combined period through \(2^{1000000}\).
  Try to prove a conditional probability below .19 of any
  prime given the observations, and a root error above .00071
  under the prior mean hypothesis. Check the exponents and
  sieve constants with small rational arithmetic. One short
  local thread, no new predictor data or production powers.

### Extension after the window replay

Reduce the sieve level and allow a combined period through
\(2^{4000000}\). Test a .38 ceiling and whether this covers
all collections of periods with sum at most \(2^{37}\), the
capacity of 16 GiB at one bit per cell. Prove the conversion
by charging maximal prime powers and check it at small
periods. Retain the original bound and all collisions.

## What a finite Gaussian fold sees

Use \(a=166096417,\ X=2^a,\ A=X-1,\ U=Lu,\ n=8192\)
and the [complete radius](quadratic_line_radius.md).
Fix the requested nonempty set of positive odd slopes
\(\mathcal S\) independently of the seed, with minimum \(t_*\).
The root uses all \(n\) slopes and \(t_*=1\). Write
\[
 N_t=A^2-XU^2t^2,\quad J_t=(N_t-17)/16,\quad
 H=\lfloor\sqrt{2N_{t_*}}\rfloor,\quad Q_c(v)=8v^2+cv .
\]
The [Gaussian bijection](quadratic_line_radius_rotation.md)
expresses the desired bit as
\[
 [z^{J_{t_*}}]P_3(H)P_5(H)
         \sum_{t\in\mathcal S} z^{J_{t_*}-J_t},
 \qquad P_c(H)=\sum_{|16v+c|\le H}z^{Q_c(v)} .
\]
These are exactly the two individual critical truncations
\(Q_c(v)\le J_{t_*}\). Indeed \(32Q_c(v)=(16v+c)^2-c^2\).
The positive difference \(2N_{t_*}-(16v+c)^2\) has least
possible residue 25 for \(c=3\) and 9 for \(c=5\) modulo
32, exactly the two required margins. Equality to zero is
impossible. In particular there is no exceptional last square.

In characteristic two \(z^m+1=z^m-1\). With \(z^m=1\)
the summands have period \(m\) in \(v\). Increasing \(H\)
by \(16m\) adds one complete period at each end, so
\[
                 P_c(H)=P_c(H\bmod 16m)\pmod{z^m-1}.
\]
The index and slope exponents modulo \(m\) use only
\(u\bmod m\), since \(16\mid X\). Thus the folded factors,
their reciprocals under \(z\mapsto z^{-1}\), the endpoint
indices modulo \(m\), all products, and every folded answer
with this common cutoff are determined by
\[
                  (u\bmod m,\ H\bmod16m).
\]
We grant both residues and arbitrary computation on them.
For adaptive choices of periods, grant the residues at each
step. At every leaf the observations are one such pair
for \(d\) equal to the lcm of the periods. This follows by
induction and CRT after fixing any independent coins.
The period choices must use only earlier observations and
seed-independent setup. The proof uses one common cutoff,
even if all slope masks on that cutoff are available.

### Completing the two periods

For odd \(m\), reflection \(v\mapsto-c/8-v\bmod m\)
cancels every term of a complete period except the fixed
point \(v=-c/16\), giving \(z^{-c^2/32}\). Thus the
product of two complete periods read at \(J_t\bmod m\)
is exactly \([m\mid N_t]\). In particular every prime
label above \(m>1\) has folded bit zero and true bit one.
For \(m=2^e b\) with \(b\) odd and \(e>0\), \(Q_c\)
permutes the dyadic residues since differences have an
odd cofactor. By CRT the period has coefficient one on
every lift of \(-c^2/32\bmod b\). Multiplying two such
periods gives zero because each possible output has
\(2^e\) decompositions. The critical windows can include
incomplete periods. The following result covers their tails.

## A sieve with the moving endpoint revealed

At a uniform seed \(0\le j<2^{82292722}\), \(u=u_0+2j\),
the following are upper bounds **conditional on every
nonempty leaf**, with no assumption on the prime mean.
The single-slope estimates include a slope chosen at the leaf.

| Upper bound on \(\log_2 d\) | Sieve \(\log_2 z\) | Any fixed slope prime | Any prime among 8,192 |
| ---: | ---: | ---: | ---: |
| 1,000,000 | 2,000,000 | \(1/44000\) | .19 |
| 4,000,000 | 1,000,000 | \(1/22000\) | .38 |

### The endpoint on every sieve progression

Set \(D=16d,\ c=XL^2t_*^2/A^2\) and
\[
 f(j)=\sqrt2 A(1-cu^2)^{1/2},\qquad
 f'''(j)=-24\sqrt2 A c^2u(1-cu^2)^{-5/2}.
\]
Then \(H\bmod D=h\) exactly when the fractional part
of \(f(j)/D\) lies in \([h/D,(h+1)/D)\). We use
the [wheel and seed bounds](quadratic_line_radius_reciprocal.md)
\[
 2^{755449}\le L<2^{755450},\quad
 2^{82292744}<u<2^{82292746},\quad
 1-cu^2>2^{-15}.
\]
The ratio of the extreme \(u^2\)'s is below \(1+2^{-20}\).
Thus the ratio of the extreme values of \(1-cu^2\)
is below \(1+2^{-5}\). As \(1\le t_*<2^{14}\), direct
substitution gives
\[
 2^{-81000000}<|f'''|<2^{-80000000},\qquad
               \max|f'''|/\min|f'''|<2.
\]
For example, the common scale \(X^2L^4u/A^3\) lies
between \(L^4u/X\) and \(8L^4u/X\). The slope costs
at most 56 extra bits and the endpoint factor at most 38.

Take any full progression of \(j\)'s of step \(s\le dz^2\)
in the seed interval. There are \(M>2^{76000000}\)
terms since \(dz^2\le2^{6000000}\). With
\(1\le r<Y=2^{14000000}\), write \(g(v)=r f(j_0+sv)/D\).
For \(\lambda=\min |g'''|\),
\[
 2^{-86000000}<\lambda\le |g'''|\le2\lambda,
                 \qquad |g'''|<2^{-48000000}.
\]
For each \(1\le h<K=2^{16000000}\) the correlation
phase \(g(v+h)-g(v)\) has second derivative of constant
sign and absolute value in \([\eta,2\eta]\) with
\(\eta=h\lambda\). This puts \(\eta\) between
\(2^{-86000000}\) and \(2^{-32000000}\).

For clarity an elementary second derivative bound on
at most \(M\) consecutive terms is
\(100(M\sqrt\eta+1/\sqrt\eta)\) in this range.
Split the monotone first derivative at distance
\(\sqrt\eta\) from each integer. There are at most
\(2M\eta+3\) intervals of each type. In each near
interval there are at most \(2/\sqrt\eta+1\) terms.
On each remaining interval the successive differences
are monotone in a single unit interval away from its
ends by \(\sqrt\eta\). Telescoping the exponentials
with \(1/(1-e^{2\pi i x})=(1+i\cot\pi x)/2\) bounds
the sum by \(4/\sqrt\eta\), including the last term.
This proves the stated bound.

Consequently each correlation divided by \(M\) is below
\(2^{-15999990}\) in absolute value. The squared normalized
exponential sum of \(g\) is at most \(2/K\) plus four
times the largest normalized correlation by averaging
\(K\) translates with zero padding and applying Cauchy.
Thus its absolute value before squaring is below
\(2^{-7999990}\).

For a circular interval convolve its enlargement and
contraction by \(\delta=2^{-7000000}\) with the period-one
Fejér kernel of order \(Y\). The tail beyond \(\delta\)
is at most \(1/(2Y\delta)\) by
\(|\sin\pi x|\ge2\|x\|\), where the norm is distance
to the nearest integer. Each positive Fourier coefficient
in absolute value is at most \(1/r\) at frequency \(r\).
The proportion in the interval differs from its length by
at most
\[
 2\delta+1/(2Y\delta)+2(1+\log Y)2^{-7999990}
           <\varepsilon=2^{-6900000}.
\]
This gives absolute error \(M\varepsilon\) for the count
in any one floor residue on every required progression.

### Charging the quadratic sieve weights

Fix \(u\bmod d\), leaving a progression in \(j\) of step
\(d/(d,2)\) and length \(V\). The extra floor observation
retains \(V/D\pm V\varepsilon\) terms. For a fixed target
slope take active primes \(p>2^{25}\) splitting two,
coprime to \(Ad\). There are two roots per prime as
\(p\nmid Lt\). Use the [Selberg square](quadratic_line_cells.md)
with weights of magnitude at most one on squarefree
products through \(z\). All prime labels exceed \(z\).
For each pair of weights, with lcm \(b\le z^2\),
the contributing roots are disjoint progressions of
step at most \(dz^2\). If there are \(\nu(b)\) roots,
the joint count with the floor is
\[
 \frac{V\nu(b)}{bD}
 \quad\text{with absolute error at most}\quad
 b/D+V\varepsilon .
\]
The first term in the error charges rounding, the second
uses disjointness. After summing the weights and dividing
by \(V/D\), the total error is at most
\(z^2(z^2/V+D\varepsilon)<2^{-800000}\).
The relative denominator error \(D\varepsilon\) is smaller.

The main term after division is \(1/G_z\) with local
weights \(2/(p-2)\). The [ideal harmonic sum](quadratic_line_triple_sum.md)
and [full removal of prime divisors of \(A\)](quadratic_line_radius.md)
give, for \(B\) the stated bound on \(\log_2 d\),
\[
 G_z\ge\frac{.3115(\log_2 z-20)\log 2}
 {9.638\exp(2B/(25(2^{25}-1)))} .
\]
Indeed at most \(B/25\) extra split primes are removed
for the step. The exponential is below 1.01 in both
rows. Even replacing \(\log 2\) by .6931 leaves strict
slack at 44,000 and 22,000 respectively, including the
endpoint errors. A union bound over all slopes proves
the table.

## Paying for many periods

Let the sum of the queried periods be at most \(2^{37}\),
counting one bit per cell across all tables, even if
processed successively. In their lcm \(d\), the distinct
maximal prime powers \(q\) have total sum at most
\(2^{37}\). Assign each to one containing period and
use the fact that the product of integers at least two
dominates their sum when there are two or more.

Put \(R=2^{20},\ \rho=20/R\) and
\(L_b=\operatorname{lcm}(1,\ldots,b)\), \(L_0=1\).
For \(q>R\), \(\log_2 q\le\rho q\). For \(q\le R\),
\(\log_2 q-\rho q\le(1-q/R)\log_2 q\). Therefore
\[
 \log_2 d\le\rho 2^{37}
        +\frac1R\int_0^R\log_2 L_{\lfloor x\rfloor}\,dx
 \le20\cdot2^{17}+R+20=3670036 .
\]
For the last inequality use
\(L_b\mid\binom b{\lfloor b/2\rfloor}L_{\lceil b/2\rceil}\),
since each newly introduced maximal prime power contributes
its prime to the binomial coefficient by the factorial
valuation formula. Iteration gives \(\log_2 L_b\le2b+20\)
through \(R\). Thus the second row includes all collections
with this total table size. The sum condition concerns
the total periods queried. An implementation could stream
many more tables than fit in memory simultaneously.

## Consequence for the root bit

Let \(B_1\) be the true root-one event, setting imprimitive
draws to zero. A genuine prime forces primitivity. Under
the [mean assumption and pair bound](quadratic_line_radius_moments.md)
the probability of exactly one prime is at least
\[
 s=.87/1024-8192\cdot8191\cdot1.5\cdot10^{-12}.
\]
All composite marks together have probability at most
\(f=.0004/1024\). Hence \(\Pr(B_1)\ge s-f\). If a rule
using the observations predicts one on event \(E\), the
second row gives \(\Pr(B_1\cap E)\le.38\Pr(E)+f\).
Consequently
\[
 \Pr(B_1\mathbin{\triangle}E)\ge s-3f+.24\Pr(E).
\]
Allow a separate exact primitive check. Changing the rule on
nonprimitive draws costs at most
\(\sum_{p\mid A}1/p+\omega(A)2^{-82292722}<.00003715\)
by the [reciprocal mass bound](quadratic_line_radius_pair_check.md).
Even granting this change, the error exceeds **.00071**
on a single root query. This last conclusion uses the
unverified production mean. The conditional prime ceilings
and the finite folding identities are unconditional.

## Controls and cost

Run the [control](quadratic_line_radius_fold_scalar.py) with

    rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_fold_scalar.py

All 64 complete periods agreed. At \(a=7,U=1,t=11\)
the label is the prime 641 with positive point \((25,1)\).
Every complete period from 2 through 64 lost that bit.
At the critical cutoff all 167 direct positive Gaussian
counts agreed in parity with the bilateral coefficients.
There were 29 batches and 14 odd root bits. The endpoint
reduction agreed throughout. In the stated order of the
twelve periods the folded root was wrong on
18, 15, 16, 13, 13, 16, 15, 10, 16, 17, 15 and 13
batches. Of 576 nonempty child checks with the common
cutoff, 253 were wrong.

At height 15 the primitive width-two multipliers 47 and
51 gave bits zero and one with identical observations at
period two. At width one, 87 and 111 gave zero and one
at period three, and 69 and 169 gave one and zero at
period five. The search found no such pair at seven in
these widths. The extended replay checked the lcm
divisibility through 512 and the conservative constants
in both sieve bounds. The first and extended M4 runs used
.08 and .07 CPU seconds, .09 wall seconds each, and at
most 16,613,376 bytes RSS. These are finite arithmetic
checks. The production estimate follows from the proof.

No fitting, predictive labels, accelerator or cloud work
entered. Even free setup, folding and processing of these
observations cannot deliver an exact root under the mean
hypothesis. There is no measured discovery gain. The
[parity budget](quadratic_line_radius_moments.md) still
requires 927 draws and up to 13 restricted calls at
19,554–21,918 seconds per answer after allowances for
generation, failures, retries, proof and independent replay.
A natural remaining test is simultaneous critical truncation
at several distinct slopes. The present discrepancy estimate
controls one nonlinear endpoint, and a joint estimate would
have to handle cancellation among its different phases.
