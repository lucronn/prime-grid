# Exceptional split primes on the additive strip

## Protocol · 2026-12-18

Use the [signed strip](quadratic_line_radius_pool_geometry.md)
at \(n=65536\), with independent periods in the two arrays.
Keep the full positive cutoff and charge every prime in the
relative \(2^{-27}\) exterior. Test the new mean assumption
as a hypothesis only. Seek a conditional floor above .53
at lengths 128 and 127, with the [eight-call decoder](quadratic_line_radius_pool.md).

* For two and three indices predict that a split prime
  above the wheel can merge root classes exactly when it
  divides the period or one of the gap labels. Average
  the entire additional ideal loss through \(2^{64}\)
  by a squarefree expansion, including every CRT endpoint.
  Charge higher primes from the bit size. Require excesses
  below .00000287 and .00001002 respectively.
* At \(a=7,9,13\), \(L=1,7\) and \(q=17,23,31,41,47\)
  coprime to \(AL\), enumerate all residues of the period
  and every pair and triple from \(-2,-1,0,1\).
  Compare forbidden classes directly. Test both types of
  root collision. On the first three primes use \(a=7,L=1\),
  period \(31+6j\) at lengths 1, 19 and 113. Check the
  full expansion and its endpoint bound against the exact
  average. Try omitting the rounding error.
* Transfer the pair loss through conditional thinning.
  Compare a full triple debit with priority and the
  two-term cancellation bound. Check 103 plus 106 and the
  best allocation of 208 and 209 positions. Include all
  sampling, slot, proof and replay charges. One tiny local
  thread, exact rationals, no target powers or new labels.

## Which primes can merge two rows of the sieve?

Let \(X=2^{166096417}, A=X-1\). Keep the [strip notation](quadratic_line_radius_pool_geometry.md)
\[
 P=P_0+Dj,\quad 0\le j<R_0=2^{82292400},\qquad
 y_i=(2i+1)P+2h,\quad N_i=A^2-XL^2y_i^2 .
\]
Here \(D\) is the primorial through 127, \(h\) is uniform
on the centered residues modulo \(P\), and the consecutive
signed indices range from \(-n/2\) through \(n/2-1\).
For \(k=2,3\) fix a set \(I\) of \(k\) different indices
and let \(\mathcal D\) be its distinct positive differences.
Define
\[
 M_I(P)=P\prod_{d\in\mathcal D}(A^2-XL^2P^2d^2).
\]
For a split prime \(q>B=2^{20}\) coprime to \(A\),
the forbidden classes of \(h\bmod q\) at index \(i\)
satisfy \(y_i=\pm A/(L\sqrt X)\bmod q\). The two roots
within an index are distinct. Since \(0<d<n<q\), two
indices share a root of the same sign precisely if
\(q\mid P\). Opposite signs can share a root precisely
if \(A^2-XL^2P^2d^2=0\bmod q\). Thus omitting
\(q\mid M_I(P)\) leaves exactly \(2k\) forbidden classes.
All gap factors are positive since \((n-1)P<Y=A/(L\sqrt X)\).

For fixed \(P\), apply the [joint upper sieve](quadratic_line_radius_moments.md)
on the full \(P\)-term progression at \(z=2^{41146000}\).
At clipped arguments set the core-prime indicator to zero.
The square majorant remains valid throughout. Deleting each
exceptional split prime from the **ideal harmonic sums before
collapsing powers** costs \((1-1/q)^{-2k}\). Put
\[
 H_I(P)=\prod_{\substack{q>B,\ q\ {\rm split}\\
                    q\nmid A,\ q\mid M_I(P)}}(1-1/q)^{-2k}.
\]
The resulting upper bound on simultaneous core primality is
\[
 H_I(P)\,k!\left(
 \frac{7.696031554}{.31161166(41146000-20k)\log 2}
 \right)^k
 +\frac{z^2(1+\log z)^{4k-2}}{P}
 < H_I(P) c_k ,
\]
where \(c_2=1.5\cdot10^{-12}\) and
\(c_3=3.897\cdot10^{-18}\). The endpoint is below
\(2^{-480}\) since \(P>2^{82292742}\). This bound
uses only the established ideal deletion constant for
the wheel and prime divisors of \(A\) and the displayed
additional deletions.

## Averaging the whole exceptional product

Take \(T=2^{64}\) and \(w_q=(1-1/q)^{-2k}-1\).
For \(B<q\le T\),
\[
 w_q\le\frac{2k}{q-2k}\le\frac{b_k}{q},
 \qquad b_k=\frac{2k}{1-2k/B}<7.
\]
The condition \(q\mid M_I(P)\) uses at most
\(\nu=1+2\binom{k}{2}\) residues of \(j\bmod q\),
since \(q\nmid D\). Hence for a squarefree product \(s\)
of these primes the probability of all its divisibilities
is at most \(\nu^{\omega(s)}(1/s+1/R_0)\) by CRT.
Expanding over **every** subset, the mean of the product
through \(T\) is at most
\[
 \prod_q(1+\nu w_q/q)+R_0^{-1}\prod_q(1+\nu w_q).
\]
This handles periods longer than the sampling interval,
including subsets with no representative in it.
The second term is below \(2^{2224}/R_0<2^{-100}\),
since \(\sum w_q\le 7\log(T/B)<220\) even summing
over all integers. The first term is at most \(\exp(s_k)\),
where
\[
 s_k=\nu b_k\left(\frac1{4B}+\frac2{B^2}\right).
\]
Indeed the split classes are 1 and 7 modulo eight.
For each, its reciprocal-square sum is bounded by
the first term plus the integral with step eight.

Since \(\log_2 M_I(P)<82292744+3\cdot332192834
<1.1\cdot10^9\), the log of the
remaining product is at most
\[
 t_k=\frac{2k\cdot1.1\cdot10^9}{64(T-1)}
\]
by counting its prime factors above \(T\).
Using \(\exp(x)\le1/(1-x)\) on both small arguments gives
\[
 \mathbb E_P(H_I-1)\le
 \frac{1/(1-s_k)+2^{-100}}{1-t_k}-1<\eta_k,
 \qquad \eta_2=.00000287,\quad\eta_3=.00001002 .
\]
The respective upper estimates before rounding are
\(2.86106761\cdot10^{-6}\) and \(1.00138200\cdot10^{-5}\).
This is uniform in the chosen indices. No independence
between exceptional primes or between tuples has been used.

## Exterior primes and random sampling

The exterior \(Y_c=(1-2^{-27})Y\le y<Y\) contains
\(V\le2^{-27}Y/2+1\) positive odd integers, with
\(V>2^{82292729}\). Each positive label exceeds \(5X\).
The same ideal bound with \(k=1\), no extra deletions,
and \(V\) in the endpoint gives a prime fraction below
\(c_1=9\cdot10^{-7}\). The two signs together occupy
exactly two positions across the centered rows per
positive argument. Hence the expected number of exterior
prime positions per nominal slot is at most
\[
          2Vc_1/(nP)<c_1(2^{-27}+2^{-100})<2^{-47}.
\]
The [square-tail transfer](quadratic_line_radius_pool_geometry.md)
already counts all composite marks, including the exterior.
This allows the unmodified positive cutoff in every query.

For each of two independent arrays use 82,292,400 random
bits for the period index. For each of \(a_0,b\) draw
82,292,872 bits. With \(U=2^{82292872}\), accept values
below \(U-(U\bmod P)\) and reduce modulo \(P\). The
failure probability per draw is below \(2^{-128}\).
For \(\beta\) use at most 128 independent 17-bit attempts
at an exponent less than 65,537. Couple to unlimited
rejection sampling and debit the event of exhausting any
cap. This avoids conditioning the period law on acceptance.
The caps use 61,720,080 random bytes in total. Counting
also the exceptional \(h=0\) in all 255 possible rows,
the combined loss is less than \(2^{-120}\).

## Transferring the good-row probability

Let \(C\) count signed core-prime positions in a row,
with \(x(P)=\Pr(C=1\text{ or }2\mid P)\) and
\(c(P)=\Pr(C\ge3\mid P)\). For the new core assume
a prime proportion at least \(.87/W,\ W=2^{23}\),
among all positive odd arguments. The [exact strip mean](quadratic_line_radius_pool_geometry.md)
then gives the following constants.
\[
 \begin{aligned}
 \lambda&=(.87 n/W)(1-2^{-27})(1-2^{-139}),\\
 B_2&=\binom n2 c_2,\qquad p=\lambda-B_2,\\
 \delta&=B_2\eta_2,\qquad
 \gamma=\binom n3 c_3(1+\eta_3).
 \end{aligned}
\]
By \([C=1\text{ or }2]\ge C-\binom C2\) and
\([C\ge3]\le\binom C3\), we have
\[
 x(P)\ge p-\Delta(P),\qquad
 \Delta(P)=c_2\sum_{|I|=2}(H_I(P)-1),\qquad
 \mathbb E\Delta\le\delta,\quad\mathbb E c(P)\le\gamma .
\]
Here \(p=.003575698629\ldots,\ \delta=9.2447760384
\cdot10^{-9},\ \gamma=.000182811460\ldots\).
Rows in the same array are pairwise independent
**conditional on their period**. We average after the
following conditional estimates.

Write \(R=65537,\ m\le128\) and
\[
 B_m(t)=(1-(m-1)/R)(mt-\tbinom m2 t^2),\qquad
 K_m(t)=mt-(1+1/R)\tbinom m2t^2 .
\]
For the full debit, thin good rows independently to
\(t=\min(x(P),p)\) in the proof. The pairwise union
bound gives \(mt-\binom m2t^2\) for at least one.
On this event the prime-only polynomial in the outer
weight is nonzero and at most \(m-1\) weights erase it.
The wrap scalars are fixed and nonzero. Since \(B_m\)
has slope between zero and \(m\) on \([0,p]\), the
averaged lower bound on nonzero output is
\(b_m=B_m(p)-m\delta\). Charging a thinned good row
and a distinct row with three or more primes by
conditional pairwise independence gives the safe
lower bound \(b_m-m(m-1)p\gamma\).

For a sharper safe bound put \(\theta=p+.00001\).
When \(x(P)\le\theta\) count the actual good and bad
rows \(G,B'\). As in the [two-term argument](quadratic_line_radius_pool.md),
the probability over the outer weight of a nonzero
word with no bad row is at least
\[
                G-(1+1/R)\binom G2-GB' .
\]
At two good rows the possible cancellation costs at
most one weight because the difference of their
positions is a unit modulo \(R\). The conditional
expectation is at least
\(K_m(x(P))-m(m-1)\theta c(P)\).
On \([0,\theta]\), \(K_m\) increases at rate at
most \(m\). When \(x(P)>\theta\), thin to \(\theta\)
and use the generic polynomial bound instead.
The rational replay checks \(B_m(\theta)\ge K_m(p)\)
for every \(m\). Thus after averaging, a safe lower
bound valid in both cases is
\[
                    h_m=K_m(p)-m\delta-m(m-1)\theta\gamma .
\]
The thinning case still pays for cancellation by the
whole polynomial, including discarded good rows.

For lengths \(l,r\) define
\[
 E=(l+r)n(.0004/W+2^{-47})+2^{-120}.
\]
The full-debit floor is
\(b_l+(1-b_l)b_r-(l+r)\gamma-E\).
The two independent arrays with first-array priority give
\[
                  \boxed{h_l+(1-h_l-l\gamma)h_r-E}
\]
since a nonzero unsafe first array has probability at most
\(l\gamma\). For the simpler priority control use
\(b_m-m(m-1)p\gamma\) in place of \(h_m\).
The first total followed by seven child calls and an
empty last leaf on the second tree suffice as in the
[pool decoder](quadratic_line_radius_pool.md).

## Checks and cost

Run the [independent arithmetic](quadratic_line_radius_strip_sieve.py)
with

    rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_sieve.py

All 9,540 forbidden-class checks passed, including
300 collisions from the period and 960 from gap labels.
The 30 direct averages agreed with full CRT expansions.
Omitting the endpoint underestimated 21. The M4 used
.08 CPU seconds, .09 elapsed seconds and 16,711,680 bytes
peak RSS. The joint sieve uses the previously derived
wheel constant. The new arithmetic checks neither fit a
predictor nor estimate the assumed production prime mean.

| Array lengths | Nominal slots | Full debit | Priority | Two-term |
| --- | ---: | ---: | ---: | ---: |
| 128 + 127 | 16,711,680 | .53282530 | .55769743 | .55853775 |
| 103 + 106 | 13,697,024 | .47676389 | .49942612 | .50006410 |

The best two-term result at 208 rows is .49862776 at
103 plus 105. At 209 it is .50006410 at 103 plus 106.
The replay checks that every increment \(d=h_m-h_{m-1}\)
has \(128d<1\) and \(d(1-\max h_m)>\gamma+E_{\rm row}\),
where \(E_{\rm row}=n(.0004/W+2^{-47})\). These imply
positive increments in either array in the displayed
bound. Both sides of the crossing were searched over
every allowed allocation.

Reserve 75 of 365 days for setup, sampling, retries,
validation, decoding and failed work, and charge 1 ms
per nominal slot. For the deterministic proof and its
independent replay charge two paths of
\((4k_0-1)s+2k_0 d\) seconds each with
\(k_0=83048208,\ s=.0066899224\) seconds per square.
The three doubling prices \(d\) are zero, .001 and \(s\),
as in the [T4 model](quadratic_line_radius_moments.md).
The remaining average seconds per answer, including any
shared coefficient setup and rounding down, are

| Lengths | Free doubling | 1 ms | One square |
| --- | ---: | ---: | ---: |
| 128 + 127 | 2,574,324 | 2,532,800 | 2,296,531 |
| 103 + 106 | 2,574,701 | 2,533,177 | 2,296,908 |

If the rows are individually obtained and cached, their
respective per-row limits are 72,048–80,763 and
87,919–98,553 seconds. These are conditional acquisition
budgets. The full [Laurent tape](quadratic_line_radius_pool_geometry.md)
exceeds them. Direct evaluation of its twisted scalar
within budget and the core prime mean both remain open.
