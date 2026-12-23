# Removing a block of odd Lambert coefficients at a selected input

## Protocol before checking · December 21, 2026

Follow the [doubling calculation](gfn_theta_doubling.md#two-exact-decompositions)
but keep **only odd residual exponents** in the block. Write
\(A=2^r,\ r\ge2,\ N=4AM+1,\ M>0,\ T=\sum_{n>0}z^{n^2}\),
\(\Delta=T+T^4\), and \(D=z\,d/dz\). In characteristic two let
\(B_{r+1}\) count divisors congruent to either sign of one
modulo \(2A\) and \(L_s=B_s+B_{s+1}\). Let
\(Q_i(N)=[z^N]\Delta^{1+2^{i+2}}\). Each Q counts pairs of
positive odd integers. Use only parity.

* Predict \([z^N]\Delta (D B_{r+1})^{4A}=Q_{2r}(N)+E\).
  If M is even, E counts signed divisors of N of magnitude
  below its root with \(d=1+2A\bmod4A\). If M is odd,
  E counts signed divisors \(d=1\bmod4A\) in the same range,
  plus a correction of one for any square N. Prove by an
  odd-variable reflection and independently by differencing
  if both normalized indices exist. Require the two signs
  and both fixed cases, failures when skipping E, and failures
  when dropping either sign of the odd-M square correction.
* For \(r=2,\ldots,9,\ 1\le M\le2048\) build the odd
  block directly from denominator progressions. Compare to
  odd square pairs and literal signed divisors. Independently
  count by listing odd e and d from actual residual factors
  on all \(M\le128\), testing the reflection, swap and
  square intervals term by term. Require failures of the
  variant which includes even e and of the one dropping
  the negative signed denominators. Separately check
  \(D L_2=\Delta(T^2+T^4)\) and its two integer norm counts
  through degree 4096.
* On \(X=2^h w\), \(h=3,\ldots,10\), odd \(1\le w\le31\),
  \(N=X^2+1\), use all \(2\le r\le2h-3\). Compare direct
  small-level Lambert sums at depth \(r+1\) with the XOR of
  \(Q_i+Q_{2i}\) for \(2\le i\le r\), including each E.
  Use the diagonal start at depth 2. Check the weaker
  restriction on the divisors when all prime factors equal
  one modulo \(2^{r+2}\). Require nonzero E somewhere on
  the unrestricted panel and nonzero Q on the forced-zero-E
  stratum. Include the fourth powers \(X=B^2\) with B a
  multiple of four through 128, deduplicating X. Use literal
  trial divisors for the stratum and no fitted thresholds.
* At shift 48 determine the full range where the known
  congruence makes E vanish uniformly. Count the residual
  coordinate positions at the largest such r and compare to
  the previous full scan. A shorter exponential expansion
  earns zero credit unless it leads to a feasible evaluator.
  These are exact identity checks, with no ranking or
  training and no inspection of any unknown physical label.

## Correction by inspection before running

For the signed denominator \(d=1+2A m\) and odd signed
multiplier e, the reflection coordinates are
\(n=k+e,\ u=-e,\ v=k+n-2m\). Both u and v are **odd**.
Thus zero product is impossible, including at an odd-M square.
The interval in the full block used step one in the denominator
index. Here it would require an odd \(2m\). Remove the predicted
square correction for both signs and require counterexamples
to the earlier formula at both signs. This revision precedes
all controlled results.

## The odd block

For \(N=4AM+1,\ M\ge1\), let
\[
 E_r(N)=\#\{d\in\mathbb Z:d\mid N,\ 0<|d|<\sqrt N,\
                  d\equiv1+2A(1-M)\pmod{4A}\}\bmod 2 .
\]
Then, with the unit denominator included,
\[
 \boxed{\displaystyle
 [z^N]\Delta (D B_{r+1})^{4A}=Q_{2r}(N)+E_r(N).}
\]
There is no square exception. The left side uses the odd
coefficients of a whole family of denominator classes. The
right side uses just one pair of odd squares and a divisor
class. This holds for every positive M.

Indeed the odd square on the left must be the square of a
unique signed \(1+2Ak\). Represent a denominator by its unique
signed value \(d=1+2A m\), with signed multiplier e of the
same sign. Then
\[
  M=Ak^2+k+de,\qquad e\text{ odd},\quad de>0.
\]
Set \(t=k+e,\ u=-e,\ v=k+t-2m\). Both u and v are odd and
\[
 t\equiv M\bmod A,\qquad uv=(M-t)/A-t^2,\qquad
 2m=u-v+2t,\qquad -du>0.
\]
Conversely these conditions recover every term using \(k=u+t\).
The reflection \((u,v)\mapsto(-v,-u)\) keeps m fixed
and changes the admissibility test to \(dv>0\). For \(uv<0\)
it cancels all admissible terms except \(u=-v\). At a fixed
point \(m=k\) and
\[
                     N-d^2=4Ade .
\]
Thus \(d\mid N,\ |d|<\sqrt N\) and \(k\equiv1-M\bmod2\).
Conversely those constraints ensure integral e because d
is coprime to \(4A\), and the last congruence makes e odd.
This is precisely \(E_r\).

For \(uv>0\) one term per reflection orbit is admissible.
Swapping u and v sends m to \(2t-m\), preserves parity
of both coordinates and commutes with reflection. The
surviving orbits have \(u=v\), one per positive odd u with
\[
             N=(1+2At)^2+(2Au)^2.
\]
These give precisely \(Q_{2r}\), since the signed odd leg
is unique and the equation forces \(t\equiv M\bmod A\).
All orbit counts are finite by the bound on the positive
product and the original finite expansion. Neither coordinate
can vanish.

For even M there is a second derivation. Compare the
[full blocks](gfn_theta_doubling.md#extension-to-every-integral-starting-index)
at r and \(r+1\). At r the diagonal \(L_r\) vanishes,
so \(B_r\) can be replaced by \(B_{r+1}\). The even part
of the latter comes exactly from the next block. The two
signed divisor terms leave the class \(1+2A\bmod4A\),
and the two square-root corrections agree, since both select
the same signed root. The two coefficients \(S_{2r}\) and
\(S_{2r+2}\) leave the odd second leg of \(Q_{2r}\).

### What happens to all the lower levels

Let \(C_{j,s}=[z^N]\Delta L_s^{2^{j+2}}\) and
\(G_j=\sum_{s=2}^{j-1} C_{j,s}\), so \(G_2=0\).
For \(N\equiv1\bmod 2^{r+3}\), the diagonal \(C_{r,r}=0\).
Each allowed denominator is odd, so \(D L_s=L_s+L_s^2\).
Consequently
\[
 \begin{aligned}
 G_{r+1}+G_r
  &=[z^N]\Delta\left(\sum_{s=2}^{r}D L_s\right)^{4A}\\
  &=Q_r(N)+Q_{2r}(N)+E_r(N),\\
 G_{r+1}&=\sum_{i=2}^r\big(Q_i(N)+Q_{2i}(N)+E_i(N)\big).
 \end{aligned}
\]
Here \(B_2=T+T^2\) has odd part \(\Delta\), by pairing the
odd divisors, and the small sum is \(B_2+B_{r+1}\) before
taking odd parts. Replacing the odd square series by its
subseries on \(1\bmod 2^{j+2}\) in \(C_{j,s}\) gives exactly
the normalized coefficient in the original doubling problem.
In the final sum repeated Q indices cancel. The identity for
\(G_{r+1}\) is a restriction at a specified residue, compatible
with the [larger degree of the formal series](gfn_theta_tower.md#what-a-sum-of-shallow-levels-retains).

### Independent second-level derivation

Over the **integers** put \(T_2=T(z^2)\). The norm counts for
the Gaussian integers and \(\mathbb Z[\sqrt{-2}]\) respectively
give
\[
 \begin{aligned}
 \sum_{n>0}\sum_{d\mid n}\chi_{-4}(d)z^n &=T+T^2,\\
 \sum_{n>0}\sum_{d\mid n}\chi_{-8}(d)z^n &=T+T_2+2T T_2 .
 \end{aligned}
\]
Indeed both rings are norm Euclidean by rounding both
coordinates. Count signed representations divided by the
four or two units. A split prime of exponent e gives \(e+1\)
choices, an inert prime requires even exponent, and two
ramifies. Expanding the signed squares gives the displayed
series. For odd d, the half-difference of the characters
is odd exactly at \(3,5\bmod8\). Both vanish on even d.
Subtract and divide by two before reducing modulo two:
\[
 L_2=\sum_{0<a<b} z^{a^2+b^2}+T^3 .
\]
The odd part of the unordered term uses one even and one odd
square. In the other term \(D T=\Delta\), giving
\[
 L_2+L_2^2=D L_2=\Delta(T^4+T^2).
\]
The [independent tower derivation](gfn_theta_tower.md#a-recursion-at-every-level)
extends the relation to every level by using two lifts of
a signed square class.

## Results and cost

Run the [exact checks](gfn_theta_odd.py) on a single core.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_odd.py
~~~

* Both integer series, the half-difference and the odd-part
  expression matched through degree 4,096 with 417 nonzero
  odd coefficients.
* All 16,384 general rows matched. Omitting E failed 8,416
  times, allowing even multipliers failed 8,372 times and
  keeping positive signed denominators alone failed 3,069
  times. There were 8,892 positive and 770 negative signed
  fixed divisors. The abandoned square correction would have
  failed at 36 roots of each sign. The separate reconstruction
  on 1,024 rows covered 2,115 terms, 561 reflection fixed
  points and 48 swap fixed points.
* The 149 distinct X gave 1,300 rows and 169,327 literal
  lower-level positions. Direct denominator counts matched
  the telescoping formula throughout. The divisor bit was
  one in 89 rows. On the 252 rows with every prime factor
  one modulo \(4A\) it was always zero. There were 45
  nonzero \(Q_{2r}\) and 63 nonzero aggregate sums there.
  The full run used 1.28 CPU / 1.31 wall seconds on the M4
  with Python 3.14.6, peak RSS 18,448,384 bytes.

For \(N=X^2+1\) every positive divisor is one modulo four.
Negative signs thus disappear from \(E_r\). At the
[shift-48 inputs](gfn_circle_large_shift.md#candidate-supply-and-proof)
all prime divisors are one modulo \(2^{23}\) by the
order of the base, so **\(E_r=0\) for \(2\le r\le21\)**.
At \(r=22\) that congruence alone allows the selected
class. The last uniformly simplified odd block has r equal
to 21. The original signed \(1+2A k\) uses odd k from
\(-X/(2A)\) through \(X/(2A)-1\), exactly \(X/2^{r+1}\)
positions. For \(Q_{2r}\), enforce the stronger congruence
on the odd leg directly, writing it as
\(\lvert1+2^{2r+1}k\rvert\). Now k is odd since the
second leg is odd after scaling and \(N-1\) has more than
\(2r+2\) trailing zeros. This gives **\(X/2^{2r+1}\)**
positions, a factor \(2^r\) fewer before counting the cost
of each position. At r equal to 21 this is still at least
\(2^{166096360}\) square checks on the literal scan.
The factor \(2^{21}\) applies to this component alone.
The surviving \(Q_r\) and the initial parity count still
need evaluation. No measured time benefit or change in
[modeled campaign costs](gfn_wave.md#projected-cost-at-matched-odds)
follows. Next examine cancellation across r when the divisor
correction is allowed to vary.
