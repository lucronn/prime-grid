# A cyclic tower for the shallow Lambert levels

## Test protocol · December 21, 2026

Use the [depth-doubling notation](gfn_theta_doubling.md#two-exact-decompositions).
Write \(U=T+T^2\), \(\Delta=T+T^4\), \(L_1=U\).
The predeclared independent check communicated before the run
was the following identity for \(2\le s\le10\) over
\(\mathbb F_2\), through degree 65,536.

\[
 (L_s+L_s^2)(1+L_{s-1})=\Delta^{2^{s-1}}L_{s-1}.
\]

Build each Lambert series by toggling all multiples of its
allowed denominators. Require a discrepancy at every level
if the factor \(1+L_{s-1}\) is dropped. Check the first
level against the unary squares, the second against
\(\Delta U^2\) for its odd part, and the two-class square
product below for all odd \(1\le a<2^r\), \(2\le r\le8\).
Reject any identity with a mismatched binary coefficient.

After this first run, extend the checks before testing the
degree proof. Verify the mixed product for every odd
\(3\le a<2^r\), \(3\le r\le8\), after multiplying both
indices by each of \(1,5,5+2^r\), at the same truncation.
Check the orbit length of 5 on the old classes and of
each lift on the new classes through \(r=15\). Require
each lift to have twice the old order. These are checks
of formal identities and class actions. They use no
primality labels, candidate selection or training.

## A recursion at every level

Let \(q\) be a formal variable, \(D=q\,d/dq\), and
\(T=\sum_{n>0}q^{n^2}\). All calculations are binary.
For \(s\ge1\), define
\[
 L_s=\sum_{\substack{d>0\\ d\equiv2^s\pm1\bmod 2^{s+1}}}
         \frac{q^d}{1+q^d}.
\]
The coefficient at \(2n\) is that at n, since all denominators
are odd. Thus \(D L_s=L_s+L_s^2\). At \(s=1\) the coefficient
counts all odd divisors, giving \(L_1=T+T^2=U\) and
\(D L_1=U+U^2=\Delta\). For every \(s\ge2\),
\[
 \boxed{\displaystyle
 D L_s=\Delta^{2^{s-1}}\frac{L_{s-1}}{1+L_{s-1}}.}
\]
In particular \(D L_2=\Delta U^2\) and
\(D L_3=\Delta^4 L_2/(1+L_2)\). The unique series with
zero constant term satisfying \(y+y^2=f\), \(f(0)=0\),
is \(\sum_{j\ge0} f^{2^j}\).

For the proof put
\[
 F_{r,a}=\sum_{\substack{x\in\mathbb Z\\x\equiv a\bmod 2^r}}
            q^{x^2},\qquad r\ge2,\quad a\ \text{odd}.
\]
Signs agree as series, \(F_{r,a}=F_{r,-a}\).
Each positive odd magnitude in the indicated pair of classes
occurs once. In particular \(F_{2,1}=\Delta\).
Two identities follow by splitting a class into its two lifts
and then multiplying the lifts.
\[
 \begin{aligned}
 F_{r+1,a}+F_{r+1,a+2^r}&=F_{r,a},\\
 F_{r+1,a} F_{r+1,a+2^r}
    &=F_{r,a+2^{r-1}}^2 \Delta^{2^{2r-1}}.
 \end{aligned}
\]

Indeed take \(x\equiv a\), \(y\equiv a+2^r\bmod2^{r+1}\).
Put \(u=(x+y)/2,\ v=(x-y)/2\). Then
\(u\equiv a+2^{r-1}\bmod 2^r\) and
\(v=2^{r-1}w\) with w odd. For each such u and each
positive odd \(|w|\), exactly one sign of w puts
\(u+v\) in the desired class modulo \(2^{r+1}\).
The two signs differ by \(2^r\bmod 2^{r+1}\) in that sum.
Then \(u-v\) automatically lies in the other class.
The exponent \(2u^2+2^{2r-1}w^2\) gives the product.

Take \(A=2^{r-1}\). Completing the square gives
\(F_{r,1}=q\Theta_A^{4A}\), with
\(\Theta_A=\sum_{k\in\mathbb Z}q^{Ak^2+k}\).
The even part of \(\Theta_A\) is \(\Theta_{2A}^2\).
The [Jacobi product derivative](gfn_theta_doubling.md#two-exact-decompositions)
gives \(D\Theta_A=\Theta_A L_{r-1}\), also valid for \(A=2\)
where the two residue classes exhaust the odds. Therefore
\[
 \frac{F_{r+1,1}}{F_{r,1}}=(1+L_{r-1})^{2^{r+1}},
 \qquad
 \frac{F_{r+1,1+2^r}}{F_{r,1}}=L_{r-1}^{2^{r+1}}.
\]
Divide the product at \(a=1,\ r\ge3\) by \(F_{r,1}^2\).
In the right side use the ratio of the two preceding lifts,
\(F_{r,1+2^{r-1}}/F_{r,1}=(L_{r-2}/(1+L_{r-2}))^{2^r}\).
Injectivity of the \(2^{r+1}\)-power map gives the claimed
recursion at \(s=r-1\).

## The degree is exact

Let \(K_r=\mathbb F_2(F_{r,a}:a\ \text{odd})\).
The split identity gives \(K_r\subseteq K_{r+1}\), starting at
\(K_2=\mathbb F_2(\Delta)\). The series \(\Delta\) has positive
order and so is transcendental over the constant field.
The extension \(K_r/K_2\) is cyclic of degree \(2^{r-2}\).
It has a generator acting by \(F_{r,a}\mapsto F_{r,5a}\).

First \(K_3\) is obtained by adjoining \(F_{3,1}/\Delta\),
whose two possible values solve \(y^2+y=\Delta^8\) by the
split product. Translation by \(\Delta^4+\Delta^2+\Delta\)
reduces the right side to \(\Delta\). This has a simple
pole at infinity, whereas any pole of a rational \(y^2+y\)
has even order. The quadratic is irreducible and its
nontrivial automorphism swaps the classes of 1 and 5.

To see why there is at most one quadratic per step,
let \(r\ge3\), choose each representative \(1<a<2^r\)
odd, and take \(b=1\) or \(-1\) so that \(u=(a+b)/2\)
is odd. Set \(v=(a-b)/2=2^k w\), with w odd.
Then \(1\le k\le r-1\) and \(0<u<a\). The mixed
product is
\[
 F_{r+1,a}F_{r+1,b}
  =\sum_{j=0}^1
    F_{r+1,u+j2^r}^{\,2}
    F_{r+1-k,w+j2^{r-k}}^{\,2^{2k+1}}.
\]
For x and y in the two specified input classes the half-sum
and half-difference are u and v modulo \(2^r\). Their lifts
have the same next bit relative to u and v because their sum
must be \(a\bmod2^{r+1}\). Dividing the even coordinate by
\(2^k\) gives the formula. It holds also after multiplying
\(a,b,u,w\) by any common odd m, since the lift offsets are
unchanged modulo the appropriate periods.

In this mixed product the factors with level \(r+1-k\)
belong to \(K_r\). The first factors involve only u
and its other lift, which is \(F_{r,u}+F_{r+1,u}\).
The multiplier on the left is \(F_{r+1,b}=F_{r+1,1}\ne0\).
Induction over a therefore shows
\[
 K_{r+1}=K_r(F_{r+1,1}),\qquad [K_{r+1}:K_r]\le2.
\]
The generator satisfies the separable quadratic with the
sum and product above.

Suppose the automorphism multiplying the old indices by 5
has already been constructed. Extend it to an embedding
of \(K_{r+1}\) into an algebraic closure. The image of
\(F_{r+1,1}\) must be one of \(F_{r+1,5}\) and
\(F_{r+1,5+2^r}\) by the quadratic. Call this index m.
At every old level m acts just as 5 does. Applying the
mixed product inductively now forces the embedding to send
every \(F_{r+1,a}\) to \(F_{r+1,ma}\), so it is an
automorphism.

Both lifts \(m\equiv5\bmod8\) have order \(2^{r-1}\)
modulo \(2^{r+1}\) up to sign. Indeed
\(\nu_2(m^{2^j}-1)=j+2\) by successive squaring, and
all powers are \(1\bmod4\). Distinct classes up to sign
give different series by their disjoint supports.
Thus this automorphism has twice the old order, attaining
the upper bound on \([K_{r+1}:K_2]\). It follows that
the extension is cyclic with the full degree and either
lift is available, completing the induction.

## What a sum of shallow levels retains

The recursion solves backwards via
\[
 L_{s-1}=\frac{L_s+L_s^2}{\Delta^{2^{s-1}}+L_s+L_s^2}.
\]
The lift ratios and generation argument show that
\(K_{s+2}\subseteq K_2(L_s)\), since all earlier \(L_j\)
are recovered this way. The recursion uses at most s
quadratics, including \(L_1\), so equality holds.

In particular **any linear combination over \(K_2\) of
\(L_1,\ldots,L_s\) with nonzero final weight has degree
\(2^s\)**. The unique involution of the cyclic extension
fixes earlier levels and changes \(L_s\) by one. Every
nontrivial subgroup would contain that involution, so
the combination has trivial stabilizer. This applies to
the upper block \(B_{s+1}=L_1+\cdots+L_s\) with the
unit denominator included there. The analogous combination
of odd parts \(D L_j\) has degree \(2^{s-1}\) for \(s\ge2\),
since the last odd part generates \(K_{s+1}\) and all
others belong to \(K_s\).

Adjoining T cuts each degree by two when it is at least
two. Indeed \(K_3=\mathbb F_2(U)\) and \(T^2+T=U\) is
irreducible over that field by the same pole argument.
The quartic extension \(\mathbb F_2(T)/K_2\) is nonnormal.
The roots of \(y^4+y=\Delta\) are T translated by the
elements of \(\mathbb F_4\), and the rational function
field has constants \(\mathbb F_2\). A nonnormal extension
cannot be intermediate in a cyclic Galois extension.
Thus the quadratic over \(K_3\) stays irreducible at every
higher level, giving degree \(2^{s-1}\) for \(L_s\) over
\(\mathbb F_2(T)\) and \(2^{s-2}\) for \(D L_s\), \(s\ge2\).

## Reproduction and limits

Run the [binary polynomial checker](gfn_theta_tower.py)
with the system Python.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_tower.py
~~~

Through degree 65,536 all nine recursion steps, 254 split
products and 738 mixed products matched. All 26 lift orders
doubled. Dropping the denominator first failed in degrees
4, 10, 22, 46, 94, 190, 382, 766 and 1,534 respectively.
The first run covered the recursion and split products and
used .38 CPU seconds, .39 wall seconds, 19,103,744 bytes
peak RSS. The expanded replay used .39 CPU seconds, .41
wall seconds and 19,300,352 bytes peak RSS. Both used a
single low-priority Python 3.14.6 process on an Apple M4,
with no GPU or cloud work. The derivation of the second
level is independent of the quadratic-norm argument.
The extra degree statements have finite checks of their
identities and await independent proof review.

The tower costs linearly many formal relations in s.
The degree addresses expansion in a field basis, leaving
open direct extraction at the required single index.
No measured saving is credited to the
[matched campaign](gfn_wave.md#projected-cost-at-matched-odds)
of 112,825.407822 T4-years for probability .500088250031.
The next useful test is to exploit the level recursion
inside the target coefficient, charging the number and
size of all auxiliary coefficients that remain.

## Trace test protocol after the tower checks

Before replaying the new trace formula, check \(1\le r\le6\)
and \(1\le s\le r\). Predict an exact polynomial for the
selected coefficients of \(\Delta (D L_s)^{2^{r+2}}\)
with extreme degrees \((2^s-1)^2+2^{r+2}\) and
\(1+2^{s+r+1}\). For the sum over s predict extreme
degrees \(1+2^{r+2}\) and \(1+2^{2r+1}\).
Use the signed-exponent recurrence below to construct the
support by symmetric difference. Evaluate at the unary
odd squares through degree 8,193 and compare all indices
\(N\equiv1\bmod 2^{r+2}\) in this range to direct Lambert
multiples. Also check the original levels by summing the
successive odd-part projections. Require a mismatch outside
the selected residue for at least one odd-part polynomial.
Reject on any discrepancy in the selected class or either
extreme degree. This replay needs no new candidate labels.

The first trace run rejected the diagonal prediction at \(r=s=1\).
At degree 9 the full level has coefficient one despite the
zero trace. The original sum uses the class at depth \(s+2\)
and the full Frobenius power at \(r=s\) isolates it only at
even normalized indices. For the corrected replay keep every
odd-part test, test the full formula for all \(s<r\) and the
even diagonal, and retain the odd diagonal as a negative control.

## Projecting to a polynomial in the odd squares

For any \(G\in K_{r+1}\) and \(N\equiv1\bmod2^{r+2}\),
\[
 [q^N]\Delta G^{2^{r+2}}
 =
 [q^N]\operatorname{Tr}_{K_{r+1}/K_2}
       (F_{r+1,1}G^{2^{r+2}}).
\]
Each conjugate of G is a Laurent series with integral exponents.
After the Frobenius power, the term indexed by odd m in the
trace has all its exponents congruent to \(m^2\bmod2^{r+2}\).
The desired class requires \(m\equiv\pm1\bmod2^{r+1}\).
Only the identity contributes. The same class selects
\(F_{r+1,1}\) in the splitting of \(\Delta\). For a factor
already defined at a lower level, tracing down to that level
simply replaces the leading F by its coarser version, since
the two lifts sum to the old class.

Here is explicit support for the projected odd parts. Put
\(W_0=1\) and \(W_s=L_s/(1+L_s)\) for \(s\ge1\). Then
\[
 D L_s=\Delta^{2^{s-1}} W_{s-1},\qquad
 W_s+W_s^{-1}=1/(D L_s).
\]
For any integer e let
\[
 R_s(e)=\operatorname{Tr}_{K_{s+2}/K_2}
          (F_{s+2,1} W_s^{e\,2^{s+2}}),\qquad
 R_0(e)=\Delta .
\]
Define \(P_0=P_1=1\), \(P_{e+1}=xP_e+P_{e-1}\) in
\(\mathbb F_2[x]\), with backward extension \(P_e=P_{1-e}\).
Then
\[
 R_s(e)=\sum_{i\ge0} [x^i]P_e(x)\,
         \Delta^{-i2^{2s+1}} R_{s-1}(-2i).
\]
Indeed the last involution interchanges \(L_s\) and
\(1+L_s\), inverting \(W_s\). Factoring out \(F_{s+1,1}\)
in the relative trace gives the \(2^{s+2}\)-th power of
\[
 \frac{W_s^e+W_s^{1-e}}{1+W_s}
  =P_e(W_s+W_s^{-1}).
\]
The last equality follows from the two initial values and
the recurrence. Substitution of \(1/(D L_s)\) gives the
formula, which is a finite Laurent polynomial recursion.

For \(1\le s\le r\) put
\[
 A_{r,s}=\Delta^{2^{s+r+1}}R_{s-1}(2^{r-s+1}),
 \qquad A_r=\sum_{s=1}^{r}A_{r,s}.
\]
Tracing the odd part gives
\[
 [q^N]\Delta(D L_s)^{2^{r+2}}=[q^N]A_{r,s},
 \qquad [q^N]\Delta(D B_{r+1})^{2^{r+2}}=[q^N]A_r.
\]
These are **polynomials**. Their exact extreme degrees in
\(\Delta\) are
\[
 \begin{array}{c|cc}
       & \text{minimum} & \text{maximum}\\
 A_{r,s} &(2^s-1)^2+2^{r+2} &1+2^{s+r+1}\\
 A_r &1+2^{r+2} &1+2^{2r+1}.
 \end{array}
\]
All degrees are \(1\bmod8\). To see this, \(P_e\) has
constant coefficient one and is monic of degree
\(\max(e-1,-e)\). Starting from \(e=2^{r-s+1}\), taking
zero at every step gives the highest degree uniquely.
The largest first subtraction uses \(i=e-1\), the next
uses \(2i\), and so forth. A smaller index cannot increase
any later maximum, so the lowest degree is unique too.
For \(s>1\) the total largest subtraction is
\[
 (e-1)\sum_{j=0}^{s-2}2^j 2^{2s-1-2j}
   =(e-1)2^{2s}(1-2^{1-s}).
\]
For \(s=1\) this is zero. Subtracting from the largest
degree gives the table. Its endpoints increase strictly
with s, so the two outside endpoints persist in the sum.

At \(r>s\) the original levels also have a finite rule,
\[
 [q^N]\Delta L_s^{2^{r+2}}
   =[q^N]\sum_{t=s}^{r-1} A_{t,s},\qquad
 [q^N]\Delta B_r^{2^{r+2}}
   =[q^N]\sum_{t=1}^{r-1} A_t .
\]
For the first equality descend to \(K_{s+2}\), then
telescope the successive Frobenius powers of \(L_s\).
Consecutive powers differ by the matching power of
\(D L_s\). The initial trace of
\(F_{s+2,1}L_s^{2^{s+2}}\) vanishes because the initial
product is \(F_{s+1,1}(D L_s)^{2^{s+2}}\), fixed by the
involution. Summing over s gives the second equality.
For \(r=s\) the first rule guarantees zero under the
additional restriction \(N\equiv1\bmod2^{s+3}\), when
the class indeed isolates \(F_{s+2,1}\). At the ordinary
diagonal the full factor \(L_s\) lies one field above
\(K_{s+1}\), unlike \(D L_s\).

## Projected checks and consequences

The corrected replay passed 6,714 selected coefficients
through degree 8,193. There were 2,878 differences between
the odd-part expressions outside the selected class and
44 failures on the excluded odd diagonal for the full levels.
The respective support sizes of \(A_1,\ldots,A_6\) were
1, 3, 8, 20, 59 and 203. The result is a degree and
support formula for an entire projection. It bounds no
single-index extraction method from below.

Combined with the [odd reflection](gfn_theta_odd.md), the
signed divisor correction at \(r\ge2\) and \(N>1\) in the
selected class has the polynomial representative
\(A_r+\Delta^{1+2^{2r+2}}\). The leading monomial of this
representative is the added term, and the next highest is
\(\Delta^{1+2^{2r+1}}\). Distinct polynomials may agree on
the selected coefficients. A further test would exploit
this freedom to reduce the extraction cost.

The [checker](gfn_theta_tower.py) now includes the trace
checks. The trace portion alone ran using the following
command.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u -c 'from gfn_theta_tower import check_trace
check_trace()'
~~~

The failed and corrected runs used .03 and .05 CPU seconds,
.05 and .06 wall seconds, with peak RSS 19,578,880 bytes.
Total across this note was .85 CPU seconds and .91 wall
seconds, all on the same M4. The traces earn no projected
campaign saving without a faster coefficient evaluation.
