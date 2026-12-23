# False positives from a single circle parity bit

On the [700,755,298 square shifts](grid_parallel_sqjointtwelve.md)
with the original uniform common scale, the probability that **any
composite has odd circle count** is below
\[
                  1.886\cdot10^{-6}<2^{-19}.
\]
Every prime has odd count. The bound also applies if a procedure uses
XORs of subsets to recover an individual odd position. This is a
probability per fresh draw of the whole grid. It gives neither the
probability of a hit nor the conditional error given a hit. A recovered
position can use the existing deterministic order proof. The cost of
reading the parity is still open. [Replay](grid_parallel_sqjointtail.py)

For square multipliers above \(2^{256}\) the entire error is below
\(2^{-198}\). The critical range is where a square divisor is too
large to count by progression lengths, yet the remaining prime is too
large to enumerate by Pell equations. In that range the fixed part of
the scale supplies a second congruence with small complete exponential
sums. Additional square conditions at 500 primes improve the main term.

## Draw and reduction

Let \(J=700755298,\ W=27000000,\ Z=2^{83484745}\). Use the original
wheel L and the same set of multipliers j. For each position put
\[
 A=2^{63000000}Lj,\quad Y=A(6z+1),\quad n=1+Y^2,\qquad Z\le z<2Z .
\]
Pick a single uniform integer z for all positions. Write
\(L=L_0\prod_{q\le W,\ q=1\bmod4}q\) over primes. The integer
\(L_0j\) is coprime to six, has all prime factors at most 65,536 and
is below \(2^{142744+33}\). The size checks of the original grid give
\[
 2^{82611661}<A<2^{82611690},\qquad
 2^{332192818}<n<2^{332192878}.
\]
[Smooth integers](grid_parallel_smoothcount.md) ·
[Rational multipliers](grid_parallel_transfer.md)

Each prime divisor of n is one modulo four and exceeds W.
The number C of positive representations \(x^2+y^2=n\) with x odd
is \(\tfrac12\prod_{q^e\parallel n}(e+1)\). An odd count at a
composite requires
\[
                    1+A^2(6z+1)^2=p h^2,\qquad h>1
\]
with p prime. We bound all such solutions. Each pair \((p,h)\)
determines at most one z at a fixed position. All bounds below already
allow a union over J when described as grid probabilities.

## Small multipliers through \(B=2^{256}\)

For fixed h, the event \(h^2\mid n\) selects at most
\(2^{\omega(h)}\) residue classes of z modulo \(h^2\) by simple root
lifting. Incompatible factors of A give no hits. On each class the
remaining interval length is \(H\ge Z/(2h^2)\). A prime core exceeds
\(R=\exp(26000000)\), so every split prime \(W<q\le R\) outside h
must miss n. In the original progression and in each class the
divisibility event at such q has exactly two roots modulo q.

Use the [squared sieve](grid_parallel_sqjointaudit.md) on this class.
For squarefree d of eligible primes put
\[
 W_d=\prod_{q\mid d}\frac{2/q-[q\mid n]}{1-2/q},
 \quad g(d)=\prod_{q\mid d}\frac2{q-2},\quad G=\sum_{d\le R}g(d).
\]
On a survivor the sum of \(W_d\) through R equals G. The mean of
\(W_d W_f\) over a full period is zero off the diagonal and \(g(d)\)
on it. For one local weight the sum of absolute values is four,
and for its square at most four. CRT bounds the interval remainder
per pair by \(4^{\omega(df)}\le(df)^{1/10}\) since \(W>4^{10}\).
The surviving fraction is at most
\[
             1/G+R^{2.2}/H<1/G+\exp(-500000).
\]

To bound G let \(a(m)=\sum_{d\mid m}\chi_{-4}(d)\). The alternating
series for \(\pi/4\) gives
\[
 \sum_{m\le R}\frac{a(m)}m
 =\sum_{k\le R}\frac1k\sum_{d\le R/k}\frac{\chi_{-4}(d)}d
 \ge (\pi/4)\log R-1 .
\]
All \(a(m)\) are nonnegative. Group terms by the radical of their
eligible part, which is at most R. At each eligible prime the sum
of all positive powers contributes \((1-1/q)^{-2}-1\le 2/(q-2)\).
The factor at two is two, and the inert factors together are at most
\(\zeta(2)(1-2^{-2})(1-5^{-2})\). The other split factors give
\[
 U=\prod_{q\le W,\ q=1\bmod4}(1-1/q)^{-2}<10.287203
\]
times at most \(\exp(20/(W-1))\) for h, since \(W^{11}>B\).
Consequently
\[
  1/G\le
   \frac{(\pi^2/4)(24/25)U\exp(20/(W-1))}
        {(\pi/4)\log R-1}<1.193289\cdot10^{-6}.
\]

For \(S=\sum_{q>W,\ q=1\bmod4}q^{-2}\) over primes, the replay
gives \(S<1.127342\cdot10^{-9}\). The total mass
\(\sum_{h>1}2^{\omega(h)}/h^2\) on split support above W is at most
\(\exp(2S/(1-W^{-2}))-1\) by Euler products. Including floor error
\(h^2/Z<\epsilon=\exp(-500000)\), the grid contribution is at most
\[
 J(1+\epsilon)(1/G+\epsilon)
       \left(\exp(2S/(1-W^{-2}))-1\right)
   <1.885373\cdot10^{-6}.
\]
The calculation uses the unrounded upper bounds.

## Direct intermediate range and Pell tail

For \(B<h<Z/B\) use only the root classes and
\(2^{\omega(h)}\le\tau(h)\). Counting divisor pairs gives
\(\sum_{h\le x}\tau(h)\le x(1+\log x)\). Partial summation bounds
the grid contribution by
\[
             \frac J B\left(2(2+\log B)+1+\log Z\right)<2^{-200}.
\]

For \(h\ge 2^{125000000}\) we have \(p<2^{82192878}\).
For fixed p list the solutions of \(Y^2-ph^2=-1\) in increasing Y.
The quotient of any larger \(Y+h\sqrt p\) by a smaller one has norm
one and integral coefficients in \(\mathbf Z[\sqrt p]\). Its rational
part is an integer greater than one, so the quotient exceeds two.
There are fewer than \(2^{28}\) solutions since \(Y<2^{166096439}\).
This part of the grid probability is below \(2^{-1291809}\).

## The gap between these ranges

Use dyadic \(H\le h<2H\) from \(H=Z/B\) to below \(2^{125000000}\).
Then \(p\le P=\lfloor145 A^2 Z^2/H^2\rfloor\). Let D be the product
of the first 500 primes \(\ell>65536,\ \ell=11\bmod12\).
These inert primes divide neither A nor h. Put \(M=AD,\ Q=M^2\).
For each possible \(c=(6z+1)^2\bmod D^2\) the necessary condition is
\[
               p=b h^{-2}\bmod Q,\qquad b=1+A^2 c .
\]
Here b is a unit since minus one is a nonsquare at every auxiliary
prime. The number of c values is at most \(D^2/2^{500}\), since
modulo \(\ell^2\) there are only \(1+\ell(\ell-1)/2\) squares.

### Complete sums

Write \(e_Q(t)=\exp(2\pi i t/Q)\). Over units modulo Q use
\[
 K(r,s)=\sum_{x\bmod Q}^{*}e_Q(rx+sbx^{-2}).
\]
Expand \(x=u+Mv\) with u a unit representative modulo M. The inverse
square is \(u^{-2}-2Mvu^{-3}\bmod Q\). Summing over v therefore
gives zero unless \(ru^3=2sb\bmod M\), and otherwise gives M times
the phase at u. Let k count the distinct prime factors of M one
modulo three. Then
\[
                       |K(r,s)|\le M3^k\gcd(r,2s,M).
\]
Indeed divide the congruence and modulus by the common gcd. Any
remaining prime dividing just one coefficient makes a unit solution
impossible. With unit coefficients, cubing has kernel of size three
at powers of primes one modulo three and size one at the other
prime powers, including powers of two. Here three does not divide M.
Lifting back costs at most the gcd.

### Rectangular count

Expand the h and p intervals in additive characters modulo Q, counting
repeated residues with multiplicity. Their normalized Fourier
coefficients have constant terms \(H/Q,P/Q\) and absolute value at
most \(1/(2|r|)\) at a nonzero signed frequency r, by the geometric
sum. All terms with \(s=0\) together give \(P/Q\) times the number
of unit h in the interval, at most \(HP/Q\).

Put \(L_1=1+\log Q\). For both frequencies nonzero, use
\(\gcd(r,2s,M)\le 2\sum_{d\mid M,\ d\mid r,\ d\mid s}\varphi(d)\).
The absolute coefficient sum on nonzero multiples of d is at most
\(L_1/d\) for each axis. The total error on these modes is at most
\(2M3^k L_1^3\), since
\(\sum_{d\mid M}\varphi(d)/d^2\le L_1\). For \(r=0,\ s\ne0\)
the additional error is at most \(2M3^k(H/Q)\tau(M)L_1\).
Here \(\tau(M)\le2^{841363+142744+33+26+500}\) by multiplying
the separate divisor bounds for the wheel, \(L_0j\), the power of
two and D. Thus \(H\tau(M)<Q\), and \(L_1<2^{27}\).
The number of pairs for a fixed c is at most
\[
                         HP/Q + 2^{85}M3^k .
\]

The wheel contains 420,385 primes one modulo twelve. The primes
seven modulo twelve through 65,536 contribute at most 1,636 more,
and the auxiliary primes add none. Thus \(k\le422021\) and
\(3^k<2^{668888}\). Also \(D<2^{8112}\). Summing the main term
over c, all dyadic H and all positions, then dividing by Z, gives
at most
\[
   \frac J Z\sum_H\frac{145 Z^2}{2^{500}H}
       \le 290 J\,2^{256-500}<2^{-205}.
\]
There are fewer than \(2^{26}\) dyadic intervals. Even using \(D^2\)
for the number of c values in the error, the total is below
\[
 \frac{2^{30+26+85} A D^3 3^k}{Z}<2^{-179690}
\]
using the maximum allowed A. This bound allows all positive integers
as p in this range. Adding the four contributions for \(h>B\)
gives less than \(2^{-198}\).

## Checks

The integer sieve runs through \(16W\) on the progression one
modulo four. With \(T=2^{46}\), it bounds \(\log U\) by summing
\(2/q+1/(q(q-1))\) rounded up componentwise on the \(1/T\) grid.
The numerator is 164,022,550,724,652. The part of S through \(16W\)
uses \(\lceil T/q\rceil^2/T^2\) with total numerator
4,801,511,127,206,573,781. For the remaining tail put
\(\delta=\tfrac14\prod_{3\le r\le53,\ r\ {\rm prime}}(1-1/r)\).
There are 15 odd primes in this product. Inclusion-exclusion on
the progression and partial summation give an additional bound
\(\delta/(16W)+2^{15}/(16W)^2\).

An independent direct summation at 68,004 frequencies using exact
finite-field roots of unity agreed with the stationary congruence
calculation. It also checked the solution-count bound. On a reduced
scale with \(A=4,\ D=11\), all 52 nonsquarefree visits among 499
draws satisfied the lifted congruence. The replay took about 0.6 CPU
seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointtail.py
~~~

