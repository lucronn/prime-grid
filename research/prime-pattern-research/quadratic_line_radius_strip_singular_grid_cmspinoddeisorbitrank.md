# Rank of the successive all-ones sections

## Protocol · 2026-12-19

Take either [unary product](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
and project away multiples of three in the original
norm. Test whether iterating the odd binary section
closes in a small fixed linear space. Seek independent
rows all the way from zero sections to \(d-3\), even
when the remaining high index runs over a common
subinterval of the production window and the norm
passes the wheel. Use the same Dirichlet GRH assumption
as the wheel supply estimate. Reject a rank claim if
the isolating congruences exhaust the available primes
or exceed the error budget for the interval.

For \(k=0,\ldots,10\) and odd \(m\) from 1 through
127 then 129 through 255, expand both triangular
products by positive odd squares and compare every
projected term at \(N_k=2^{k+3}m-1\) to the parity
of a direct count of divisors below the square root.
Predict full row rank on each interval. Keep all
multiples of three as a separate unprojected control.
Try each grouped exclusion at several odd multiples,
including shared factors 5, 17, 257, 65,537, 641
and 274,177 when applicable. Check coprimality
against the exact geometric quotient criterion.
Require the naive rule without the coprimality
test to fail. Bound the production exception count,
fresh-prime supply and GRH margin by integer or
rational arithmetic. Use one timed, low-priority
local process, no production powers and no fitted
model. Reject identities on a single discrepancy.

## Fixed linear states

Over the binary field let \(P(t)\) be either
\(\Phi(t)\Phi(t^6)\) or \(\Phi(t^4)\Phi(t^3)\),
where \(\Phi(t)=\sum_{i\ge0}t^{i(i+1)/2}\). Zero
the coefficients at \(3\mid8n+7\), calling the
result \(F\). Optionally also zero all terms with
\(\gcd(8n+7,M)>1\) for the [wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
Use the odd section
\[
     C\left(\sum_n a_nt^n\right)=\sum_{n\ge0}a_{2n+1}t^n.
\]
The coefficient at \(m-1\) of \(C^k F\) comes
from \(2^k m-1\) in \(F\), hence from the norm
\[
             N_k=2^{k+3}m-1 .
\]
The two products agree after projection. The bit
is zero when \(N_k=2\bmod3\), and at
\(N_k=1\bmod3\) it is \(\tau(N_k)/2\bmod2\)
before the optional wheel. These facts follow from
the [unary representation identities](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
Since every \(N_k=7\bmod8\), the integer half
exists. Odd \(m\) fixes \(v_2(N_k+1)=k+3\).

Take \(K=166490646,\ d=111490646,\ D=2^d\),
\(X={T'}^2\) and \(2^{K-1}<T'\le2^K\).
**Under Dirichlet GRH** the matrix
\[
    \left([t^{m-1}]C^kF\right)_{
      0\le k\le d-3,\quad
      2^{2K-d-3}\le m<2^{2K-d-2},\ m\ {\rm odd}}
\]
has full row rank **111,490,644** over the binary
field and every extension. For the deepest section,
all these norms lie in \([X/8,X)\) since
\(T'<2^K\) in the wheel plan and the lower
power of two for \(m\) is even. Earlier rows test
the recurrence on the same high indices, with
smaller norms. The columns used in the proof
need not occur on one realized grid.

In particular a fixed transition on linear states
with fixed linear readout of these series needs at
least this many dimensions. The same applies to an
annihilating constant-coefficient recurrence starting
at the initial row, counting the recurrence order.
Even without projection, the even-indexed rows from
either raw product have rank at least 55,745,322.
For those rows the mask at three is a single
column projection independent of \(k\), and the
rank result holds with the wheel omitted. The
bound allows nonlinear evaluation, shifts depending
on the level and methods aimed only at the final
weighted scalar. It gives no operation lower bound
for those methods.

## A triangular family of columns

For each \(k\), arrange that \(N_k\) is prime
and that all entries \(j>k\) in its column are
zero. Put \(r=j-k\), so \(1\le r\le d\), and set
\[
 F_b=2^{2^b}+1,\qquad
 G=\frac{2^{68}+1}{17^2},\qquad
 H=3\left(41G\prod_{b=1}^{10}F_b\right)^2 .
\]
Here \(F_b\) is a Fermat number, distinct from
the series \(F\). Prescribe
\[
       2^{k+3}m\equiv-1\pmod H,\qquad m\equiv1\pmod2.
\]
Thus \(N_k\equiv-2\bmod H\), a unit congruent
to one modulo three. For odd \(r\),
\(N_{k+r}\equiv-2^r-1\equiv0\bmod3\), so the
projection removes it.

Consider a pair \((s,W)\) from
\[
     (2^b,F_b)\quad(1\le b\le10),\qquad
     (10,41),\qquad (68,G).
\]
In every case \(W^2\mid H\) and \(2^s+1=Wc\)
with \(\gcd(W,c)=1\). Each \(W\) is a nonsquare
and is one or five modulo eight. For \(F_b\) the
number is one greater than a positive square.
For 41 use \(2^{10}+1=25\cdot41\). For \(G\),
the lifting-the-exponent formula gives
\[
   v_{17}((2^4)^{17}+1)=v_{17}(2^4+1)+v_{17}(17)=2.
\]
Thus \(17\nmid G\), and \(G\) is a nonsquare
since \(17^2G\) is one greater than a positive
square. For every prime \(p\mid G\), the order
of two divides 136 and does not divide 68.
Its only possibilities are 8 and 136. Order
8 would give \(p\mid 2^4+1=17\), already
excluded. In particular \(p\ge137\), and
\(G<2^{60}<137^9\) allows at most eight distinct
prime divisors.

If \(r=st\) with \(t\) odd, then
\[
    N_{k+r}\equiv-2^{st}-1\bmod W^2,\qquad
    \frac{N_{k+r}}{W}\equiv-ct\bmod W .
\]
The second identity follows by expanding
\((-1+Wc)^t\) modulo \(W^2\). When
\(\gcd(t,W)=1\), the two factors \(W\) and
\(N_{k+r}/W\) are coprime. The cofactor is
seven or three modulo eight and hence also
a nonsquare. Multiplicativity gives \(4\mid
\tau(N_{k+r})\). This kills the projected
bit in all cases.

### Counting the exceptions

Write \(r=2^b t\) with odd \(t\) for even \(r\).
At \(b=1\) the first test fails only if \(5\mid t\).
Use \(s=10\) then, leaving \(205\mid t\) as the
exception. At \(b=2\), first require \(17\mid t\)
for failure, then use \(s=68\). A remaining failure
forces \(17p\mid t\) for some prime \(p\mid G\).
At \(b=3,4\) use the primes 257 and 65,537
respectively. At \(5\le b\le10\) every prime
\(p\mid F_b\) has \({\rm ord}_p(2)=2^{b+1}\).
In particular \(p=1\bmod8\), so two is a square
and the order divides \((p-1)/2\). Thus
\(p\ge2^{b+2}+1\), and the number of distinct
prime divisors is at most
\(\lfloor(2^b+1)/(b+2)\rfloor\).

Use \((c_b,w_b)=(1,205),(8,17\cdot137),(1,257),
(1,65537)\) for the first four cases and
\((\lfloor(2^b+1)/(b+2)\rfloor,2^{b+2}+1)\)
afterwards. Odd multiples of any fixed divisor
\(w\) among \(t\le d/2^b\) number at most
\(\lceil d/(2^{b+1}w)\rceil\). Charge every
difference with \(2^{11}\mid r\) in full. The
total number requiring individual treatment
is bounded by
\[
  \sum_{b=1}^{10}c_b
        \left\lceil\frac{d}{2^{b+1}w_b}\right\rceil
         +\left\lfloor\frac d{2048}\right\rfloor
      =367468<370000 .
\]

### Fresh primes for each exceptional difference

For each such \(r\) choose two distinct fresh
primes \(p,q\) in \([2^{29},2^{30})\) avoiding
\(H(2^r-1)\). The [Rosser–Schoenfeld estimates](https://doi.org/10.1215/ijm/1255631807)
\(\pi(x)>x/\log x\) for \(x\ge17\) and
\(\pi(x)<1.25506x/\log x\) for \(x>1\)
give an interval count exceeding
\[
    \frac{2^{30}}{30\cdot.694}
      -\frac{1.25506\cdot2^{29}}{29\cdot.693}
         > 18044962 .
\]
The integer \(H\) has 4,225 bits, below 4,300.
The number of choices forbidden at any step
is at most
\[
  \lfloor d/29\rfloor+\lfloor4300/29\rfloor
           +2\cdot370000=4584653 .
\]
For both \(v=p,q\), prescribe
\(N_{k+r}\equiv v\bmod v^2\). This fixes a
unique class of \(m\) modulo \(v^2\), with
\(N_k\equiv2^{-r}-1\ne0\bmod v\). Both fresh
prime valuations in \(N_{k+r}\) are one, so
\(4\mid\tau(N_{k+r})\) again.

### A prime in the specified high window

The Chinese remainder theorem now puts \(N_k\)
in a unit class modulo
\[
       Q=2^{k+4}H\prod_{p,q}p^2 q^2,\qquad
       \log_2 Q< k+4+44404300 .
\]
Set \(Y=2^{k+3+2K-d-3}=2^{k+221490646}\).
Uniformly up to \(k=d-3\),
\[
              \log_2(\sqrt Y/Q)>10595697.5 .
\]
Use the [explicit cyclotomic estimate](quadratic_line_radius_strip_grh.md)
under Dirichlet GRH at \(Y,2Y\). The bracket
in that estimate is below \(\log(2Y)\) since
\(\log Q<\log Y\) and \(\log Y>10^8\).
The main prime count is at least
\(Y/(Q\log(2Y))\), and the sum of the two
endpoint errors is at most
\(3\sqrt Y\log(2Y)\). Their ratio to the
main term is at most
\(3Q\log^2(2Y)/\sqrt Y<1\), using
\(\log(2Y)<2^{28}\). Thus there is a prime
\(N_k\) in that class in \([Y,2Y)\). It passes
the wheel, and \(m=(N_k+1)/2^{k+3}\) is odd
so it misses the even upper endpoint. The
resulting triangular submatrix has diagonal
ones, proving the rank claim.

For an unbounded high index, independence
of any finite initial segment is unconditional.
Use the same prescription at three, give each
positive even difference its own two fresh primes
avoiding \(2^r-1\), and use Dirichlet's theorem
in the resulting reduced class. The grouped
construction above serves to fit the modulus
into the finite target interval.

## Reproduction and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisorbitrank.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisorbitrank.py)
found rank 11 on each set of 64 odd columns.
At 704 positions per set, 99 then 70 bits were
one. Projection removed 236 then 231 positions,
including 86 then 61 disagreements between the
two raw products. Both projected products agreed
with the independent divisor counts. All 178
geometric quotient checks matched, with seven
cases where dropping the coprimality condition
would give an invalid factor split. For instance
\(r=10\) gives \(5^2\mid2^{10}+1\).
One local run used **.07 M4 CPU seconds**, .10
wall and 16,744,448 bytes peak RSS.

The finite argument is existential and constructs
no production prime by computation. It gives
no change to the 681-grid conditional floor,
the acquisition budget or the proof and replay
cost. A direct recurrence for the single
coefficient with its weighted progression still
needs separate evaluation.
