# Two unary square series for the centered wheel word

## Protocol · 2026-12-19

Keep the [681-grid schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
with its full step-one ranks. Try the positive
solutions of \(x^2+u^2+6v^2=2y^2\) with \(u,v\)
odd, first requiring \(\gcd(x,u,v)\) to be a
square and then dropping that restriction. Predict
the reflected ideal bit in the first case and
ordinary half-divisor parity on selected positions
in the second. Try an alternative with \(4u^2+3v^2\).
Require a scalar expression with two common unary
series. Bound all ordinary composite marks on the
same wheel, including common factors and repeated
prime powers. Seek .503 after all debits at 681
draws, otherwise try 682. Check 680 as a control.

Use complete miniature grids with \(T'=M2^k\),
\(d=3,\ b=1\), first \((k,s,M)=(6,2,5)\) then
\((6,2,7)\). At all real-window slots, including
both signs and the holes at three, compare positive
square pairs against the two theta factors, direct
integer factorization and the two powers of the
triangular series. Check the local multiplicity
bound after grouping equal ordinary composite norms.
For each grid compare the full weighted coefficient
to an independent rank scan over the circle of
order 17. Test primitive-only content, dropping
the square condition and keeping only the linear
part of the progression of squares. Include the
scaled example \((x,y)=(25,50)\) to distinguish
square from primitive content. Reject an identity
on one discrepancy.

For the ordinary false upper sum the inert primes
above 1,024 through 65,536 with upward rounding.
Bound both tails by blocks of 840 integers and
use an integer three-divisor majorant above
\(2^{160}\). Check the floor using the published
rounded-down step-one floors, charging the
increment from the new false upper with rational
arithmetic. No fitted labels, production powers,
accelerator or cloud. Use one low-priority core.

## Result

At 681 independent starts, the ordinary ternary
word gives a **.503026440** conditional discovery
floor after all the prior debits and a new bound
on its composite marks. This uses Dirichlet GRH
and the same acquisition, proof and replay
assumptions as the circle calculation. The word
is one coefficient of a product of two unary
triangular series with a weighted list of square
progressions. Computing that coefficient at the
required price remains open.

## Ordinary and ideal bits

Use even \(3\nmid y\), \(x=1\bmod4\) and
\(N=2y^2-x^2>0\). When \(3\nmid x\) one has
\(N=7\bmod24\). Write
\[
   A(z)=\sum_{r>0\ {\rm odd}} z^{r^2},\qquad B(z)=A(z^3).
\]
All series identities are over the binary field.
The [unary Eisenstein identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisbits.md)
is \(AB=A^4+B^4\). Indeed, for positive odd
\(r,s\), the integer \(m=(r^2+3s^2)/4\) is odd.
Each ideal of norm \(m\) in the Euclidean
Eisenstein ring has six generators. Modulo two
its generators hit each nonzero residue twice,
so four have form \((r+s\sqrt{-3})/2\) with both
coordinates odd. Taking positive coordinates
divides the total by four. The ideal count is
\(\sum_{j\mid m}\chi_{-3}(j)\), by the splitting
of rational primes. It is odd just for a square
or three times a square, giving the identity.

Multiplying by \(B\) and using Frobenius gives
\[
       A(z)A(z^6)=A(z^4)A(z^3)+A(z^3)^5 .                        \tag{1}
\]
The last term misses every exponent prime to
three. At \(N=7\bmod24\), count the coefficient
of \(A(z^4)A(z^3)\) by the two generators per
ideal in residue one modulo two. They have
the form \(a+b\sqrt{-3}\) with \(a,b\) of
opposite parity. Reduction of \(a^2+3b^2=N\)
modulo eight forces \(a=2u\) with \(u\) odd and
\(b\) odd. Neither coordinate is zero. Dividing
the number of such generators by four for their
signs gives exactly half the number of ideals.
Since \(N\) is nonsquare and \(N=1\bmod3\),
the two characters at complementary divisors
are equal and nonzero. Thus
\[
 \begin{aligned}
    [z^N]A(z)A(z^6)
      &=[z^N]A(z^4)A(z^3)\\
      &=\tfrac12\sum_{j\mid N}\chi_{-3}(j)
        =\tfrac12\tau(N)\pmod2 .
 \end{aligned}                                                    \tag{2}
\]
Both halves are taken over the integers before
reduction. At \(3\mid x\) we have \(N=2\bmod3\),
so both representation counts vanish directly.
The gap at three still uses one rank.

For the [original reflected bit](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
the [ideal divisor formula](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md)
instead gives
\[
       \sum_{h\mid\gcd(x,y)}\frac{\tau(N/h^2)}2\pmod2
                    \qquad(3\nmid x).
\]
The odd character at \(h\) in the integer formula
reduces to one. Each \(N/h^2\) is seven modulo 24.
Apply (2), then multiply the two representing
coordinates by \(h\). A given positive odd pair
\(u,v\) in
\[
                   x^2+u^2+6v^2=2y^2                              \tag{3}
\]
occurs once for each \(h\mid\gcd(x,u,v)\). Indeed
such an \(h\) is odd, and \(h^2\mid2y^2\) implies
\(h\mid y\). This multiplicity is odd exactly
when \(\gcd(x,u,v)\) is a square. The same reasoning
works for \(4u^2+3v^2\) in place of \(u^2+6v^2\).
At \(x=25,\ y=50\) the counts for (3) are five
unrestricted, three with square content, and two
primitive. The difference between the two bits
is allowed only in the composite charge below.

## The ordinary false-mark charge

Use the exact [wheel population](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
with \(K=166490646,\ d=111490646,\ D=2^d,\ q=2^{14}\),
\(B=2,\ T'=M2^{K-47693},\ X={T'}^2\).
The number of uniformly sampled grids is
\(\delta X/(4DqB)\). The wheel \(M\) contains
the split primes through 65,536 and the inert
ones from five through 1,024, with splitting
in \(\mathbb Z[\sqrt2]\). The selector at three
and the real window \(X/8\le N<X,\ |x|<y\)
are unchanged.

Every selected prime has ordinary bit one.
For a composite with that bit, (2) implies
exactly one odd exponent in the rational
factorization, so \(N=P n^2\) with \(P\) prime,
\(n>1,\ (Pn,6M)=1\). Since \(P=7\bmod24\),
it splits in the real quadratic ring. Write
\(a_j\) for the number of integral ideals of
norm \(j\) there. At fixed \(P,n\) the number
of centered signed occurrences is at most
\[
                          a_{Pn^2}/2\le a_{n^2}.                   \tag{4}
\]
Indeed conjugation pairs the ideals without
fixed points because the total valuation above
\(P\) is odd. Each pair gives at most one signed
centered point by the same fundamental domain
and sign convention as for primes. The local
number at \(P\) changes from \(2e+1\) to
\(2e+2\) with \(e=v_P(n)\), so (4) includes
\(P\mid n\) and every common-content case.

For \(1<n\le L=2^{160}\) use the same reduced
class \(P=c_0n^{-2}\bmod6D\) on
\([X/(8n^2),X/n^2)\) as in the wheel count.
The logarithm at the lower endpoint exceeds
\((2K-325)\log 2\). Counting all cofactors with
(4) gives the upper
\[
 \begin{aligned}
   f_{\rm ord}&=\frac{7qB}{4\delta(2K-325)\log2} C+2^{-96},\\
   1+C&=\prod_{\substack{p>65536\\p\ {\rm split}}}
           \frac{1+p^{-2}}{(1-p^{-2})^2}
          \prod_{\substack{p>1024\\p\ {\rm inert}}}
           (1-p^{-2})^{-1}.
 \end{aligned}                                                    \tag{5}
\]
Here the split local coefficient of \(p^{-2j}\)
is \(2j+1\), and the inert one is one. In
particular the inert tail begins at \(p^{-2}\).
For the finite error use
\(a_{n^2}\le\tau(n^2)\le d_3(n)\), by
\(2j+1\le(j+1)(j+2)/2\) at each prime power.
The two GRH endpoint errors with multiplicity
cost at most \(2L^3\sqrt X\log X\) before division
by the population, giving less than \(2^{-256}\)
afterwards. For large \(n\) count at most
\(X/(6Dn^2)+1\) integers. The bound
\(\sum_{n\le t}d_3(n)\le t(1+\log t)^2\)
follows by summing over the first two factors.
Partial summation gives
\[
  \sum_{n>L}\frac{d_3(n)}{n^2}
   \le\frac{2((\log L)^2+4\log L+5)}{L}<2^{-145}.
\]
The large-cofactor and endpoint errors are
therefore at most
\[
 \frac{4qB}{\delta}
     \left(\frac{2^{-145}}6+
            \frac D{T'}(1+\log T')^2\right)+2^{-256}<2^{-96},
\]
using \(\delta>2^{-8}\) and \(D/T'<2^{-54999999}\).

For a split prime the logarithm of the local
factor is at most \(3/(p^2-1)\). For an inert
one use \(1/(p^2-1)\). Round the latter upward
in units of \(2^{-80}\) at all 3,188 inert
primes between 1,024 and 65,536. For larger
primes put \(U=65536\). Per block of 840
integers there are 96 possible split classes
and 96 inert ones after removing multiples
of 3, 5 and 7. This gives
\[
  \begin{aligned}
  \log(1+C)&\le
     \sum_{\substack{1024<p\le U\\p\ {\rm inert}}}
        \frac{\lceil2^{80}/(p^2-1)\rceil}{2^{80}}
          +384\left(U^{-2}+\frac1{840U}\right)=c_*,\\
  C&\le c_* /(1-c_*)<.00006745555,\\
  f_{\rm ord}&<9.176018\cdot10^{-8}.
  \end{aligned}
\]
The block estimate uses \((p^2-1)^{-1}\le(p-1)^{-2}\)
and a decreasing integral after the first term.

## One weighted coefficient

Set \(\Phi(t)=\sum_{m\ge0}t^{m(m+1)/2}\), so
\(A(z)=z\Phi(z^8)\). Use either common product
\[
          P(t)=\Phi(t)\Phi(t^6)
              \quad\text{or}\quad
          P(t)=\Phi(t^4)\Phi(t^3).
\]
In the [step-one order](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
use \(a\) of order \(2^{24}+1\) in the 48-bit
binary field. For a run of length \(h\), with
first rank \(l\), fixed height \(y\), initial
signed coordinate \(x_*\) and stride \(R'=T'/q\),
put
\[
 \begin{aligned}
    D_*&=X/8-1,\qquad \eta={R'}^2/8,\qquad
    \rho=x_* R'/4,\\
    e_*&=(X-1-2y^2+x_*^2)/8,\\
    S(t)&=\sum_{\rm runs} a^l t^{e_*}
                  \sum_{j=0}^{h-1} a^j t^{\rho j+\eta j^2}.
 \end{aligned}
\]
The ordinary word is exactly
\[
                       \boxed{[t^{D_*}]P(t)S(t).}
\]
Indeed the shift at \(j\) is \(D_*-(N_j-7)/8\).
All shifts are nonnegative despite the possible
negative value of \(\rho\). The common two-part of
\(N_j+1\) gives \(2^{d-3}\mid (N_j-7)/8+1\).
One can also obtain the original reflected
word by using, for each tag, the shifts
\(D_*-(N_j/h_0^2-7)/8\) for every
\(h_0\mid\gcd(x_j,y)\). Formula (5) permits
using only \(h_0=1\) throughout.

The 681-grid input has at most 2,043 runs.
For the first shift and differences, charge
the long products and squares per run. Generate
the next shift by adding the current difference,
initially \(\rho+\eta\), then add \(2\eta\) to
the difference. The weight advances by one
field multiplication. The common square stride
thus yields a short description of the input.
An explicit scan still incurs up to \(2^{24}+1\)
long offset updates, in addition to the actual
coefficient work. Even the shorter unary factor
\(\Phi(t^6)\) has at least \(T'/8>2^{K-4}\)
terms up to the target, by \(0\le m<T'/8\).
Literal enumeration cannot meet the budget.

## Prices and controls

Use the same coupled wheel starts, prime marks,
ordered pair upper, rank capacity and ideal
acquisition event as in the 681-grid plan.
Changing only the composite debit preserves
the probability proof because every true prime
is still marked. Use the published rounded-down
step-one floors and subtract
\[
      n_{\rm draws}\,
         \frac{7qB}{4\delta(2K-325)\cdot.693147180}
           \left(\frac{c_*}{1-c_*}-.00000354\right).
\]
This charges the increment from the old
cofactor majorant, retaining the same \(2^{-96}\)
error. The replay computes \(\delta\) exactly
and rounds each resulting floor down.

| Draws | Conditional floor after all debits |
|---:|---:|
| 680 | .502747277 |
| 681 | .503026440 |
| 682 | .503243763 |

The 681-grid plan consumes 150,835,203,474
input bits. Use the existing 681 CRT and root
lifts, phase enclosures, real endpoints and
overflow test. Match the two recovered labels
by at most 16,777,217 field powers and attempt
one trace-four proof with independent replay.
Allow 86.06894–109.21294 modeled T4-days for
those two verification paths, two setup and
decoding hours and 75 reserve days. The remaining
15,612,801–17,612,443 T4 seconds must include
the inputs, shift generation, full coefficient,
all data movement, checks and retries. The .002
joint read-error allowance now applies to this
new scalar evaluation. There is no demonstrated
production time for it.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.py)
used all 384 then 576 starts, with 2,234 then
3,339 real slots, including 746 then 1,113 holes
at three. The square-content comparison, the
ordinary divisor comparison on the selected
slots, both triangular products and all 960
field words agreed. All 524 then 961 prime
slots were marked. Ordinary parity changed 54
then 108 reflected bits. Restricting to primitive
triples changed one then three. The 112 then
137 ordinary composite marks had 52 then 111
distinct norms, all satisfying (4). Dropping
the quadratic shift changed 325 then 511
words. The scaled example gave the predicted
five, three and two. This uses independent
coefficient descriptions in one local script,
with the existing wheel floors as price inputs.
Independent production validation remains open.
One run used **.19 M4 CPU seconds**, .20 wall,
peak RSS 24,641,536 bytes.
