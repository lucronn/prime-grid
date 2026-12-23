# Ranking with an arbitrary modular quadratic coefficient

## Protocol · 2026-12-19

Use the [guard-class selection law](prime_norm_rank_lattice.md)
with \(2^H\le n<2^{H+1}\), \(H=114094290\).
At each superlevel allow at most \(2^{1000000}\) disjoint
pieces and probabilities at most \(2^{7000000}/n\)
per label. Keep the same proof prices. Permit cyclic
interval tests on the fractional parts of
\(\alpha_i x^2+\beta_i x+\gamma_i\). All pieces may
choose their own coefficients, with no bit limit on
a single \(\alpha\). Also test many leading coefficients
equal modulo one to \(m_i\alpha\) for integers
\(|m_i|\le 2^{250000}\). Endpoints may vary. Charge
the quotient dimensions as in the
[interior-word experiment](prime_norm_high_square.md).

Two approaches compete with a dyadic stride.

1. Use a triangular Fourier weight on a rational
   approximation and complete the quadratic sums.
   Check whether a recurrence of order \(\delta^{-3}\)
   permits a nonempty block large enough to cover all
   geometric and concentration costs.
2. Use a finite trigonometric polynomial nonpositive
   beyond distance \(\delta=1/D\) from an integer.
   Try a sine vector of length \(D-1\) squared in
   Fourier space and multiplied by a shifted cosine.
   If every stride misses the target, bound the
   sum of squared quadratic sums from below. Difference
   once and count every repeated frequency by a divisor
   bound. Apply the rational approximation to twice
   the coefficient and check both denominator ranges.

The primary test is whether a stride through
\(U=2^{H-s}\) must exist with
\(\|\alpha u^2\|\le2^{-(2s+8094290+250000)}\)
at \(s=18000000\), allowing 11,000 lifted dimensions.
Require a proof using explicit constants, a correct
charge for all progression starts and all prime
divisors in the final steps, and a resulting upper
below .125 even with perfect execution and free
selection. A stride in this proof is an existence
witness. A constructive speedup needs a separate
algorithm and measured costs.

### Arithmetic controls before replay

* Enumerate first hitting strides for every rational
  \(a/q,\ 0\le a<q\le256\), and distances
  \(1/D\) at \(D=4,8,16,32,64\). Compare with
  strides restricted to powers of two through the same
  cutoff. Check examples where the dyadic test misses,
  including a fixed rational for which it fails at
  every scale. Include negative centered remainders.
* For \(D=4,8,16,32,64\) check the sine polynomial
  coefficients and signs, including the two boundary
  indices. Test all incomplete sums on the fixed
  rationals \(1/3,2/7,5/17,13/61,47/127,127/257\)
  at lengths 1, 2, 3, 5, 11, 23 and 47. Compare
  direct, weighted and differenced expressions to
  \(10^{-8}\) relative to a unit floor. Check the
  projection onto products of two indices and require
  failure on ignoring multiplicity. Include the
  forced large-sum test when all nonzero strides miss.
* Check rational grid spacing and block sums in
  the minor range. Use reduced approximants to twice
  the coefficient, including an exact multiple,
  the change of denominator branch and incomplete
  blocks. Check the divisor bound locally for exponents
  up to 255 and the physical calculation by integer
  inequalities, without constructing \(D\) or \(U\).
* On original toy labels \(31+24^2 x,\ 0\le x<4097\),
  test the rotation and both endpoint floors after
  subtracting the same integer quadratic. Use common
  multipliers −3, 1 and 2, both signs of the residual,
  all progression starts and the final short blocks.
  Compare the joint count and prime mass with FLINT.
  Verify a failed control dropping the reduced curvature
  entirely. Give no discovery credit for toy label rates.

## A stride for every real coefficient

Write \(e(t)=\exp(2\pi i t)\) and let \(\|t\|\)
denote distance to the nearest integer. Fix
\[
 \begin{aligned}
 s&=18000000,& U&=2^{H-s}=2^{96094290},\\
 D&=2^{2s+8094290+250000}=2^{44344290},&
 R&=UD=2^{140438580}.
 \end{aligned}
\]
For every real \(\alpha\) there exists an integer
\(1\le u\le U\) with \(\|\alpha u^2\|\le 1/D\).
The following proof uses only finite sums and an
elementary estimate for the divisor count.

### A lower bound if every stride misses

Take \(v_j=\sin(\pi j/D)\) for \(1\le j<D\)
and zero outside. The polynomial
\[
 F(t)=(\cos(2\pi t)-\cos(2\pi/D))
                      \left|\sum_j v_j e(jt)\right|^2
\]
is nonpositive for \(\|t\|\ge 1/D\). Its Fourier
coefficients are
\[
 F_h=\sum_j v_j (Lv)_{j+h},\qquad
 (Lv)_k=\tfrac12(v_{k-1}+v_{k+1})-\cos(2\pi/D)v_k .
\]
Inside the support, \(Lv=\lambda v\), where
\[
 \lambda=\cos(\pi/D)-\cos(2\pi/D)
       =2\sin(3\pi/(2D))\sin(\pi/(2D))\ge6/D^2 .
\]
The last inequality follows from the chord bound
on \([0,\pi/2]\). At 0 and \(D\) the value of
\(Lv\) is \(\sin(\pi/D)/2\), and all other terms
outside vanish. Thus \(F_0=\lambda D/2\ge3/D\).
For \(h>0\), Cauchy bounds the interior contribution
by \(F_0\). At most one boundary term contributes,
by at most \(\pi/(2D)<F_0\). In particular
\(0\le F_h=F_{-h}\le2F_0\) and \(F_h=0\) for
\(|h|\ge D\).

Set \(S_h=\sum_{j=1}^{U}e(\alpha h j^2)\).
If every stride misses then
\[
  0\ge\sum_{j=1}^U F(\alpha j^2)
       =UF_0+2\sum_{h=1}^{D-1}F_h\Re S_h .
\]
Consequently \(\sum_{h=1}^{D-1}|S_h|\ge U/4\) and
\[
                  \sum_{h=1}^{D-1}|S_h|^2
                          \ge U^2/(16D).                    \tag{1}
\]

### A conflicting upper bound

Choose a reduced approximation \(b/q\) to \(2\alpha\)
with \(1\le q\le R\) and \(|2\alpha-b/q|\le1/(qR)\)
by Dirichlet approximation. If \(2q\le U\), the
stride \(u=2q\) works since
\(|\alpha(2q)^2-2bq|\le2q/R\le1/D\).
Hence suppose \(q>U/2\).

Difference the square sum at positive offsets
\(1\le j<U\). Each inner sum is geometric and has
absolute value at most
\[
     W(hj),\qquad W(m)=\min(U,1/(2\|2\alpha m\|)),
\]
using \(U\) at an integer. The number of ways to
write \(m=hj\) here is bounded by the divisor count
\(\tau(m)\). With \(T=\max_{m\le R}\tau(m)\),
\[
           \sum_{h=1}^{D-1}|S_h|^2
                \le DU+2T\sum_{m=1}^R W(m).               \tag{2}
\]
Every consecutive block of at most \(q\) indices
falls within \(1/q\) of distinct points of a
possibly shifted \(q\)-grid on the circle. Indeed
the approximation errors for all \(m\le R\)
are at most \(1/q\). At distance at most \(z\)
from zero there can be no more than \(2qz+3\)
points, by widening the interval at each end by
\(1/q\). Thus the \(j\)-th smallest distance is
at least \((j-3)/(2q)\). The block contributes
at most \(3U+q(1+\log q)\), including a partial
block. There are at most \(2R/q\) blocks and
\(U/q<2\). Hence (2) is bounded by
\[
                      DU[1+4T(7+\log R)].                 \tag{3}
\]

For a prime power \(p^a\) dividing \(m\) exactly,
bound \(a+1\) by \(p^{a/21}\) when \(p\ge2^{21}\),
using \(a+1\le2^a\). For \(2^{11}\le p<2^{21}\)
use \(a+1\le2\cdot2^{a/2}\le2p^{a/21}\).
The first inequality follows by checking \(a=0,1,2\)
then increasing \(a\) by two. For smaller primes
use \(a+1\le21(\lfloor a/21\rfloor+1)
\le21\cdot2^{\lfloor a/21\rfloor}\le21p^{a/21}\).
There are at most \(4+48\lceil2^{21}/210\rceil
=479380\) primes below \(2^{21}\), by the 48
units modulo 210. Charging even the smaller primes
this factor of two and a further five bits each gives
\[
            \log_2 T\le
            \lceil140438580/21\rceil+479380+5\cdot2^{11}
                     =7177172 .
\]
Since \(16[1+4(7+140438580)]<2^{34}\), (1) and
(3) would require \(U<2^{34}D^2 T\). The exponent
of \(U\) exceeds the upper exponent on the right
by **228,504 bits**. This proves the stride claim.

## Independent check using a triangular weight

A second argument from the prime-researcher review
uses a longer stride budget \(U_0=256D^3\) for
any integer \(D\ge4\). Approximate \(\alpha\)
by reduced \(a/q\) to within \(1/(qM)\) at
\(M=2U_0D,\ q\le M\). If \(q\le U_0\), take
\(u=q\). Otherwise replacing \(\alpha u^2\)
by \(au^2/q\) for \(u\le U_0\) costs at most
\(1/(2D)\) in phase.

Take \(\rho=1/(2D)\). The periodic tent
\((1-\|t\|/\rho)_+\) has coefficients \(w_0=\rho\)
and \(w_h=\rho(\sin(\pi h\rho)/(\pi h\rho))^2\)
for nonzero \(h\), with total sum one. Splitting at
\(N=1/\rho\) yields
\[
 \sum_{h\ne0}w_h\sqrt{|h|}
 \le2\rho\sqrt{N\sum_{h=1}^N h}
         +\frac{2}{\pi^2\rho}\int_N^\infty x^{-3/2}dx
 \le\frac{\sqrt{2(1+\rho)}+4/\pi^2}{\sqrt\rho}
 <\frac{2}{\sqrt\rho}.
\]
Average the tent on \(a(x-y)^2/q\) over
\(0\le x,y<U_0\). For frequency \(h\ne0\) put
\(g=(|h|,q)\) and \(Q=q/g\). The normalized Fourier
coefficients of \(z\mapsto e(ahz^2/q)\) modulo
\(Q\) have magnitude at most \(\sqrt{2/Q}\).
Squaring the complete sum and differencing leaves
at most two offsets with \(2z=0\bmod Q\), each
contributing at most \(Q\). In the expansion of
the average the remaining weights are squared
normalized geometric sums. Their sum over the
\(Q\) frequencies is \(Q/U_0^2\) times the count
of pairs \(x\equiv y\bmod Q\), at most \(1+Q/U_0\).
The magnitude of the frequency average is therefore
at most \(\sqrt{2g/q}+\sqrt{2q/g}/U_0\).
Using \(U_0<q\le2U_0D\), the total error from
all nonzero frequencies is at most
\[
 \sqrt{2/U_0}\,2/\sqrt\rho + 2\sqrt{D/U_0}
                 =6\sqrt{D/U_0}=3/(8D).
\]
The average is at least \(1/(8D)>1/U_0\).
The diagonal contributes only \(1/U_0\), leaving
a nonzero difference \(u=|x-y|\) with
\(\|au^2/q\|<\rho\). The earlier phase error proves
the claim for \(\alpha\).

At \(s=12600000\) and \(D=2^{2s+8094290+250000}\)
this gives \(U_0=2^{100632878}\). The block and
stride exponents fit within \(H\) by 861,412 bits.
The calculation below then works for 5,000 lifted
dimensions with a lattice margin of 259,985 bits.

## Applying the stride to a selection law

Return to \(s=18000000,\ r=11000,\ B=2^s\) and
\(\eta=2^{-8094290}\). In each piece at a fixed
weight threshold, choose the proven stride \(u\).
Partition the free indices by residue modulo \(u\)
and then into runs of at most \(B\) consecutive
positions in that progression. This takes at most
\(n/B+u\le2n/B\) runs even with all short tails.
In a run write \(x=x_0+ut\) and
\(\alpha u^2=k+\delta\), \(k\) integral and
\(|\delta|\le1/D\).

For a cyclic interval starting at \(b_i\) of width
\(0\le w_i\le1\) the indicator is
\[
  \lfloor f_i(x)-b_i\rfloor-\lfloor f_i(x)-b_i-w_i\rfloor,
  \qquad f_i(x)=\alpha_i x^2+\beta_i x+\gamma_i .
\]
With \(\alpha_i=m_i\alpha+j_i\), \(j_i\) integral,
subtract \((m_i k+j_i u^2)t^2\) inside both floors.
Their difference is unchanged. The residual quadratic
has magnitude at most \(2^{250000}B^2/D=\eta\).
The two floor coordinates are auxiliary for this
difference. Access to their separate unreduced values
would require another argument. Require the other
conditions in a piece to be convex in the lifted
coordinates and the lift to be unique, counting the
index and all endpoint quotients in \(r\).

Apply the [convex strip proof](prime_norm_high_square.md)
to each residual floor. In a two-dimensional strip
hull, at most \(4\eta B+2\) positions per floor can
be ambiguous. In a collinear strip, at most two cuts
resolve all positions, including ties. Merging the
cuts gives at most \(2r+1\) subintervals per run.
At every superlevel there are at most \(2^{1000000}\)
pieces. Integrating up to the maximum point mass
\(2^{7000000}/n\) bounds the loss from ambiguous
positions by
\[
        2^{8000000}r\cdot2(4\eta+2/B)<2^{-94272}.
\]
For \(L=2^{800},\ \epsilon=2^{-12}\) the absolute
loss from the [lattice decomposition](prime_norm_rank_lattice.md)
is bounded by
\[
 2^{8000000}\frac{2(2r+1)}{B}(9Lr^4/\epsilon)^r
          \le 2^{8000000+1+15-18000000+872r}
          =2^{-407984}.
\]
The projected step in the original free index
is a positive integer less than \(n<2^{114094291}\)
after orientation. This includes the stride \(u\).
The prior bound of 34.5 on the full label step
divided by its totient already charges **all**
prime divisors of this projected step. With the
same long-line bound and relative loss, each
conditional draw obeys
\[
 \Pr(\mathrm{prime})\le69/(800\log2)+2^{-12}
                         +2\cdot2^{-24}<.124677.
\]
This holds even if the coefficients vary by piece,
weight threshold and prior history. It covers a
single arbitrary leading coefficient or many of
the stated bounded multiples of one common coefficient
within each piece.

At the [full-primary prices](prime_norm_rank_lattice.md),
five or four attempts and one independent replay fit
in the annual budget. Even rounding the cap up to .125
and granting free selection and perfect execution
gives ceilings of **48.7092% or 41.3819%**.
The existence argument supplies no measured speedup
or efficient physical search for the stride.

## Reduced checks

The [replay](prime_norm_recurrence.py) checked 164,480
rational and threshold pairs. The dyadic search through
the denominator missed 69,208. Where it succeeded,
an unrestricted stride was strictly earlier 27,216
times. A negative centered remainder occurred 65,436
times. At \(\alpha=1/3\) every dyadic square is
\(1\bmod3\), so no dyadic stride works for any
tested \(D\). Stride three works exactly.

| \(D\) | Largest first stride | One input attaining it |
| ---: | ---: | ---: |
| 4 | 6 | 151/256 |
| 8 | 26 | 145/252 |
| 16 | 145 | 134/145 |
| 32 | 146 | 141/146 |
| 64 | 255 | 244/255 |

The 210 Fourier cases covered 4,998 frequencies and
96 no-hit sums. There were 41 direct returns and 169
long denominators, including 116 exact approximations.
The grid check covered 1,788 blocks, 149 partial.
Dropping multiplicities shrank the geometric-sum
allowance in 150 cases. At zero phase and \(D=U=64\)
the resulting bound is false. The direct weighted
sum used the stated \(10^{-8}\) tolerance relative
to a unit floor. The first FFT and difference
checks used the sum of absolute and relative
tolerances. A stricter replay with the specified
\(10^{-8}\max(1,|x|)\) bound reproduced every count.

The two signs of the leading coefficient gave
2,052 runs, 14 short. All 24,582 interval checks
agreed with the reduced two-floor formula. Dropping
the residual curvature entirely gave 166 errors.
The two panels on the same 4,097 labels selected
4,084 positions in aggregate, including 903 FLINT
prime occurrences. Each panel had 894 primes.
The panels verify exact membership and reuse the
same labels. These counts provide no estimate of
transfer to the physical population.

Use the [single-thread command](prime_norm_merge.md)
with SCRIPT set to prime_norm_recurrence.py.
The two runs used **1.38 M4 CPU seconds**, 1.47 summed
wall seconds and 51,888,128 bytes peak RSS.
