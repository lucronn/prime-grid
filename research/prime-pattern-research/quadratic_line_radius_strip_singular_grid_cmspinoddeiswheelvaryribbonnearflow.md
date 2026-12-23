# Unary theta series and real units for the near-square row

## Result · 2026-12-19

Let \(L=6k+3\), \(k\ge0\), and let \(r(k)\) count positive
\(x,y\) with \(x^2+3y^2=L^2-2\). The calculation below gives
an exact sum of unary theta series without a first known point.
Every fixed finite truncation misses all representations on
an infinite sequence of previously represented inputs. The
sequence can preserve a specified arithmetic progression, any
fixed finite sieve and the exact power of two in the count.

On **any** progression with a finite sieve the masked parity
word is either zero everywhere or nonautomatic in every integer
base. In the latter case its series over \(\mathbb F_2\) is
transcendental, as is every nonzero fixed linear combination of
its shifts. This precludes a uniform rational diagonal formula
with integral coefficients and unit denominator at the origin,
even allowing a fixed division by a power of two for signs.
The argument concerns an infinite input sequence. It gives no
time lower bound for a finite interval or for general algorithms.

## One theta term per root

Put \(A=L^2-2\equiv7\bmod24\). Necessarily \(y\) is odd
and \(x=2\bmod4\) by reduction modulo eight. Among
\(L-x,L+x\) let \(u\) be the unique member equal to one
modulo three and \(v\) the other. Their product is
\(D_y=3y^2+2\equiv2\bmod3\). Conversely for any positive
odd \(y\) and any \(u\mid D_y\) with \(u=1\bmod6\), take
\[
         v=D_y/u,\qquad L=(u+v)/2,\qquad x=|u-v|/2 .
\]
The two divisors have the same residue modulo four and
opposite residues modulo three, giving \(L=3\bmod6\).
Equality of the divisors is impossible modulo three.
This is a bijection with the positive solutions.

For each \(u=1\bmod6\) take the odd roots \(0<s<2u\) of
\(3s^2+2=0\bmod u\), and write
\[
       b_{u,s}=\frac{u^2+3s^2+2-6u}{12u}.
\]
Putting \(y=s+2uj\) gives the exact series
\[
  \sum_{k\ge0}r(k)q^k
    =\sum_{u=1\bmod6}\ \sum_s\
                   \sum_{j\ge0}q^{u j^2+s j+b_{u,s}} .       \tag{1}
\]
All indices \(u\) are positive. Each \(b_{u,s}\) is a
nonnegative integer by the bijection. For \(u>1\) the roots
\(s,2u-s\) pair into one bilateral series with \(j\in\mathbb Z\)
using \(0<s<u\). For \(u=1\) the contribution is
\(\sum_{j\ge0}q^{j(j+1)}\). Each coefficient has finite support
since \(u<2L\). For \(u>1\), the number of roots is zero unless
every prime divisor splits for \(-6\), and otherwise is
\(2^{\omega(u)}\), by simple root lifting and CRT.

For a finite sum one can instead use **both** residue classes
\(u=1,5\bmod6\) and impose \(u<v\) to choose the smaller
factor. Then \(u<L\). For any collection of consecutive labels
or a weighted row, evaluate the weight at
\(k=uj^2+s j+b_{u,s}\) and retain exactly the desired labels
and this inequality. For the dyadic stride
\(k=k_*+2^{d-1}n\) the congruence in \(j\) has at most two
roots modulo \(2^{d-1}\), each lifted uniquely from modulo two,
since the derivative \(2uj+s\) is odd. For \(L\le X\) one has
\(j<\sqrt{X/(6u)}\) from \(3y^2<2uX\). Thus there are at most
\[
    2\sum_{\substack{u\le U\\(u,6)=1}}
        2^{\omega(u)}
        \left(1+\frac{\sqrt{X/(6u)}}{2^{d-1}}\right)          \tag{2}
\]
terms with smaller factor at most \(U\), even before applying
the sieve. If \(X<2^{2(d-1)}\), this is at most
\(4U(1+\log U)\) by \(2^{\omega(u)}\le\tau(u)\) and the
divisor sum bound. It counts terms, including composite labels
and collisions. The root lifting and generation of \(u,s\)
still cost work. Nothing here bounds the unknown contribution
from larger \(u\) by the retained one.

## The power of two in a count

For any odd \(A=7\bmod24\), write \(A=Dm^2\) with \(D\)
squarefree. In the Eisenstein integers the norm form
\(x^2+3y^2\) uses the suborder \(\mathbb Z[\sqrt{-3}]\).
For odd norm exactly two of the six unit associates lie
there, since reduction modulo two maps the six units onto
\(\mathbb F_4^\times\) with kernel of size two, and the
suborder reduces to \(\mathbb F_2\). There are no axis
solutions. Unique ideal factorization and class number one
therefore give zero if any prime \(p=2\bmod3\) has odd
valuation, and otherwise
\[
          r=\tfrac12\prod_{p=1\bmod3}(\nu_p(A)+1).
\]
Whenever \(r>0\), every \(p\mid D\) splits, and
\[
    \nu_2(r)=\omega(D)-1+
                 \sum_{p\mid D}\nu_2\big(\nu_p(m)+1\big).     \tag{3}
\]
In particular odd \(r\) means \(D\) is a single prime
\(p=7\bmod24\) and \(\nu_p(m)\) is even. A prime label
always has \(r=1\).

## Real units preserve the count valuation and defeat truncation

Fix any progression \(k=a+Bn\) with integers \(a\ge0,B>0\),
and mask terms failing a fixed finite sieve by zero. Here a
sieve is any condition periodic in \(L\) with period \(W\),
including trial division by a fixed list of primes. Let
\(R(n)\) be the resulting count. Assume a seed \(R(n_0)>0\).
Write \(L_0^2-2=Dm_0^2\) as above and put
\[
    \beta=L_0+m_0\sqrt D,\qquad
    \epsilon=\beta^2/2=L_0^2-1+L_0m_0\sqrt D .
\]
Here \(D>1\) by reduction modulo eight and \(\epsilon>1\)
is an integral unit of norm one. Choose \(T>0\) making
\(\epsilon^T=1\) modulo
\[
             6BW\prod_{p\mid D}p^{\nu_p(m_0)+1}
\]
in \(\mathbb Z[\sqrt D]\), possible in the finite unit group.
Then
\[
       L_j+m_j\sqrt D=\beta\epsilon^{Tj},\qquad j\ge0,        \tag{4}
\]
preserves the progression, sieve acceptance and every
\(\nu_p(m_0)\) for \(p\mid D\). All other primes in \(m_j\)
contribute even exponents to \(A_j=Dm_j^2\). Thus every
term has the same valuation (3). This proves existence,
without requiring a practical way to find \(T\) or the seed.

For any fixed positive factor \(u=L_j\pm x\) in a
representation, eliminating \(L_j\) gives
\[
       4Du^2m_j^2=(3y^2+u^2+2)^2-8u^2 .                     \tag{5}
\]
The quartic on the right has four simple roots since
\(3y^2=-(u\pm\sqrt2)^2\) gives distinct nonzero squares.
Its smooth completion has genus one. By Siegel's theorem
on integral points there are only finitely many such
\((y,m_j)\) for each \(D,u\). Consequently, along (4),
**both** factors of **every** representation eventually
exceed any fixed \(U\). No finite selection of the unary
series works on all inputs, even allowing both orientations.
The conclusion holds for the original parity whenever the
seed has odd count. Siegel's finiteness does not give a
cutoff at the production length.

## Unconditional positive support on the proposed dyadic row

For the proposed \(d=166094357\) take
\[
             L=1+2^{d-1}(5+6n),\qquad n\ge0.                 \tag{6}
\]
Here \(d\) is odd and \(L=3\bmod6\). The progression (6)
is precisely \(L=3\bmod6,\ L=1+2^{d-1}\bmod2^d\)
above its starting value. A short seed construction for
**positive support** uses
\[
      u=7,\quad y=5+28j,\quad L=9+60j+168j^2,\quad v=2L-7.
\]
Indeed \(uv=3y^2+2\). To meet (6), solve
\[
     15j+42j^2=(1+2^{d-1}-9)/4\bmod 2^{d-2}.
\]
The left side reduces to \(j\) modulo two and has odd
derivative, giving a unique lift. For every odd trial
prime \(q\le2^{45}\) except 79 impose \(j=0\bmod q\),
so \(L^2-2=79\bmod q\). At 79 take \(j=1\bmod79\)
giving \(L=237=0\bmod79\). Two never divides \(L^2-2\).
CRT gives infinitely many choices above the start. This
construction is existential and does not place a seed
inside the prize-size interval or force its count odd.

In contrast, a constant kernel \(D=7\) cannot work on
(6) even before the trial sieve. All solutions of
\(L^2-7m^2=2\) with \(L,m>0\) come from
\((3+\sqrt7)(8+3\sqrt7)^j\), \(j\ge0\). The ideal of norm
two is unique since two ramifies, and \(8+3\sqrt7\) is
the least totally positive unit above one, as is checked
by \(m=1,2,3\) in the unit equation. The real parts start
at 3 and 45 and satisfy \(L_{j+2}=16L_{j+1}-L_j\).
Hence \(L=3,5\bmod8\) throughout, while (6) gives
\(L=1\bmod8\). Such a kernel would also fail trial
division at seven.

More generally for each fixed squarefree \(D\) occurring
above, \(D=7\bmod24\) since \(m\) is prime to six.
The value of \(\nu_2(L^2-1)\) is **constant** among
solutions of \(L^2-Dm^2=2\). Indeed, in the maximal
order \(\mathbb Z[\sqrt D]\), the ideal of \(\beta\) is
the unique prime ideal over two. All totally positive
solutions differ by powers of a fundamental totally
positive unit \(\eta=t+z\sqrt D\). Write
\(\beta^2/2=\eta^b\). The exponent \(b\) must be odd,
since otherwise \(\sqrt2\in\mathbb Q(\sqrt D)\).
Thus the real parts \(L^2-1\) are \(T_{|b|}(t)\) for
odd indices of the Chebyshev polynomials of the first
kind. The recurrence \(T_{j+2}=2tT_{j+1}-T_j\) shows
that \(t\) is even, since \(T_{|b|}(t)\) is even.
For odd \(i\), \(T_i(t)/t\) has odd constant term
\((-1)^{(i-1)/2}i\), so the common valuation is
\(\nu_2(t)\). A kernel serving (6) must therefore
already have \(\nu_2(t)=d\). Moving farther along an
unsuitable orbit cannot raise that precision.

## No fixed digit automaton or algebraic parity series

First \(R\) has arbitrarily long blocks of zeros. For the
offsets \(i=0,\ldots,H-1\) choose distinct primes
\(q_i=17\bmod24\) prime to \(6BW\), using Dirichlet's
theorem. For each \(i\), impose
\(\nu_{q_i}((6(a+B(n+i))+3)^2-2)=1\) by a congruence
on \(n\bmod q_i^2\). Two is a square at \(q_i\), the
root is simple, and only one lift has valuation at least
two. CRT combines all these constraints. Each chosen
prime is inert for \(-3\), so each count is zero.

Now let \(h\) be any attained finite value of \(\nu_2(R)\).
The indicator of this value, as well as the support
indicator, equals one along (4) for a corresponding seed.
The resulting indices satisfy
\[
          n_j=C\lambda^j+O(1),\qquad
          C=\beta/(12B)>0,\quad\lambda=\epsilon^T>1 .
\]
For every integer \(b\ge2\), \(\log_b\lambda\) is
irrational. Otherwise \(\lambda^s=b^t\) for positive
integers \(s,t\), impossible on taking norms.

Suppose either indicator were computed by a finite
automaton on the base-\(b\) digits, most significant
first. Arbitrarily long gaps contain full cylinders
\([c b^s,(c+1)b^s)\), \(c\ge1\), with \(s\) unbounded.
Some state reached just after a prefix \(c\) must
reject every suffix of length \(s\) for unboundedly
many \(s\). Fix one prefix \(c\) reaching this state.
The sets of states reached after all length-\(s\)
suffixes evolve by a fixed map on a finite power set.
Consequently all sufficiently large \(s=s_0+mt\) in
some arithmetic progression give empty cylinders for
that fixed prefix. But the fractional parts of
\((\log_b C+j\log_b\lambda-s_0)/m\) are dense modulo
one. Infinitely many \(n_j\) lie strictly inside those
cylinders, by using a smaller open interval inside
\((\log_b c,\log_b(c+1))\) modulo \(m\). The \(O(1)\)
error in \(n_j\) does not affect this conclusion.
This contradiction proves nonautomaticity in every base.

If \(R\) is ever positive, put \(h_*=\min_{R(n)>0}
\nu_2(R(n))\). The series
\[
          F(t)=\sum_{n\ge0}(R(n)/2^{h_*}\bmod2)t^n
\]
is transcendental over \(\mathbb F_2(t)\) by Christol's
theorem. The argument applies to the original parity if
it is ever one. If it is always zero there are no prime
labels surviving the specified mask on this progression.
For the row (6) with trial division through \(2^{45}\),
the positive seed above ensures a finite \(h_*\)
unconditionally. It need not equal zero.

The same transcendence holds over any finite extension
of \(\mathbb F_2\). For distinct nonnegative shifts \(d_i\)
and coefficients \(c_i\) in that extension, not all zero,
the series of the sliding sums of the bits is
\[
              \left(\sum_i c_i t^{-d_i}\right)F(t)
                           +\text{a Laurent polynomial}.
\]
It is transcendental since the multiplier is nonzero.
This covers every fixed finite sliding word, including
long words with field weights. A single sum at one
specified start and arbitrary nonoverlapping samplings
require separate arguments. In particular no fixed linear
recurrence over a finite field generates this entire
sliding sequence.

## Fixed signed normalizations and rational diagonals

The obstruction to an exact count persists when a proposed
formula first returns a fixed multiple of the count.
Suppose a rational power series \(P/Q\) in a fixed finite
number of variables has integer coefficients in \(P,Q\)
and \(Q(0)\) odd. Modulo \(2^h\), \(h\ge1\), put
\(E=Q^{2^{h-1}}\). Then
\[
   E(\mathbf z)^2=E(\mathbf z^2)\pmod{2^h},
\]
by starting with \(Q(\mathbf z)^2=Q(\mathbf z^2)\bmod2\)
and squaring \(h-1\) times. Write the series as \(P'/E\).
Each binary section extracting multi-indices
\(2\mathbf n+\mathbf b\) sends \(P'/E\) to
\(\Lambda_{\mathbf b}(P'E)/E\), where \(\Lambda\) is
the same coefficient section on polynomials. Every
numerator degree in each variable stays bounded by the
larger of its initial degree and the corresponding degree
of \(E\). There are finitely many such numerators modulo
\(2^h\), so the diagonal is binary automatic. Fixed
nonnegative affine indices in place of the diagonal only
require finite carries in each coordinate.

For an output \(cR(n)\) with fixed nonzero integer \(c\)
take \(h=h_*+\nu_2(c)+1\). Its top bit modulo \(2^h\)
would give the forbidden series \(F\). The same reasoning
applies to fixed nonzero integer sliding sums after
dividing out the common power of two from the weights.
Thus using all sign choices before an exact division
cannot give such a diagonal formula.

These are paper results. They provide neither a finite-row
speed measurement nor evidence that prime density or
proof cost has improved. A concrete finite test can compare
(1) with complete norm counts, then inspect the signed
weight sum after truncating by the smaller factor in (2).
Any claimed fast evaluation still needs the omitted tail,
including its cancellations on composite labels.
