# A full accepted rectangle for the first long grid query

## Protocol · 2026-12-19

Fix the [grid](quadratic_line_radius_strip_singular_cube_grid.md)
length \(n=2^{22}\), \(R=2^k,\ 0\le k\le24\), and
\(0\le a<R\). Let both long inputs vary. Require
\(\gcd(C+mu,S)=1\) on every cell. Predict an identity
minor larger than \(2^{202}\) across the joint input
cut at bit 83,048,500, with genuine first primes on
the diagonal. Test the fully wheel-projected degrees
at the same cut, including their carries.

* Give slot \(j>0\) a distinct prime \(p_j\) in
  \((2^{25},2^{28})\) outside seven modulo 24,
  coprime to \(a+jR\). Impose all these divisibilities
  on **every** cell. Test whether a single nonzero
  integer vector in the resulting two-dimensional
  lattice allows \(2^{24000000}\) scalar shifts on both
  sides. Use 512 additional orientation primes,
  squared. Check the genuine prime count under Dirichlet
  GRH before splitting the two inputs.
* Guard the original divisibilities against common
  factors and repeated prime powers by independent
  residue colors. Bound the second moment of the
  acceptable lift fraction using coincidences through
  800,000 primes. For remaining common factors use
  the invariant determinant, a small-prime threshold
  of \(2^{20000000}\), at most 128 additional colors
  and a greedy choice at larger primes.
* At miniature heights 47, 49 then fresh 51, 53 take
  \(m=3D,\ D=2^d,\ X=2^{82}m\), both input lengths
  \(2^{80}\) and cut 40. Take four slots with
  \((R,a)=(1,0),(2,1)\), the primes 5, 11, 13
  on the last three, and two additional squared
  primes starting from 17. Check a four-orientation
  accepted identity for each case by proved small
  primality, valuation and square checks. Verify every
  crossing, all residue separations, the determinant,
  and both input and projected cuts. Permit eight
  centers and 8,192 trial lift pairs per orientation.
  Exhaust a two-color second moment at five and a
  two-prime coincidence calculation. Reject on an
  identity failure. Use tiny integers and one local
  low-priority thread.

## One fixed long prefix, every crossed input accepted

Assume Dirichlet GRH. For each prescribed \(R,a\)
above, at the full \(n=4,194,304\) there is an
identity submatrix of order greater than **\(2^{202}\)**
at the joint 83,048,500-bit cut of the translation
and stride inputs. At that cut of the two degrees
after the full wheel projection, the order exceeds
**\(2^{200}\)**. All cells pass the common gcd screen.
Every diagonal has a genuine first prime and no
additional mark. Every off-diagonal label is
composite and unmarked. Thus the same minor works
for prime parity, binary Euler parity and any
intermediate removal of marked composites.

Both long inputs vary. Unlike the
[fixed-stride construction](quadratic_line_radius_strip_singular_cube_accepted.md),
we force all positions **after the first** to be
composite even on the diagonal. Each such slot uses
one external prime for the entire rectangle. Only
the first slot needs to switch with the codeword.
The rectangle may be exceptionally rare under the
original sampling law. These ranks concern exact
low/high separated representations.

### Setup and prime stock

Use the [grid definitions](quadratic_line_radius_strip_singular_cube_grid.md)
with \(X=2^{332192807}\), \(D=2^{117510945}\),
\(m=3DP_{25}\), \(P_{25}\) the product of primes
from five through \(Y=2^{25}\), and \(U=332192854\).
The integer \(C\) is the first above \(X\) equal
to \(-1\bmod D,\ 1\bmod m/D\). The stride starts
at the first multiple \(T\) of \(m\) above \(2X\).
Write
\[
 \begin{gathered}
 0\le u<J=2^{166098000},\qquad 0\le b<B=2^{166097000},\\
 A=C+mu,\quad S=T+mb,\qquad i_j=a+jR,\quad
 N_j=A+i_j S,\quad 0\le j<n .
 \end{gathered}
\]
All \(N_j\) lie between \(X\) and \(2^U<D^3/4\),
are seven modulo 24 and pass the same wheel. The
[Euler marker](quadratic_line_radius_strip_singular_riesel_window.md)
\(f(N)=\tau(N)/2\bmod2\) marks every prime. At a
prime of valuation one it can only mark \(p w^2\).
Since all units modulo 24 square to one, this is
impossible at \(p\ne7\bmod24\). The answer is
\[
 \bigoplus_{j=0}^{n-1}f(N_j)
   =[z^{(N_{n-1}-7)/24}]\frac{E(z)^7}{1+z^{RS/24}},
 \qquad E(z)=\prod_{i\ge1}(1+z^i)
\]
in characteristic two, using \(N_0<RS\).

For \(1\le j<n\) choose distinct primes \(p_j\) as
in the protocol. Write \(P=\prod_{j=1}^{n-1}p_j\).
For \(l=25,h=28\) or \(l=80,h=82\), the number of
primes in \((2^l,2^h)\) outside seven modulo 24 exceeds
\[
 \frac{2^h}{.694h}-\frac{1.25506\cdot2^l}{.693l}
 -\frac{2(2^h-2^l)}{8\cdot .693(h-6)}
\]
by the [Rosser–Schoenfeld estimates](https://doi.org/10.1215/ijm/1255631807)
and [interval Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708).
The first range supplies over 7,531,819 primes.
Each \(i_j<2^{46}<Y^2\) rules out at most one.
Thus
\[
     P<2^{117440484},\qquad
     p_j\nmid i_j,\quad p_j\nmid jR .
\]

### A common direction with short coordinates

Use the set \(\mathcal D\) of input pairs with
\(p_j\mid N_j\) for every \(j>0\).
Fixing either coordinate specifies one CRT class
of the other modulo \(P\), since \(p_j\nmid m i_j\).
Choose the base point uniformly on \(\mathcal D\).
Its size is between \(B(J/P-1)\) and \(B(J/P+1)\).
Each coordinate separately has point masses within
relative \(2^{-200}\) of uniform, by the corresponding
one-class count in the other variable.

There is a nonzero vector \(v=(x,y)\) such that
\[
  x+i_j y=0\bmod p_j\quad(j>0),\qquad
  \max(|x|,|y|)\le\lfloor\sqrt P\rfloor<2^{58720242}.
\]
Indeed the square of integer pairs from zero through
\(\lfloor\sqrt P\rfloor\) contains more than \(P\)
points. Two have the same vector of linear residues.
Take a shortest nonzero solution in maximum norm.
No prime outside \(P\) divides both coordinates,
since it could be divided out. Moreover \(z=x+a y\ne0\).
Otherwise \(P\mid y\) by \(p_j\nmid jR\), forcing
both coordinates to vanish.

Put \(K=2^{83048500}\) and \(H=2^{24000000}\).
Vary the two inputs by
\[
      (u,b)\longmapsto (u,b)+v(t+K w),\qquad
                   0\le t,w<H .
\]
The low choice \(t\) and high choice \(w\) preserve
all the fixed divisibilities separately. Require
the low additions to stay within \([0,K)\) and the
high additions within the legal high intervals.
Each component of either addition has magnitude
below \(M_0=2^{82720242}\), with 328,258 bits of
slack on the shorter side. Call a final point
interior if all four parts are at least \(M_0\)
from the ends. From the marginal bound the omitted
fraction is below \(2^{-200}\). For any interior
final point and any \(t,w\), subtracting the shift
gives a legal base point with the required low
and high parts.

## Many good diagonals before coloring

The determinant
\[
   \Delta=yA-xS=yN_0-zS
\]
is constant throughout a shifted rectangle. Every
common prime divisor of \(A,S\) divides \(\Delta\).
Call a final pair good if it is interior, \(N_0\)
is prime, \(p_j^2\nmid N_j\) for all \(j>0\), and
at most 128 primes in
\[
      Y<q\le Z=2^{20000000},\qquad q\nmid P
\]
divide \(\Delta\). On a prime diagonal \(\gcd(A,S)=1\),
since any common prime divides \(S/m<X\).
Also \(\Delta\ne0\), since otherwise \(N_0\mid zS\)
would imply \(N_0\mid z\) and \(0<|z|<X\).
The size bounds imply fewer than \(2^{29}\) distinct
prime divisors of \(\Delta\).

To count good pairs, take \(d=u+a b\) in \([aB,J)\).
Then \(N_0=C+aT+md\) is independent of the choice of
\(0\le b<B\). The [grid marginal estimate](quadratic_line_radius_strip_singular_cube_grid.md)
at \(b=0\) gives a prime fraction above \(2^{-23}\)
on the full interval \(0\le d<J\). Dropping the
initial \(aB\) values costs less than \(2^{-900}\).
In particular more than \(2^{-24}J\) values give
a prime. For each such \(d\), the remaining conditions
are
\[
               N_0+jR(T+mb)=0\bmod p_j,\quad j>0.
\]
Thus \(b\) occupies one class modulo \(P\) with
at least \(B/P-1\) terms. For fixed \(j\) the extra
square condition selects one further digit modulo
\(p_j\), costing at most \(1/p_j+1/(B/P-1)\).
The sum over slots is less than \(1/8+2^{-200}\).

For each of the additional primes \(q\le Z\) above,
if \(q\mid z\) then \(q\nmid yN_0\) and \(q\nmid\Delta\).
Otherwise \(q\mid\Delta\) specifies one further
class modulo \(q\) on the stride progression.
The expected count is below 15, since
\[
  \sum_{Y<q\le Z}\frac1q
  \le\log\left(\frac{20000000(1+\delta)}{25(1-\delta)}\right)
  <14,\qquad
  \delta=\frac1{2(25\cdot .693)^2},
  \qquad Z/(B/P-1)<2^{-200}
\]
by the [Mertens product bounds](https://doi.org/10.1215/ijm/1255631807).
The probability of more than 128 is at most
\(15/129\). These counts give a good fraction in
\(\mathcal D\) of at least
\[
        2^{-24}(1-1/8-15/129)-2^{-100}>2^{-25}.
\]
In particular the prime-count argument is on the
whole constrained input population, before choosing
any low or high residue bands.

## Switching only the first slot

Take 512 distinct primes \(q\) in the second stock
above with \(q\nmid z\). The count bound easily
exceeds the bit length of \(z\) plus 512. Write
\(Q=\prod q^2<2^{83968}\). For each \(q\), draw
two independent uniform residues modulo \(q^2\).
For an orientation \(\omega\in\{0,1\}^{512}\)
assign them, in the order specified by its bit, to
\[
                mz t,\qquad q-N_0-mzK w \pmod{q^2},
\]
with \(N_0\) at the base point. Draw \(t,w\)
independently within the resulting two CRT classes
in \([0,H)\). Every assignment is soluble. A cross
between differing orientations has the first label
equal to \(q\bmod q^2\) at each differing bit.
Hence that label is composite and unmarked.

For any fixed orientation and base, averaging the
random residues gives each pair of shifts probability
at least \((1+Q/H)^{-2}/H^2\) by the upper bound
on the size of a class. For every good final point
each possible shift has a legal preimage in
\(\mathcal D\). Therefore the expected fraction of
good lifts in an orientation exceeds \(2^{-25}\),
using the slack in the previous display. Illegal
shifts count as failures.

## Simultaneous protection on all noninitial slots

At each \(p_j\) require the following two quantities
to be nonzero modulo \(p_j\) throughout the rectangle,
where \(S,N_j\) denote the base values before shifting.
\[
 \begin{aligned}
 S &+my(t+K w),\\
 N_j/p_j &+\frac{m(x+i_jy)}{p_j}(t+K w).
 \end{aligned}
\]
The first excludes a shared factor at \(p_j\), the
second guarantees valuation one. Both conditions
hold at every good final point. A condition with
zero slope is constant. A retained good point then
certifies it on every cross. Let \(d_*\le2(n-1)\)
be the number with nonzero slope.

For each nonconstant condition \(c+\lambda(t+K w)\)
color the residues independently red or blue, using
separate colors even for the two conditions at the
same prime. Require \(\lambda t\) red and
\(-c-\lambda K w\) blue. Every pair of lifts
surviving these colors is mutually compatible at the
specified primes. This costs \(4^{-d_*}\) for any
one good lift. To see that many orientations retain
enough lifts, let \(Z_\omega\) be the fraction of the
two CRT classes' pairs that are good and survive
all these colors. Write \(W_\omega=4^{d_*}Z_\omega\).
Then \(\mathbb E W_\omega>2^{-25}\).

For two independent lift pairs in one orientation,
the normalized joint color probability per condition
is at most
\(2^{[t=t'\bmod p_j]+[w=w'\bmod p_j]}\).
Coinciding red and blue requests give zero.
At each prime there are at most two conditions.
Given the base and the CRT assignments, the two
sides are independent before the color tests. The
second moment of \(W_\omega\) is at most the product
of the two side bounds
\[
 \mathbb E 4^{\nu(t-t')},\qquad
 \nu(v)=\#\{p_j:p_j\mid v\}.
\]

Each side bound is less than two. Indeed for any
set \(I\) of at most 800,000 stock primes, their
product \(P_I\) is below \(2^{22400000}\), coprime
to \(Q\). On a shift class of length at least
\(H/Q-1\), the probability of agreement modulo
\(P_I\) is at most \((1+2^{-100})/P_I\).
For \(\nu<800000\), expand \(4^\nu=(1+3)^\nu\)
over the matched subsets. This contribution is
at most
\[
   (1+2^{-100})\prod_j(1+3/p_j)
   \le (1+2^{-100})\exp(3/8)
   \le (1+2^{-100})\,8/5 .
\]
For \(\nu\ge800000\) use the maximum \(4^{n-1}\)
times the union bound at 800,000 matches. Since
\(\binom{n-1}{800000}\le2^{n-1}\), this contributes
at most \((1+2^{-100})2^{3(n-1)-25\cdot800000}\).
The exponent is \(-7417091\). Thus
\(\mathbb E W_\omega^2<4\). Cauchy–Schwarz gives
\[
  \Pr(W_\omega\ge2^{-26})>
                 (2^{-25}-2^{-26})^2/4=2^{-54}.
\]
Some common realization of base, assignments and
colors has over \(2^{458}\) such orientations.
Each has a fraction at least
\(2^{-4(n-1)-26}=2^{-16777238}\) of good colored
lifts among its original choices.

## The remaining common factors

Choose one lift for each retained orientation,
in any order. For a prime \(q>Z\) of \(\Delta\)
at least one of \(x,y\) is nonzero modulo \(q\).
A crossing with one earlier lift can have both
coordinates divisible by \(q\) only in one class
of the new low or high scalar, as appropriate.
As \(q\nmid Q\), this excludes a fraction at most
\(1/q+1/(H/Q-1)\) among all pairs of lifts for the
new orientation. In both directions, over all
earlier choices and all such primes, the fraction
excluded is at most
\[
       2\cdot2^{512}\cdot2^{29}
           (2^{-20000000}+1/(H/Q-1))<2^{-16777238}.
\]
This is smaller than the available fraction in
each orientation, even allowing arbitrary dependence
of good lifts on the colors. The greedy choices
therefore exist.

For each of the at most 128 remaining primes
\(Y<q\le Z,\ q\mid\Delta,\ q\nmid P\), the shifted
pair is proportional to \((x,y)\bmod q\). Select
either coordinate with nonzero slope modulo \(q\).
It is nonzero on every diagonal, since that input
has gcd one. Apply one more independent red/blue
coloring to the low and negative high contributions
of this coordinate. The retained fraction in
expectation is at least \(4^{-128}\). These primes
may include orientation primes. After retention
no cross can have a common prime, and all required
valuation-one conditions still hold.

This proves the claimed identity of order greater
than \(2^{458-256}=2^{202}\). Every crossed pair
is a legal input with its two low words coming
from the row and its high words from the column.
Repeated rows or columns would contradict the
identity entries.

## Projected inputs, cost and checks

For \(W=m/24,\ c=(C-7)/24\bmod W\), define
\[
 G(z)=\sum_{j\ge0}[q^{c+Wj}]E(q)^7z^j,\qquad
 A'=\lfloor(C-7)/m\rfloor+u+i_{n-1}S/m,\quad M'=RS/m .
\]
The same answer is \([z^{A'}]G(z)/(1+z^{M'})\).
The two increments from the low shift are
\((x+i_{n-1}y)t,\ Ry t\), both of absolute value
below \(K\). Their signs are fixed. The increments
from the high shift are multiples of \(K\).
Partition the rows by the at most four joint carry
classes and keep the largest. In this class the
degree low words follow the row and both high
words follow the column, giving rank above
\(2^{200}\). This cut uses the fully projected
degrees. The corresponding fixed radix cut before
projection remains open.

Even transferring one bit per explicit separated
term at 320 decimal GB/s takes over \(2^{135}\)
years on the input cut or \(2^{133}\) on the
projected cut. The obstruction concerns such
explicit representations. The prime stock here
also makes all off-diagonals detectable by a much
deeper trial sieve. The proof gives no lower bound
on an arithmetic evaluation of one scalar, on a
fixed-stride evaluator or on a method that tolerates
errors on a small set. It does not improve the
[grid budget](quadratic_line_radius_strip_singular_cube_grid.md)
of 15,576,637–17,646,626 seconds for acquisition
after the reserve, visits, one deterministic proof
and independent replay. Independent verification
of the production argument remains open.

The [replay](quadratic_line_radius_strip_singular_grid_cover.py)
uses \(C=X+D(2D^{-1}\bmod3)-1,\ T=2X+m\). It
enumerates the small kernel square and uses
the two first available orientation primes from
17, 19, 23, 29, 37, 41. Each scalar class has
256 lifts. The miniature selection checks compatibility
directly among candidate lifts. Separately it exhausts
1,024 colorings at five, with normalized second
moment \(4/5\), and the coincidence mean \(112/55\)
for residues modulo 55. All identities passed.

| Heights | Minors | Cells | Forced later slots | Differing-bit checks | Prime diagonals |
| --- | ---: | ---: | ---: | ---: | ---: |
| 47, 49 | 4 | 64 | 192 | 64 | 16 |
| 51, 53 | 4 | 64 | 192 | 64 | 16 |

All 32 diagonals survived the projected carry
selection. During the search 7,798 trial checks
failed at the gcd condition and 5,665 at a repeated
factor. Exact small primality and valuation checks
use equally screened labels. These are algebraic
controls with fresh heights, without training,
statistical fitting or empirical rate extrapolation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cover.py
~~~

One low-priority M4 run used .37 CPU seconds, .40
wall seconds and 28,786,688 bytes peak RSS. No
production powers, cloud, GPU or training.
