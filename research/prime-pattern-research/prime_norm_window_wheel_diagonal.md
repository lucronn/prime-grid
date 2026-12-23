# Exact panel diagonals and the cost of matching partial keys

## Protocol · 2026-12-20

Use the fixed lower wheel and ordinary, unwrapped
[two-band draw](prime_norm_window_wheel_twobands.md). Replace
the two short differences by one diagonal modulo \(Hw\) and
the real panel interval. Split signed coordinates into their
residues modulo \(H\) and integer high parts. Count every
candidate and every unary key required by the following approaches.

1. Try merging equal full unary residues before matching.
   Predict that almost all entries are isolated. Use the
   integer difference factorizations, including even factors,
   both signs and possible wheel factors of the slope. Bound
   the probability over the long intercept that any true match
   touches a key that could merge. Also test whether different
   matches could share the same pair of low coordinates by
   subtracting their two high-part equations.
2. Match only the bottom \(k\) quotient bits after the exact
   test modulo \(H\), then test every higher bit above one
   aligned middle cell of width \(2^{\lfloor\log_2 H\rfloor-d}\).
   Include the actual rank and ordinary panel annulus in this
   test. For every \(k+d\le47000000\), predict over
   \(2^{81000000}\) distinct low pairs in one high-coordinate
   block satisfying the relaxed test, all strictly between
   true ranks. Try retaining just one fixed odd conic class
   while forcing both unary keys individually injective.
   Require over \(2^{33000000}\) different matching keys even
   in that restriction. Bound incomplete rectangular counts
   by completing the two-dimensional sums on the dyadic and
   squarefree parts separately. Check singular frequencies
   and retain vertical coordinates divisible by four.

For the exact algorithm compare sorted residue lists and
ordinary rank reconstruction to independent integer counts.
Test partial keys, the two possible sides of a bin, both
signed axes, clipping, endpoint ranks and a vanishing high
difference. Compare collisions to the exact divisor counts.
Verify the complete local Fourier estimates on powers of two
and small odd primes, the stationary congruences and the
rectangle lower bound on small examples. Include a missing
annulus, incorrect mixed terms, a deleted gate bit and a
removed vertical restriction as negative controls. Reject
any false exact site, missed site or failed claimed bound.
Give no saving for suppressing final outputs without paying
for their generation. Use symbolic physical bounds and tiny
single-threaded local controls only, with no production
inputs, training, holdouts, GPU or cloud work.

### Control expansion after the first run

The first rank and Fourier checks passed. The miniature bin
control produced two upper witnesses but no lower witness,
which escaped an assertion on only the populated counters.
Widen the miniature strip and vary the residual modulo \(H\).
Require positive counts in both named directions. Add explicit
incidence checks for the high-part difference line, including
the case of a zero horizontal increment.

## Result

An exact sorted index uses one residue lookup per horizontal
coordinate and panel. The full modulus is so large that the
keys of genuine signed sites are isolated outside a draw
probability below \(2^{-33000000}\). Distinct matched signed
pairs also have distinct pairs of low coordinates outside
probability \(2^{-34000000}\).

There is a different cost when generating the keys in stages.
After matching modulo \(H\), retain \(k\) more low bits and
all bits above an aligned cell of width
\(2^{\lfloor\log_2 H\rfloor-d}\) in the divided energy.
For every \(k,d\ge0\) with \(k+d\le47000000\), a **single
interior rank and one high-coordinate block** have more
than \(2^{77543960}\) distinct matching partial keys from
false sites. Even in one fixed odd conic class there are
more than \(2^{33268418}\) such keys, with each unary
injective on the indicated subdomain. These are deterministic
bounds under the actual clips and interval. They price a
reader that lists the surviving keys before the remaining
comparison. A direct computation of their combined parity
could avoid this list.

### The exact diagonal

Write \(T=2^r,\ r=166096404,\ X=T^2,\ A=2^a,\ a=110730963\).
Let \(P\) be the product of primes from 5 through \(2^{25}\),
\(H=AP\). The [measured bit length](quadratic_heath.md) of
\(3P\) and the [prime count](prime_norm_window_annuli.md) give
\[
 2^{48402916}<P<2^{48402918},\quad
 2^{159133879}<H<2^{159133881},\quad \omega(P)=2063687 .
\]
Use the [ordinary sampler](prime_norm_window_wheel_twobands.md).
For one panel the targets are
\[
 t_i=B+H(v+a_j+iw),\qquad
 B=(X+12A-16)/72+Ac,\qquad 0\le i<L=2^{19}.
\]
Here \(c<P\) is fixed passing, \(v\) is uniform below
\(V=T2^{240}\), and \(R=T2^{128}\). The offsets and the odd
slope \(w=1+2d_{\rm slope}\) are independent of \(v\).
Since \(d_{\rm slope}=1+\lfloor(hR+b')/q\rfloor\) with
\(1\le h<q<2^{62}\), we have
\[
                   T2^{67}<w<2R,\qquad M=Hw.
\]
All levels lie between \(X/72\) and \(X/64\) by these bounds.
The signed energies are \(f(x)=2x^2+x,\ g(z)=9z^2-2z\),
each clipped to \([0,X/32)\). Their indices lie in
\([-T/2,T/2)\). Put \(F=f+g\).

Index each vertical coordinate by \(g(z)\bmod M\), retaining
the original energies in sorted order within each key. A
horizontal \(x\) asks for key \((t_0-f(x))\bmod M\) in
\([t_0-f(x),t_0+LM-f(x))\). These conditions are equivalent
to \(F=t_i\), recovering \(i=(F-t_0)/M\). They use no
factorization of \(w\), and no borrow or wrap cases. This
reduces the [short-band reader](prime_norm_window_wheel_twobands.md)
from at most four queries per panel and horizontal visit to
one. Building this index and supplying the horizontal visits
still cost exponentially many entries. The counts alone do
not measure a net time reduction.

For an implicit block version use \(x=x_0+Hu,\ z=z_0+Hv'\)
with nonnegative remainders. A necessary low agreement is
\(F(x_0,z_0)=B\bmod H\). Above it the diagonal becomes
\[
 \frac{F(x_0,z_0)-B}{H}
 +(4x_0+1)u+(18z_0-2)v'+H(2u^2+9v'^2)
      =v+a_j+iw .                                      \tag{1}
\]
For fixed high coordinates the two cross terms are linear
in the low pair. The first term carries their low quadratic
energy. It cannot simply be dropped.

### How much can full keys merge?

Two different horizontal inputs have difference of energies
\((x-y)(2(x+y)+1)\). Vertically it is
\((z-y)(9(z+y)-2)\). Both factors are nonzero on distinct
integers. For a collision modulo \(M\), some divisor \(e\mid M\)
divides the first factor and \(M/e\) divides the second.
The first factor has magnitude below \(T\), the second below
\(3T\) or \(10T\). Their two values determine the ordered
pair. Counting positive and negative multiples, the total
number of ordered collisions on the two axes is below
\[
                        52T^2\tau(M)/M .
\]
For \(\tau(w)\) charge at most \(2^{16}\) small primes below
\(2^{16}\), each contributing less than \(2^{28}\). The
larger prime factors counted with multiplicity number at
most \((r+129)/16\). Thus
\[
 \tau(M)\le(a+1)2^{\omega(P)}\tau(w),\qquad
 \log_2\tau(M)<27+\omega(P)+28\cdot2^{16}
                           +\lceil(r+129)/16\rceil.
\]
This includes common odd factors of \(H,w\). Fewer than
\(2^{21242220}\) ordered collisions are possible, against
at least \(2^{166096400}\) horizontal entries alone.

Condition on all short draws. For each horizontal endpoint
in a collision, a matched vertical coordinate must satisfy
\[
          (9z-1)^2=1+9(B-f(x))\pmod A .
\]
Any square congruence modulo \(A\) has at most \(4\sqrt A\)
roots. For a nonzero square remove its even valuation, then
use at most four odd roots and the corresponding free lifts.
At zero the root count is \(2^{\lfloor a/2\rfloor}\).
There are at most \(4T/\sqrt A\) possible vertical indices.
In the reverse direction an endpoint of a vertical collision
allows at most \(T/A\) horizontal indices, since \(f\)
permutes the residues modulo \(A\). At a specified panel
and rank each pair determines at most one \(v\).
The union bound over all \(2^{23}\) positions is below
\[
             2^{21242220+23}\frac{4T}{V\sqrt A}
                      <2^{-33000000}.
\]
Thus a matched key almost surely needs only a single entry
on either side. Locating it is the expensive operation.

### Sharing the low pair itself

Two different signed pairs with the same \(x_0,z_0\) and
possibly different ranks or panels give, by subtracting (1),
an integer line of the form
\[
                 4\Delta u\,x_0+18\Delta v'\,z_0=C .
\]
The long intercept has disappeared and at least one
coefficient is nonzero. On its integer solutions use a
primitive direction \((s,t)\). The parameters in the low
square lie in at most \(H\) consecutive integers. The
remaining condition \(F(x_0,z_0)=B\bmod A\) is a quadratic
whose leading coefficient \(b=2s^2+9t^2\) has valuation zero
or one at two. Completing the square shows that
\((2bn+c_1)^2\) is fixed modulo \(A\), where \(n\) is the
parameter and \(c_1\) the linear coefficient. The square
root bound and \(\gcd(2b,A)\le4\) allow at most
\(16H/\sqrt A\) parameter values. This includes a zero
horizontal or vertical difference.

Each shift lies in a common interval of length
\(2^{6962527}\) by \(T/H<2^{6962525}\). With four shifts,
two arbitrary positions, and one \(v\) for each surviving
low pair, the exception is below
\[
            2^{4\cdot6962527+46}\frac{16H}{V\sqrt A}
                  <2^{-34000000}.
\]
Reusing an identical signed pair when two labels coincide
is outside this distinct-pair count.

### Partial agreement at a real rank

Take any \(1\le i<L-1\), put \(t=t_i\),
\(b=\lfloor\log_2H\rfloor\), \(D=2^{b-d}\), \(K=H2^k\).
Test all three conditions
\[
 \begin{split}
     & t_0\le F<t_0+LM,\qquad F=t\bmod K,\\
     & \left\lfloor\frac{F-B}{HD}\right\rfloor
          =\left\lfloor\frac{t-B}{HD}\right\rfloor .
 \end{split}                                             \tag{2}
\]
The middle congruence tests the entire residue at \(H\)
and the next \(k\) bits of the divided energy. The floor
tests the high end of the same word including all the
bits above its usual low carry. It retains the actual
rank address, not just a range of possible ranks.

Let \(\rho>0\) solve \(f(\rho)=t\), and take
\[
       W=\frac{H^2}{16T2^d},\qquad Z=\frac{H}{2^{6+\lceil d/2\rceil}}.
\]
One side of the aligned cell containing \(t\) has room at
least \(HD/2\). Take the integers in
\(\rho+[W/2,W]\) for the upper side or
\(\rho-[W/2,W]\) for the lower. Denote that interval by
\(I\). Put \(z=4y,\ y\in J=[0,Z/4)\cap\mathbb Z\).
Since \(T/14<\rho<T/10\) and \(W\) is much smaller than
\(T\), throughout both intervals \(T/4<f'(x)<T\).
Hence \(TW/8\le |f(x)-t|\le TW\) and
\[
             0\le g(4y)<9Z^2<TW/8 .
\]
Every point lies strictly on the selected side of \(t\),
and the difference from it is less than
\[
            TW+9Z^2 < H^2/(4\cdot2^d) \le HD/2 < M.
\]
Both clips and the real panel interval hold. There is
no exact site of this panel in the rectangle. The only
remaining test in (2) is \(f(x)+g(4y)=t\bmod K\).
The lengths are at least \(H^2/(64T2^d)\) and
\(H/2^{9+d/2}\) respectively, allowing for integer endpoints.
Each is shorter than \(H\).

### Completing this rectangle

Write \(e_n(u)=\exp(2\pi\mathrm i u/n)\). For frequencies
\(l,m\bmod K\), let \(S_K(l,m)\) sum \(e_K(lx+my)\)
over the full solutions of \(f(x)+g(4y)=t\bmod K\).
At zero the value is \(K\Gamma_P\), where
\[
    \Gamma_P=\prod_{p\mid P}(1-(-2/p)/p),\qquad
                  1<\Gamma_P<2
\]
by the [small-wheel coefficient](prime_norm_window_annuli.md).
At two this follows from horizontal bijectivity. At each
odd prime the norm
\(9(4x+1)^2+8(36y-1)^2=72t+17\) has a unit right hand
side and exactly \(p-(-2/p)\) solutions.

We use
\[
 |S_K(l,m)|\le64\cdot2^{\omega(P)}
                 \sqrt{K\gcd(K,l,m)}.                    \tag{3}
\]
Indeed at odd \(p\) with a nontrivial local frequency,
insert the additive multiplier for the equation. The zero
multiplier vanishes. Completing both squares for a nonzero
multiplier \(u\) gives two ordinary Gauss sums whose
product divided by \(p\) is a fixed complex unit, since
the two Legendre factors in \(u\) cancel. The remaining
sum, up to a unit, is
\(\sum_{u\ne0} e_p(\alpha u+\beta/u)\) with
\(\alpha\ne0\) by the unit norm. The classical Weil
bound for Kloosterman sums gives \(2\sqrt p\), and the
case \(\beta=0\) has magnitude one. A trivial local
frequency costs at most \(2p\).

At \(2^s\) first suppose one frequency is odd. Write
\(x=x(y)\) for the unique horizontal solution. Set
\(b_1=\lfloor s/2\rfloor,\ b_2=s-b_1\). Group the
vertical inputs as \(y_0+2^{b_2}j\). The quadratic
terms in the increments vanish, and the sum over \(j\)
is zero unless
\[
       m(4x(y_0)+1)-l(288y_0-8)=0\bmod 2^{b_1}.
\]
Suppose \(b_1\ge5\). Necessarily \(l\) is odd and
\(m=8m'\). After division by eight we need
\(m'+l=0\bmod4\) and
\[
      m'x(y_0)-9ly_0=-(m'+l)/4\bmod 2^{b_1-5}.
\]
This last map permutes the residues. For any two \(y\)'s,
the difference of their \(x\)'s is divisible at two by
eight times the corresponding power of two in their
difference, up to the working precision. This follows by
subtracting their equations and using the odd difference
quotient of \(f\) and the factor \(8\) in the difference
quotient of \(g(4y)\). Subtracting \(9ly\) therefore
preserves the exact valuation of the input difference at
the required precision. There are at most
\(2^{b_2-b_1+5}\) surviving groups, each costing \(2^{b_1}\).
Thus the bound is \(32\cdot2^{b_2}\le64\sqrt{2^s}\).
For \(b_1<5\) the trivial bound suffices. A common
frequency factor \(2^e\) reduces the precision by \(e\)
and gives \(2^e\) lifts per vertical input. This supplies
the square root of the gcd in (3). CRT multiplies these
bounds since the local changes of frequency are units.

Use normalized Fourier coefficients of the interval
indicators. At a nonzero centered frequency \(j\) their
magnitudes are at most \(1/(2|j|)\), and at zero at
most one. On nonzero multiples of \(e\mid K\) each
absolute sum is at most \((1+\log K)/e\).
Majorize \(\sqrt{\gcd(K,l,m)}\) by the sum of square
roots of the common divisors. Excluding the zero pair,
the resulting weighted absolute sum is at most
\[
       3(1+\log K)^2\sum_{e\mid K}e^{-1/2}.
\]
The divisor sum is below
\(4\exp(2\sqrt{2^{25}})<2^{16800}\) by a geometric
sum at two and the integral bound on the sum of inverse
square roots through \(2^{25}\).

The rectangle count is therefore
\[
    \Gamma_P\frac{|I||J|}{K}+\mathcal E,\qquad
 |\mathcal E|<2^{\omega(P)+16800+64}\sqrt K .
\]
The main term exceeds \(2^{152171339-k-3d/2}\).
For \(k+d\le47000000\) the ratio of main term to
absolute error bound exceeds \(2^{23000}\).
The horizontal interval meets at most two blocks of
width \(H\), and all vertical indices lie in the first
half of a single block. After choosing the larger
horizontal part we still have over \(2^{81671337}\)
different low pairs at the same high coordinates.

### Distinct keys and cancellation inside a restricted list

For a partial key \(f(x)\bmod K=(t-g(4y))\bmod K\),
there are at most \(2^{\omega(P)}\) horizontal preimages
in the block and at most \(8\cdot2^{\omega(P)}\) vertical
preimages. At the odd primes each equation has degree two
with nonzero leading term. At two use horizontal bijectivity
and the identity
\[
        g(4y)-g(4y')=8(y-y')(18(y+y')-1).
\]
The last factor is odd. Counting residues modulo \(K\)
therefore gives more than \(2^{77543960}\) different
partial keys.

Alternatively choose one fixed pair of residues \(x,z\bmod P\)
by pigeonhole from the \(P\Gamma_P<2P\) possibilities.
There are still more than \(2^{33268418}\) low pairs.
On that fixed class a repeated horizontal key requires
an index difference divisible by \(K\), impossible in
the block. A repeated vertical key requires \(y-y'\)
divisible by \(K/8\), impossible since \(z=4y\in[0,H/2)\).
Both individual unary lists on this restriction thus
have unit multiplicities, including before the rectangle
restriction. No two of these partial-key matches cancel
inside one key. All fail the exact equality. Other class
combinations or an implicit way to apply the remaining
middle digits may be cheaper than listing them.

### Price and reproduction

The [matched calendar](prime_norm_window_wheel_cells.md)
allows 20,077,978.73 seconds for acquisition and all
remaining work, after both proof runs, a CPU second,
75 reserve days, setup and per-slot charges. At the
.50 net floor the cap of 784,518,493 actual signed sites
allows 25.59 ms each, including locating them. Even a
full year at 320 GB/s transfers less than \(2^{67}\)
bits. The explicit partial-key lists exceed this even
with one bit per key. The full-key index still builds
an axis. Neither route earns a discovery-time saving.
An open test is to generate only intersections satisfying
the middle digits of (1), before forming either unary
list. The count applies to the specified projection and
does not lower-bound general scalar algorithms.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_diagonal.py
~~~

The [replay](prime_norm_window_wheel_diagonal.py) matched
80 signed sites on 16 miniature panels, including 12 at
rank zero and 13 at the last rank. It counted 3,298
ordered unary collisions. Omitting the annulus admitted
1,439 extras, and deleting the mixed terms changed 73
equalities. The revised controls had 200 upper and
104 lower bin witnesses, 280 additional matches when
one low bit was removed and 921 duplicate entries
without the vertical restriction. The 14,256 restricted
keys, 72 difference lines, 8,208 odd complete sums,
4,140 dyadic groupings and four completed rectangles
passed. Complex sums on the small inputs used absolute
tolerance \(10^{-7}\) or tighter. The physical bounds
use integer inequalities and the analytic estimates above.
Two low-priority runs took .61 CPU and .69 wall seconds
in total, peak RSS 22,446,080 bytes. No training or
physical draws. The proof awaits independent review.
