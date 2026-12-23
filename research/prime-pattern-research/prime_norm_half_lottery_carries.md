# The last affine carry on a real arc

## Protocol · 2026-12-20

Continue from the [rational trace and wrapped
endpoint](prime_norm_half_lottery_balls.md) on the
[unguarded packet](prime_norm_half_lottery_runs.md).
The goal is to locate integer sites without
visiting every low address. Test three ways of
sharing work.

* Use the last exact affine carry at fixed low
  residues and the real intervals at fixed high
  coordinates together. Compare to the [earlier
  low-class scan](prime_norm_half_lottery_lifts.md).
  Use one upper and one lower interval per high
  first coordinate and branch, with endpoints
  obtained by inverting the extremal first degrees
  on the clipped block. Count all high bins reached
  and all low candidates before the exact integer
  check. Reconstruct every signed site, including
  the axis, endpoint, empty and multiple cases.
  Compare with the direct signed solver and an
  independent positive norm count. Record errors
  if the quadratic carry is dropped or the modular
  survivors alone are used for parity. Seed 173.
  Use depths 1 through 6, targets 0 through 63,
  516 and 65 through 4,095 at step 197, plus
  24 targets made from planted signed pairs in
  \([-96,96]^2\) on alternating branches. Deduplicate
  the targets before evaluation.
* At \(M=2^h,\ N=4M\), represent the parity of
  the low-address counts on the high plane modulo
  \(N\) as an XOR of arbitrary periodic masks
  \(g(y-Lx)\). Compare one branch and their sum.
  Allow any slope in a competing representation.
  Try Newton interpolation in the binary cyclic
  group ring to compress the direction count.
  Require all entries identical. On depths 1
  through 6 and targets 0, 1, 13, 516, 12345
  test also the individual interpolation columns,
  including their first failure one node earlier.
  Compare modular equality with exact signed hits.
  Account for the length and construction of each
  stored mask. No credit for a saving in direction
  count alone.
* Test a lower bound even with cancellations in
  that representation. Compare the slopes and
  the divided intercepts in each low slope class.
  Use \(h=6,8,10,12\), the same five targets,
  and ratios \(G=2,4,8,16\) when the divisibility
  conditions apply. Check every actual collision
  against the short congruence prediction. For
  smaller group rings try arbitrary annihilators,
  including absent slopes, and extract a surviving
  coefficient by exact shift products. Check the
  predicted order at the nearest slope, at other
  slopes in its residue class, and on the other
  classes. Test the universal interpolation cutoff
  and its closest competitor by exact integer
  valuation arithmetic. Use only exponent or
  small mantissa calculations for the physical
  comparisons.
* The high plane is larger than the real search
  region. Require a separate argument for how much
  of it actually occurs. Try to realize every
  residue pair using just the upper real arc
  near the vertical axis on a **single** label,
  and also on labels sharing all the low data.
  Compare to fixed real tangent bounds and price
  all false alarms. Test whether a single real
  tangent can serve an entire block of lifts and
  how many candidate checks are necessary if
  piecewise affine bounds must report all enclosed
  integers. Any failure of exact agreement rejects
  the corresponding rule. These checks compare
  arithmetic identities and search costs. There
  is no sampled prime ranking or extrapolation
  of a small prime rate.

### Scaled checks fixed before the replay

For the minimum-order test work at \(h=6,7,8\)
and \(G=2,4,8\) when the isolator fits at all.
Use branch zero and the two branches together,
the preceding five targets, an empty competitor,
one even direction, the first quarter of the
universal interpolation directions and eight
seeded random lists up to its length, counting
blocked tests as well as successful extractions.
For two smaller rings enumerate all subsets
of the odd directions and check the same greedy
upper bound with and without an extra even
direction. Price the physical interpolation
threshold to within a binary grid unit
\(2^{-96}\) of the modulus.

For the single-label coverage control take
\(h=1,\ldots,5,\ t_*=2^{4h+20},\ T=g(t_*)+13\).
Test every pair of plane residues with one high
column common to all centered low inputs and
both branches. As a countercontrol use
\(M=32,\ D=4M^2,\ T=D^2\cdot2561568/96\)
and count the complete upper arcs at low
first coordinate zero. Check for a missing
residue pair even with more column samples
than plane entries. For varying labels take
\(h=1,\ldots,4\) and the same starting targets.
Snap to the starting class modulo \(4M^2\)
at every prescribed pair and verify the real
root intervals.

For shared tangents test the positive upper
arc through \(v=0,\ t=9686330\), branch zero,
\(M=2048\). Use \(L=\lceil R^{1/3}\rceil\),
\(R=\sqrt{96T+31}\). Check all \(M\) low
addresses by exact floor sums on the central
\(L\) columns of an \(8L+1\) block. Compare
the forced intervals with direct count for
every 31st address. Require at least one
integer at every direction passing the
Dirichlet test.

### Further construction before the row checks

Can the entire integer carry plane be reused
at a different target with the same low
residues? First verify the translation of
each line. Then shear by the common branch
slope modulo four. Remove the constant and
linear translation. For the remaining shift
derive a sparse two-dimensional convolution
with signed rational weights, and an independent
lower bound using parity of the **frequency**
in the second variable. Test every direction
of the reduced planes at heights 1 through 8,
both branches, two labels, both signs of
translation. Compare exact signed projections
with delta masses, the complete frequency
differences with direct modular square counts,
and the resulting shifted counts with recomputing
the carry from the new labels. Use target 0
and 37 and odd factors 1 and −3 in the shift.
Include the powers of two in the denominators
and the cost of reading the required plane.

## Findings

One real interval calculation can cover all low
addresses in a high column. The true first carry
includes a quadratic correction that is affine as
a function on integers. The resulting lines are
especially structured. Each allowed direction
occurs exactly once. Their **pointwise parity**
admits an exact compression by a factor growing
linearly in the bit length. For the actual conic
data, even with arbitrary binary masks per direction
the optimal number is within a relative
\(2^{-20761987}\) of the interpolation bound at
the large split below.

A second construction moves integer counts from
one row to another by a sparse convolution. Its
support grows as \(H\log H\) on an effective
\(H\)-by-\(H\) grid. The minimum common denominator
is exactly \(H/2\) for \(H\ge2\). Even the smaller
physical grid for an odd row displacement here
has \(H=2^{330}\). Both algorithms address the
first carry. Exact recovery still needs the
integer residual. The small examples expose the
cost of losing that distinction.

## The shared real and dyadic calculation

Use \(a_e(v)=6v^2+(6e-1)v+e,\ g(t)=8t^2+3t\)
on branches \(e=0,1\). One [packet position](prime_norm_half_lottery_runs.md)
has target \(T\), label \(\ell=96T+31\) and
radius \(R=\sqrt\ell\). Put
\[
 X=24v+12e-2,\quad Y=16t+3,\qquad
 a_e(v)+g(t)=T\quad\Longleftrightarrow\quad
 X^2+3Y^2=\ell .
\]
Let \(M=2^h,\ N=4M\). Write
\(v=r+Mx,\ t=s+My\), where \(r,s\) are in
\([-M/2,M/2)\). At each \(r\) take the unique
\(s\) with \(g(s)=T-a_e(r)\bmod M\). Both unary
maps have odd difference quotients. Then
\[
\begin{aligned}
 D_r&=\frac{T-a_e(r)-g(s)}{M(16s+3)}\pmod N,\\
 \Lambda_r&=\frac{1-6e-12r-6M}{16s+3}\pmod N,\\
 a_e(v)+g(t)&=T\bmod 4M^2
 \quad\Longleftrightarrow\quad y=D_r+\Lambda_r x\bmod N .
                                                               \tag{1}
\end{aligned}
\]
Divide by \(M\) before taking the unit inverse.
Here \(6M(x^2-x)\) and \(8My^2\) vanish modulo
\(4M\). The next bit cannot in general be
affine on all consecutive \(x\). The inverse
\(f(r)=g^{-1}(T-a_e(r))\) over \(\mathbb Z_2\)
has first derivative \(L=(1-6e-12r)/(16f(r)+3)\)
and quadratic Taylor coefficient
\(-(6+8L^2)/(16f(r)+3)\) of valuation one.
All higher coefficients are integral with the
cubic divisible by 16 by substitution. The second
difference at step \(M\) has valuation \(2h+2\)
for the depths used here. Alternatively the
[previous affine lift](prime_norm_half_lottery_lifts.md)
gives (1) directly. For distinct low inputs
\(\nu_2(s-s')=\nu_2(r-r')\). Subtracting the
two slope fractions gives
\[
 \nu_2(\Lambda_r-\Lambda_{r'})=2+\nu_2(r-r').
                                                               \tag{2}
\]
The term from \(-12r\) strictly dominates the
change of denominator. The branch slopes are
exactly the classes 3 and 1 modulo four
respectively, without repetition.

For a high \(x\) clip its \(v\) block by
\(a_e(v)\le T\). The minimum first degree is at
the point nearest zero, the maximum at an end.
Use these two values to bracket both rounded
roots of \(g(t)=T-a_e(v)\) via integer square
roots of \(9+32(T-a_e(v))\). Round the lower
root up and the upper down. For an integer \(t\)
the high bin is \(\lfloor(t+M/2)/M\rfloor\).
Take the union of the two bin intervals. No
per-residue square root is required. On
\(|X|\le R/\sqrt2\), the absolute derivative
of either root in \(v\) is at most \(\sqrt3/2\),
so three bins per sign suffice. The endpoint
calculation handles steeper arcs directly.
Inspect only the allowed residues in a partial
end block. Require (1) and substitute in the
original equality, deduplicating coincident bins.

The intermediate integer function on a full
block is
\[
 P(x,y)=\sum_r [y=D_r+\Lambda_r x\bmod N].
\]
One can combine both branches when the bin is
common. The mask below is its reduction modulo
two. Neither an exact count nor an odd bit here
certifies a signed site at the specified target.

## Near-optimal number of directions after cancellation

Let \(c=4\) for a single branch, or \(c=2\)
for the two together. Write the slopes as
\(\epsilon+ci,\ 0\le i<N/c\), with \(\epsilon\)
the least positive representative. Consider any
representation of the intermediate parity by
\[
                  \bigoplus_{\lambda}g_\lambda(y-\lambda x)
                                                               \tag{3}
\]
on the whole plane, with arbitrary binary
\(N\)-periodic masks, even allowing directions
outside the original class. Write \(b_*=\log_2N\)
and put
\[
 w_d=c\sum_{j=1}^d2^{\nu_2 j}
 =c\left(d+\sum_{i\ge1}2^{i-1}\lfloor d/2^i\rfloor\right),
 \qquad K=\min\{d:w_d\ge N\}.
\]

### Constructive upper bound

Encode each row by the coefficients of \(z^y\)
in \(\mathbb F_2[z]/(z^N-1)=\mathbb F_2[u]/u^N\),
\(z=1+u\). The row of an impulse at intercept
\(D\) is \(z^D(z^\lambda)^x\). Work first in
the formal series ring before truncation. For
distinct residues the order of
\(z^j-z^i\) in \(u\) is \(2^{\nu_2(j-i)}\).
Interpolate the monomial of degree \(x\bmod N\)
at \(a_i=z^{\epsilon+ci}\), \(0\le i<K\).
At \(a_k\) for \(k\ge K\), the error is a multiple
of \(\prod_{i<K}(a_k-a_i)\), by division by the
monic product over the series ring. Its order
is at least \(w_K\) by counting the multiples
of each power of two in \(K\) consecutive
integers. Thus the error vanishes.

The Lagrange coefficients are integral. Setting
\(q=z^c\), cancellation of the factors with
indices below and above \(i\) separately gives
\[
       q^{\binom{K-i}{2}}
       {k\brack i}_q {k-i-1\brack K-i-1}_q .
\]
The factors in brackets are Gaussian binomials
computed as polynomials with Pascal's recurrence.
All signs agree in characteristic two. No
division in the truncated ring is required.
For \(k<K\) use the identity columns. Multiply
the columns by the intercept monomials and
sum into \(K\) masks. With one fewer interpolation
direction the error at the first omitted node
for \(x=K-1\) is a product of order \(w_{K-1}<N\).
This proves sharpness for that universal
interpolation procedure. The actual sum may
have additional cancellations, addressed next.

### Separated intercepts inside direction classes

Choose \(G\) a power of two with \(2\le G\),
\(G^2\le M\), and set
\[
     m=N/G,\qquad q_0=m/4,\qquad n_0=m/(2G).
\]
A slope class \(t\bmod m\) consists of \(G\)
low addresses \(r_i=r_0+iq_0\) by (2), ordered
by increasing centered representatives. Write
\(s_i=-M/2+s_*+q_0j_i,\ 0\le j_i<G\) with common
\(0\le s_*<q_0\). Since
\(f(r_i)=s_i+M D_i\bmod MN\), the Taylor
expansion at \(r_0\), whose quadratic term
is even, gives
\[
    G(D_i-D_j)=(i-j)t-(j_i-j_j)\pmod{m/2}.
                                                               \tag{4}
\]
Indeed divide the expansion by \(q_0\), use
\(2q_0=m/2\), and replace \(L\) by \(t\) at
that precision.

If two intercepts agree modulo \(n_0\), then
\(kt=d'\bmod m/2\) for \(1\le k<G,\ |d'|<G\).
For fixed \(k\), put \(g=2^{\nu_2 k}\). The
quantity \(d'/g\) must be odd. There are \(G/g\)
choices and at most \(2g\) possible residues
\(t\bmod m\) for each choice. Thus at most
\(2G(G-1)\) classes can have a collision and
at most \(C=2G^2(G-1)\) true slopes need to be
set aside. This estimate is uniform in \(T\).

### An annihilator for any competing representation

Suppose (3) uses \(p\) distinct directions.
Let \(E\) shift \(x\) forward one. Form
\(A(E)=\prod_\lambda(E-z^\lambda)\) over the
union of those \(p\) slopes and every true slope
in the collision classes. Its degree \(d\) is
at most \(p+C\). The operator kills the proposed
representation exactly. For a true direction
\(\tau\), let \(V(\tau)\) be the formal order of
\(A(z^\tau)\), infinite at a root. If \(d<N/c\),
then
\[
                         V=\min_\tau V(\tau)\le w_d .
\]
Inside the true slope class choose the less
occupied binary child at each further digit.
After \(i\) steps at most \(\lfloor d/2^i\rfloor\)
roots remain. Each factor contributes a base
cost at most \(c\), then \(c2^{i-1}\) for each
further matching digit \(i\). Outside-class
roots cost at most \(c/2\). This proves the
inequality and leaves a nonroot. If \(d\ge N/c\)
the final lower bound follows already from
\(K\le N/c\).

Take one minimizing class \(t\bmod m\), necessarily
collision-free. Apply also
\[
 B_t(E)=\prod_{\substack{0\le j<m,\ j=\epsilon\bmod c\\j\ne t}}
            (E-z^j),\qquad W=w_{m/c-1}=\frac m2\log_2(m/c).
\]
At a slope in class \(t\) the order is \(W\).
In any other class the order is at least
\(W+m/2\), since the matching factor gains at
least \(m\) and the missing factor costs at
most \(m/2\). The finite \(V(\tau)\) within
class \(t\) differ by multiples of \(m\).
Moreover the units left after dividing the
products by their own leading powers agree
through \(u^{m/2}\) (that is, modulo this power).
For a factor of order \(j<m\), changing the
slope within the class changes the unit by a
multiple of \(u^{m-j}\), and \(j\le m/2\).
For order \(j\ge m\), the normalized unit is
\(z^\lambda(1+O(u^j))\) by the odd remaining
exponent. This covers the factors of both
operators.

Evaluate \(B_t A P\) at \(x=0\). After dividing
formally by \(u^{V+W}\), its first \(n_0\)
coefficients equal those of a common unit times
the sum of \(z^{D_\tau}\) over the minimizing
slopes in that class. This is nonzero since
the intercepts are distinct modulo \(n_0\)
and \(u^{n_0}=z^{n_0}-1\). Hence
\(V+W+n_0>N\) is necessary for cancellation
modulo \(u^N\). Using \(w_{K-1}<N\) and the
increment of at least \(c\) gives
\[
             K-p<1+(W+n_0)/c+2G^2(G-1).                     \tag{5}
\]
The inequality applies also if \(p>K\). It
controls arbitrary masks after all pointwise
XOR cancellation, without any assumed sparsity
of the masks themselves.

Take \(G=2^{\lfloor b_*/4\rfloor}\). The gap
in (5) is less than
\(4b_*2^{b_*-\lfloor b_*/4\rfloor}\) at either
physical split. To bracket \(K\) let \(e_*=b_*-96\)
and evaluate
\(w_{j2^{e_*}}=2^{e_*}(w_j+cje_*/2)\). Binary
search gives \(j2^{e_*}<K\le(j+1)2^{e_*}\).
The following uses exact mantissas, with logs
rounded for display.

| \(h\) | \(c\) | \(j\) | \(\log_2 K\) | Relative gap upper |
|---:|---:|---:|---:|---:|
| 41,524,094 | 2 | 1908005644658134957885 | 41,524,070.69256 | \(2^{-10380970}\) |
| 41,524,094 | 4 | 954002845303775550380 | 41,524,069.69256 | \(2^{-10380969}\) |
| 83,048,174 | 2 | 954002734386290575219 | 83,048,149.69256 | \(2^{-20761988}\) |
| 83,048,174 | 4 | 477001372936819525818 | 83,048,148.69256 | \(2^{-20761987}\) |

Even one bit per direction in the smaller
single-branch case takes over \(2^{41524002}\)
years at 320 decimal GB/s. A dense representation
of the constructed masks needs \(KN\) bits plus
the work to build and query them. The bound
concerns explicit directions of (3). It does
not count other ways of evaluating one scalar.

## Does the real cut visit this plane?

### A single upper arc

For \(R\ge2^{24}M^4\) **every** residue pair
modulo \(N\) is used by a common high-bin
calculation on the upper arc of one label.
In fact both branches and all their low inputs
can use the same bin for each prescribed pair.
Let \(f_e^+(v)=(\sqrt{(R^2-X^2)/3}-3)/16\).
Take any \(a,b\bmod N\). Choose the largest
\(y=b\bmod N\) with \(My\le f_0^+(0)-2M\).
Then \(f_0^+(0)-My\le5M^2\) and
\(0<T-g(My)\le5RM^2\). The positive real root
\(v_*\) of \(a_0(v_*)=T-g(My)\) is at most
\(M\sqrt R\), since \(a_0(v)\ge5v^2\) for
\(v\ge1\) and the root here exceeds one.

Choose the closest \(Mx,\ x=a\bmod N\) to
\(\lfloor v_*\rfloor\). For every low coordinate,
\[
 |Mx+r+e/2-v_*|\le3M^2,\qquad a_e(v)=a_0(v+e/2).
\]
The intervening segment has \(|X|\le50M\sqrt R\).
There \(|(f_0^+)'|<60M/\sqrt R\), so the upper
root differs from \(My\) by at most
\(180M^3/\sqrt R<M/4\). Rounding down then
taking the centered bin gives \(y\) throughout.
This gives the full-plane direction bound even
when only these rounded cells on one arc are
required, for \(h=41524094\) since
\(R>2^{k-17},\ k=166096420\). It requires the
same representation to serve the whole arc.

There is also a lower bound on **actual emitted
false candidates** for the common bin reader,
without assuming representation (3). Fix one
branch. For every \(r\) and every high residue
\(a\bmod N\), prescribe \(b=D_r+\Lambda_r a\).
The construction gives a real high column with
that pair. The rounded bin therefore admits
\((r+Mx,s+My)\), and (1) holds. These pairs
are all distinct because the first coordinate
recovers \(r\) and \(x\bmod N\). This gives at
least \(MN=2^{83048190}\) actual candidates at
the smaller physical split, before the integer
residual. The [signed divisor formula](prime_norm_half_lottery_trace.md)
bounds the total number of genuine sites by the
divisor count of \(\ell\). For \(p\ge256\),
\(j+1\le p^{j/8}\). For smaller primes,
\((j+1)p^{-j/8}\le(1-p^{-1/8})^{-1}<16\)
by the finite geometric sum. Since \(\ell<2^{2k}\),
the divisor count is below \(2^{k/4+1024}\).
Consequently **more than \(2^{83048189}\)**
of this branch's candidates are spurious on
every label. This charges an implementation
that emits the entire first-carry list, even
if locating occupied bins were free.

The exponent of this sufficient bound matters.
Take \(M=32,\ D=4M^2,\ H_0=2561568,\ T=D^2H_0/96\).
Then \(200M^3<R<201M^3\). Even though there
are more than \(N^2\) upper columns with \(r=0\),
the cell \(x=y=0\bmod N\) is missing there on
either branch. Such a cell would give \(v=Dj\)
and a real \(t\) within \(M/2\) of \(Dl\) by
the rounded bin convention. Thus
\((X,\sqrt3Y)\) differs from \(D(24j,16\sqrt3l)\)
by less than \(15M\) in norm. Consequently
\[
 |192(3j^2+4l^2)-H_0|
 \le (30RM+225M^2+31)/D^2<378.
\]
But \(3j^2+4l^2\bmod12\) is in \(\{0,3,4,7\}\),
and \(H_0\bmod2304=1824\), giving distance at
least 480. This control concerns the stated
fixed low first coordinate.

More generally no fixed multiple of \(M^3\)
guarantees coverage for all targets as \(M\)
grows. For fixed \(C\ge1\) take
\(C^2 M^2/16\le H_0\le C^2 M^2/4\) divisible
by three and \(T=D^2H_0/96\) as before.
Then \(CM^3\le R<3CM^3\). A cell at zero with
arbitrary centered low coordinates and an
additional rounding error of at most one gives
a norm displacement below \(50M\) for \(M\ge16\).
The corresponding integer norm differs from
\(H_0\) by less than \(32C\). For every integer
\(|i|\le\lceil32C\rceil\) choose a different
prime \(p_i>3,\ p_i=2\bmod3\), and impose
\(H_0=p_i-i\bmod p_i^2\). These conditions and
divisibility by three give one fixed progression
meeting the interval for all sufficiently large
\(M\). The prime \(p_i\) divides \(H_0+i\)
exactly once, impossible for a norm \(x^2+3y^2\)
by the nonsquareness of \(-3\) modulo \(p_i\).
This family is an obstruction for arbitrary
integer targets. It makes no frequency claim
on the packet.

### At the larger split with common preprocessing

Take \(h=83048174,\ b=d-4\) in the packet.
Fix the row, slope, position and low target
modulo \(MN\). This fixes the entire carry
plane. In either plan \(b<2h+2\), so the allowed
targets are a progression of step \(MN\) across
a total span \(2^{2k-63}\) before rounding the
ends. Take the midpoint target \(T_\circ\).
For any desired plane pair take \(0\le x<N\)
and a matching \(y\) with \(My\) within
\(4M^2\) of the top at \(T_\circ\). Snap
\[
                   a_0(Mx)+g(My)
\]
to the fixed target progression. One can
simultaneously prescribe the label to be one
modulo the [screen product](prime_norm_half_lottery_balls.md)
\(W_0\) through \(2^{22}+1\) by CRT, at a cost
below \(MNW_0\) in target displacement. This is
possible because all factors of \(W_0\) exceed
three. The original displacement from \(T_\circ\)
is at most \(4RM^2+96M^4+4M^2\), taking \(R\)
at the midpoint. Even including
\(MNW_0<2^{174484981}\) this is below
\(2^{2k-65}\) and stays inside the interval.

For either branch and all \(r\), the change
from \(a_0(Mx)\) is less than \(64M^3\).
In this range \(g'\) at the upper root and
at \(My\) is greater than \(R/4\) by the
circle equation and the displacement bounds.
Thus the new upper root differs from \(My\)
by at most \(4(64M^3+MNW_0)/R<M/4\). This
realizes every pair even if the chosen label
must survive the optional screen. Hence the
large-split lower bound applies to a dictionary
of masks that is computed from the common
carry data and used across all these targets.
For one specific large-split label, or for
masks tailored to its remaining digits,
that coverage argument would require more work.

## How far can one real tangent go?

A separate method avoids forming (3). On the
positive upper arc take
\(1\le x\le\lfloor R/(48M)\rfloor-1\) with
\(h=83048174\), so \(0<X\le R/2\) for all
low inputs. Subtract the exact carry and use
\[
 Z_r(x)=\frac{f_e^+(Mx+r)-s-M(D_r+\Lambda_r x)}{4M^2}.
\]
A hit requires an integer \(Z_r(x)\). Conversely
an integer gives the corresponding high value
\(y=D_r+\Lambda_r x+4MZ_r(x)\). The real
curvature satisfies
\[
   |(f_e^+)''|=\frac{12\sqrt3}{R}
                (1-X^2/R^2)^{-3/2},
   \qquad 5/R\le -Z_r''\le24/R .
\]
The same inequalities hold on the small
symmetric control arc. At block center \(x_0\)
take a common tangent of the real root at
\(v=Mx_0\), displacing its argument by \(r\)
and subtracting the exact carry. The resulting
linear function \(U_r\) has slope
\[
              \theta_r=((f_e^+)'(Mx_0)-\Lambda_r)/(4M).
\]
Only one real root and derivative are needed
for all \(r\).

Let \(L=\lceil R^{1/3}\rceil\). Consider an
algorithm using arbitrary affine lower and
upper bounds valid at every integer column of
a piece and emitting every enclosed integer
for final checking. If a single pair of bounds
covers the tile \(x_0-4L,\ldots,x_0+4L\), the
lower affine bound lies below the endpoint chord.
At \(x_0+j,\ 0\le j<L\) that chord lies below
\(Z_r\) by at least
\(5(16L^2-j^2)/(2R)>37/L\). The tangent exceeds
\(Z_r\) by at most \(12L^2/R<13/L\), since
\(|j+r/M|\le L\). The entire interval
\[
                     [U_r-37/L,\ U_r-13/L]                    \tag{6}
\]
is therefore enclosed. This uses the real
curvature after the exact division in (1).

Call a direction bad if
\(\|q\theta_r\|_{\mathbb R/\mathbb Z}\le1/L\)
for some \(1\le q\le L/16\). By (2), the
slope grid at fixed \(q\) has \(M/\gcd(q,M)\)
equally spaced values with uniform multiplicity.
The bad fraction is at most
\[
           1/8+\frac1M\sum_{q\le L/16}2^{\nu_2q}<1/2
\]
at the physical split. For a good direction
Dirichlet approximation gives a reduced \(p/q\)
with \(L/16<q\le L,\ |q\theta_r-p|\le1/L\).
The first \(q\) multiples of \(\theta_r\) have
maximum circular gap at most \(1/q+2/L<18/L\),
by comparison with the rational grid. Whatever
the intercept, one column must therefore enclose
an integer in (6).

There are more than \(R^{2/3}/(2048M)\)
disjoint tiles, using at least \(R/(64M)\)
columns and tile width at most \(17R^{1/3}\)
with slack for rounding. Even if a common
break is free to serve all the low addresses,
\[
  \#\mathrm{breaks}+2\#\mathrm{emissions}/M>2^{27682750}.
\]
With separate breaks charged per address,
the sum of breaks and checks exceeds
\(2^{110730923}\). The estimate covers pointwise
affine envelopes with explicit emissions.

For comparison the latter exponent is attainable
up to polynomial factors. Use blocks of \(L\)
consecutive columns and a tangent at the first
high coordinate. Round its two real coefficients
so the total error over the block including
\(r/M\) is at most \(1/L\). The strip of width
\(14/L\) on either side then suffices. Two
[Euclidean floor sums](pell.py) count the
enclosed integers and bisection lists them.
Relative to the first emitted position any other
one at distance \(q\le L\) needs
\(\|q\theta_r\|\le30/L\) for the true slope.
There is at most one value per column at this
scale and at most two columns per distance.
Averaging over \(r\), the count per address is
bounded by
\[
      1+2\sum_{q\le L}\left(60/L+2^{\nu_2q}/M\right)=O(1)
\]
at the physical ratio \(L\log L\ll M\). This
charges \(O(R^{2/3})\) address-block pairs and
candidate checks on the arc, in addition to
construction and floor-sum costs. Sharing the
real tangent does not remove the individual
carry tests.

## Reusing counts at a new target

### Further protocol for a cheaper transport

The first full replay confirmed the sparse
convolution. Compare the cost of splitting the
slope list in advance until a plain translation
suffices on each part. Allow the parts to be
arbitrary, overlapping and chosen after the
shift is known. Require the move to work on
every line belonging to a part, without relying
on cancellation between lines. Try the sharp
prediction \(2^{\lfloor\eta/2\rfloor}\) parts
for an effective modulus \(H=2^\eta\), including
the free final bit from replacing a square by
its argument. At the previous eight heights and
all eight signed settings per height check every
constructed translation and every triple at
successive low-class refinements. Through height
six also search every affine shift function for
the largest exact agreement set. Compare an
ordinary unit row gap with even gaps, and solve
for the largest physical split permitting one
translation. Compare to the [earlier affine
inverse cover](prime_norm_half_jump.md).

### A common nonlinear shift

Change \(T\) to \(T+Ma\) with \(4\mid a\).
The low \(s\) and slope in (1) stay fixed.
The intercept changes by \(aJ\) where
\(J=(16s+3)^{-1}\bmod N\). The shift can be
read from the slope alone. On one branch use
\(\Lambda=\epsilon+4i,\ \epsilon=1\) or 3. Then
\[
             \ell J(\Lambda)^2=3+4\Lambda^2,\qquad
             J(\Lambda)=11\bmod16                              \tag{7}
\]
defines the appropriate dyadic root. Indeed the
exact low conic at \(r,f(r)\) has derivative
\(-X/(2Y)\). Replacing the derivative by
\(\Lambda\) changes the right side by a multiple
of \(8M\) and preserves \(J\bmod4M\), since the
sum of two roots in the chosen branch has valuation
one. Replacing \(f(r)\) by \(s\) in \(Y\) loses
only multiples of \(16M\). The square in (7)
has the required residue modulo 32 since
\(\ell=31\bmod96\) and \(\Lambda\) is odd.

Put \(J_0=J(\epsilon),\ A=16\epsilon/(\ell J_0)\)
and \(C=3/(\ell(3+4\epsilon^2))\). Expansion gives
\[
 \begin{aligned}
 J(\epsilon+4i)&=J_0+A i+32Q(i),\\
 (J_0+A i)Q(i)+16Q(i)^2&=Ci^2,\\
 Q(i)&=c_0 i^2+16B(i),\qquad c_0=C/J_0\ \text{odd}.
 \end{aligned}                                                \tag{8}
\]
Solving the second line for \(Q\) by iterating
\(Q\leftarrow(Ci^2-AiQ-16Q^2)/J_0\) converges
in the coefficient norm, so \(B\) is an integral
restricted power series.

Shear by \(\epsilon\), fix
\(\rho=(y-\epsilon x)\bmod4\), and set
\(v'=(y-\epsilon x-\rho)/4\bmod M\).
The original lines now have slopes \(i\bmod M\).
The shift in their intercepts is
\(aJ_0/4+(aA/4)i+8aQ(i)\). The first two terms
are a single translation of the plane. Remove
them. For \(g=2^{\nu_2 a}\), the remaining
translation is in multiples of \(8g\). If
\(8g\ge M\) or \(a=0\), it vanishes. Otherwise
work separately on subgrids of stride \(8g\)
in both variables. After removing the fixed
residues of those coordinates a line intersects
the subgrid in a line of slope \(i\bmod H\)
or misses it. The effective shift is
\[
         q(i)=(a/g)Q(i)\pmod H,\qquad
         H=M/(8g)=2^\eta .
\]
Write \(q(i)=ci^2+16B_1(i)\) with \(c\) odd
in the rest of this section. This \(c\) denotes
the quadratic coefficient, separate from the
interpolation stride.

### Exactly how many ordinary translations?

The smallest number of parts covering the
directions on which \(q\) can be replaced by
an affine shift is
\[
                         2^{\lfloor\eta/2\rfloor}.            \tag{9}
\]
Take \(j=\lfloor\eta/2\rfloor\) and the classes
modulo \(2^j\). On each class the secant on
two consecutive members has integral slope.
The error has the two linear factors at these
members times an integral divided difference,
so has valuation at least \(2j+1\).

For the lower bound the second divided difference
on any three distinct inputs is odd by (8).
If an affine function agrees on the three
inputs, the Vandermonde determinant has valuation
at least \(\eta\) plus the minimum valuation
of a pair difference, by subtracting that
function. With pair valuations \(s,s,t\)
in increasing order, this implies \(s+t\ge\eta\).
The same condition results for the original
unscaled displacement by subtracting an arbitrary
affine function modulo \(M\), then removing
the factor \(8g\) from the determinant.

In any agreement set take a pair with minimum
valuation \(s\). If \(s\ge\eta/2\) all inputs
are in one class modulo \(2^s\). Otherwise
every input belongs to one of the two endpoint
classes modulo \(2^{\eta-s}\), containing at most
\(2^{s+1}\) residues in total modulo \(H\).
In either case the fraction covered is at most
\(2^{-\lfloor\eta/2\rfloor}\). Sets of size one
or two obey the same bound. This proves (9)
even for input-dependent overlapping parts, as
long as each translation must carry its member
lines individually.

### An exact convolution on arbitrary line counts

One can also apply the shift directly to the
sum of the integer line counts, with no list of
the contributing slopes. Use convolution with
\(K(x,y)\) acting by \(P(X-x,Y-y)\). It suffices
and is necessary for arbitrary sums of lines that
\[
            \sum_{y-ix=d}K(x,y)=[d=q(i)]                      \tag{10}
\]
for every \(i,d\bmod H\). The brackets on the
right denote equality in the residue ring.
For each \(W=2^j\le H\) let \(K_j\) be the
pushdown by summing congruent entries modulo
\(W\). It must solve (10) at that level. Write
\[
 A_j(x,y)=\#\{i\bmod W:q(i)+xi=y\bmod W\},\qquad
 B_j=A_j-A_{j-1}
\]
with the smaller count repeated periodically.

For an odd vertical Fourier frequency \(v\)
the projection equations give all horizontal
frequencies, since \(-iv\) runs through the
whole ring. Fourier inversion on just those
frequencies forces
\[
     \frac{K_j(x,y)-K_j(x,y+W/2)}2=\frac{B_j(x,y)}W .          \tag{11}
\]
Indeed the odd character sum at \(d\) is
\(W[d=0\bmod W]-(W/2)[d=0\bmod W/2]\), and
the latter count repeats twice over the \(W\)
slopes. All even vertical projection frequencies
are exactly the equations at the previous level.
Consequently (11) and the correct pushdown
suffice.

There is a sparse formula for (11). For
\(j\ge2\) and odd \(x\) all roots lift uniquely
from the level below and \(B_j=0\). For even
\(x\), \(q'/2=ci+8B_1'(i)\) is an isometry.
Solve \(q'(i_*)/2=-x/2\) and set
\(Y_*(x)=q(i_*)+xi_*\). Taylor expansion at this
center gives
\[
     q(i_*+t)+x(i_*+t)=Y_*+t^2(c+16B_x(t))
\]
with integral restricted \(B_x\). The substitution
\(t\mapsto t\sqrt{1+16B_x(t)/c}\), taking the
root one modulo eight, is an isometry. To check
this, the root is one plus eight times an
integral restricted series by the binomial
expansion. Thus \(B_j\) is the difference of
ordinary square-root counts at
\(z=(y-Y_*)/c\). Its nonzero entries for each
even \(x\) are

| Level | \(z\) in the indicated order | Values |
|---|---|---|
| \(j=2r\) | \(0,W/4,W/2,3W/4\) | \(2^{r-1}(1,1,-1,-1)\) |
| \(j=2r+1\ge3\) | \(W/8,5W/8\) | \(2^r(1,-1)\) |

Check widths four and eight directly. At
\(j\ge4\) odd square targets have the same
count as at the preceding level, and even
targets require divisibility by four. For
these the difference is twice that for \(z/4\)
two levels earlier.

Take \(K_1\) a unit mass at \((1,0)\).
At width four put \(+1/2\) where \(x=0,B_2=1\),
\(-1/2\) where \(x=2,B_2=-1\), and \(+1/2\)
at \((1,0),(1,2)\), zero elsewhere. This
pushes down correctly since the two even
columns cancel at each parity. For \(j\ge3\)
take
\[
 K_j(x,y)=B_j(x,y)/W+
        \tfrac12[x<W/2]K_{j-1}(x\bmod W/2,y\bmod W/2).
\]
The first term has zero pushdown and satisfies
(11). The second has the prescribed pushdown
and zero odd vertical frequencies. There are
at most \(2W\) new nonzeros at a level and
at most two copies of each old one, giving
support \(O(H\log H)\). The table and isometric
lift construct the sparse entries without
enumerating the full plane. The replay also
makes the dense counts at small widths as a
separate check.

### What the convolution must pay

At an odd level \(j\ge3\), (11) forces at
least one nonzero for every even \(x\) in the
set \(\nu_2(y-Y_*(x))=j-3\). When \(x\) changes
by a multiple of \(2^j\), the critical input
changes by a multiple of \(2^{j-1}\). Taylor
expansion at the critical point preserves
\(Y_*\bmod2^j\). This valuation condition
persists through all later lifts. At each
higher level the table gives zero difference
on this set. A nonzero pushed-down entry
therefore needs at least two nonzero lifts,
as the vertical half-pairs are equal. Each
odd level forces at least \(H/2\) final entries
and these sets are disjoint. The lower bound
\[
             \frac H2\left\lfloor\frac{\eta-1}{2}\right\rfloor
\]
gives the matching order of growth.

At odd \(x\), every vertical half-pair at
levels \(j\ge2\) is equal. After multiplying
by a common integer denominator \(D\), each
pushdown at odd \(x\) thus earns a factor two.
Equation (11) at level one forces
\(K_1(1,0)-K_1(1,1)=1\), even if other entries
differ from the particular construction.
Therefore \(H/2\mid D\). The construction
achieves \(H/2\), by induction from width four
and the table for \(B_j\).

Parity alone can lose information. For arbitrary
input line masks in an effective plane with
\(H\ge4\), work modulo \(u^H\) as earlier.
The input row
\[
 u^{H-3}(z^x+1)(z^x+z)
   =u^{H-3}(z^{2x}+u z^x+z)
\]
vanishes for every \(x\), since one factor
has order at least two and the other at least
one. At \(x=0\) after transport its value is
\(u^{H-3}(z^{q(2)}+u z^{q(1)}+z)=u^{H-1}\ne0\),
using \(q(2)=0\bmod4\) and \(q(1)\) odd.
The empty input would stay empty. This
counterexample is for arbitrary line sums
given only the subgrid parity. It leaves the
particular conic intercept promise open.

### Physical comparison

For \(b=d-4\), a row gap \(u\ne0\), and odd
packet slope, the change of target is \(2^b\)
times the product of that slope and \(u\).
All 32,767 turns of a row already share (1)
since \(MN\mid 2^{2k-59}\). The effective
exponent between rows is
\[
                 \eta=\max(0,2h-b-3-\nu_2 u).
\]
At \(h=83048174\) an odd gap gives 55,365,348
and 330 at the two plans. The ordinary translation
counts are \(2^{27682674}\) and \(2^{165}\).
All 1,024 rows have gaps of valuation at most
nine for unequal rows. Directly moving a label
to another row by the universal convolution
requires, even at the smaller odd-gap width,
at least \(164\cdot2^{329}>2^{336}\) support
entries. One bit per entry at 320 decimal GB/s
takes over \(2^{270}\) years. This prices explicit
use of the kernel, before coefficient arithmetic,
reading the original count plane, checking the
real bounds and resolving the residual.

There is a constructive alternative at a smaller
split. A single translation per branch works
whenever \(\eta\le1\). For all rows at once
the largest such \(h\) is **55,365,500** or
**83,048,009**, respectively. The latter gives
up 165 low bits from the proposed split, enlarging
the range of high columns by \(2^{165}\).
Equation (9) proves sharpness for translating
the member lines. Neither comparison rules out
evaluating a requested small set of entries by
using the intercept formula directly.

## Reproduction and results

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_carries.py
~~~

The [seed-173 replay](prime_norm_half_lottery_carries.py)
uses exact integers for the finite calculations
and the physical threshold brackets. The displayed
decimal logarithms serve only to summarize the
integer brackets.

* There were 109 distinct labels and 150 signed
  sites, with 44 odd labels. At all six splits
  the reconstructed site sets agreed with direct
  enumeration on both branches, and every total
  agreed with independent positive norm counts.
  The same labels are reused across depths.

| \(h\) | High columns | Shared bins | First-carry candidates | Sites lost omitting \(6M\) | Wrong parities if stopping at the carry |
|---:|---:|---:|---:|---:|---:|
| 1 | 5,061 | 13,739 | 3,502 | 81 | 46 |
| 2 | 2,644 | 7,710 | 1,912 | 59 | 26 |
| 3 | 1,381 | 4,132 | 1,032 | 44 | 18 |
| 4 | 795 | 2,175 | 601 | 49 | 17 |
| 5 | 502 | 1,150 | 313 | 38 | 13 |
| 6 | 341 | 614 | 201 | 34 | 13 |

* All 27,300 interpolation column checks and
  1,310,400 plane entries matched. Each shorter
  universal interpolation failed at the specified
  next monomial. For \(h=6\) the combined
  representation uses 40 directions in place
  of 128. Over five targets its masks contained
  **25,564 set bits** versus 640 original impulses.
  The two separate branch representations used
  24 directions each and 30,760 set bits together.
  The reduced direction count can increase total
  materialized data.
* Among 50,960 classes and 216,960 intercept checks,
  3,382 classes had collisions and all satisfied
  the predicted congruence. The 540 small greedy
  checks passed. In the 660 larger tests the
  order budget allowed 50 isolations, all with
  the exact predicted nonzero coefficient and
  all needing positive extra order beyond the
  product valuation. In the remaining 610 tests
  the sufficient order or degree condition failed.
  They give no isolation assertion.
* All 21,824 single-label pairs and 5,440 pairs
  with a varying label passed the real extrema
  check on both branches. In the smaller-radius
  countercontrol 34,142 columns across two
  branches left 11,449 missing cells summed
  across the two planes, including the predicted
  origin in both. On the shared tangent control,
  \(L=646\) and 1,898 of 2,048 directions passed
  the spacing test. Every passing direction
  forced an integer. All addresses together
  forced 49,491 emissions in (6). The 67 direct
  column sums agreed with the floor-sum results.
* All 130,560 line translations between actual
  target pairs matched. The reduced convolution
  used 1, 6, 17, 60, 135, 364, 791 and 1,964
  nonzeros at widths 2 through 256 by doubling.
  The 931,712 frequency-difference entries agreed
  with the shifted square counts. All 4,080
  projected kernels were exact delta functions,
  and every constructed common denominator after
  reduction was \(H/2\). All 56 parity-loss
  examples gave the predicted nonzero word.
  The 360 translated parts, 43,680 exhaustive
  affine choices, 24,608 second differences and
  352 power-of-two reductions agreed with (9).
* Two prime-researchers supplied the independent
  arc, direction and translation calculations
  and checked the refined minimum-order argument
  and kernel recurrence. Five timed low-priority
  local runs used **12.78 M4 CPU seconds**, 14.55
  summed wall seconds and 67,731,456 bytes peak
  RSS. The final full replay took 3.89 CPU and
  4.10 wall seconds. No GPU, cloud computation
  or large search.

## Decision and next experiment

Keep the [two-packet law](prime_norm_half_lottery_runs.md)
with independent uniform starts and slopes,
1,024 rows of 32,767 distinct positions per
packet, zero prior exclusions and the [optional
screen](prime_norm_half_lottery_sharing.md).
The latter requires prime generation through
\(2^{22}+1\), reductions, 2,048 starts per
prime and the strikes. Under Dirichlet GRH
the counts of eligible prime anchors per
position at fixed slope exceed \(2^{221461753}\)
and \(2^{166096735}\). The conditional success
floors .52667404 and .52470821 require exact
bitmap acquisition within the annual budget.
They do not assume independence within a packet.

Charge 110,730,897 or 83,048,388 input bytes at
16–80 seconds per 41,524,201 bytes rounded up,
10,800 seconds of setup, four .001-second
actions per position, the reusable 4,194,176-byte
bitmap, selection, output, 75 reserve days,
one deterministic proof and its independent
signed replay. Each proof path needs 553,654,609
or 498,289,591 squares and 996,578,221 or
830,483,167 linear operations at .0066899224
and 0–.001 T4 seconds respectively. The
remaining 15,375,589–17,368,916 or
16,448,608–18,109,703 seconds must cover all
acquisition including generation, preprocessing,
rounding, screening, residuals, memory, retries
and handoffs. No method above produces those
bitmaps in budget. There is no measured prime
enrichment. The [direct model](prime_near_precision.md)
still projects **139,017–159,354 years for 50%**
on one M4 thread and one T4 at pilot prices and
independent final survivors.

The December 20 [EFF award listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
check in the [preceding entry](prime_norm_half_lottery_balls.md)
applies. No qualifying discovery.

**Next experiment.** Contract the signed sum
over one real high-column interval **before**
representing the pointwise carry plane. Use
the largest split allowing a single translation
per branch. Pair endpoints of intervals of
constant rounded height. At the next precision,
test whether the two child contributions have
a difference formula on those endpoints after
all carries and wraps, and whether the aggregate
can be propagated without recovering individual
low addresses. Seek counterexamples with equal
first-carry counts and different
exact signed parities. Charge the number of
distinct endpoints and the work of finding them.
