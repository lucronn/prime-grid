# A four-class orientation for the signed grid

## Protocol · 2026-12-19

On the [banded draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
test a multiplicative label across different
[tangent modules](quadratic_line_radius_strip_singular_grid_cmspinoddeisfiber.md).
Use the residue of \(\gamma/\bar\gamma\) modulo roots
of unity at one extra binary digit. Predict that one
Frobenius square of its binary group ring coarsens
one full digit, and that coarsening to modulus four
retains the exact parity of each selected grid or
descendant. Try losing one more digit and using the
original precision instead of the extra one for the
full low-tuple tag.

Enumerate all norm-one units through modulus 32
and the two low targets from \(x,y=(1,2),(5,4)\).
Check the labels, conjugation, loss of resolution
and every square fiber. At \((K,d,s,b)=(7,4,3,1)\)
and \((8,3,4,2)\) use every input of the tiny grid
test. Compare full integer lifts up to the six rotations
against the reflected coefficient and an independent
local ideal product on each selected signed position.
On supports over \(5,7,31,73\) compare the entire
residue polynomial before coarsening. Include common
content, vanishing sums and nonzero oriented bits.
Test every tag prefix in the grid. Reject an identity
on one discrepancy. Price both full residue storage
and the remaining target extraction. Use tiny local
arithmetic on one low-priority core.

## Result

On each grid sum the ideals of the CM field above
the selected signed positions, **before** identifying
conjugates. Record one multiplicative label per ideal.
There is an exact four-to-one coarsening of the label
group at each binary step down to modulus four. It
preserves the answer even when it identifies terms
from different tangent modules. At four the entire
sum is either zero or \(X+X^3\) in
\(\mathbb F_2[X]/(X^4-1)\). Its coefficient of \(X\)
is the required parity. One further squaring always
erases the answer.

The four-class series can be built directly from a
product over ideals without enumerating low tuples.
The new input needed in that description is a
prime-ideal series on the exact high targets. The
coarsening gives no inexpensive way to obtain that
series. In particular no production saving has been
demonstrated.

## A ray label and its exact loss of precision

Use \(R=\mathbb Z[\pi]\), \(\pi=\sqrt2,\ \epsilon=1+\pi\)
and \(\mathcal O=R[\omega]\) with
\(\omega^2+\omega+1=0\), and bar fixing \(R\).
Write \(Q(\gamma)=\gamma\bar\gamma\). For a power
of two \(n\ge2\) take
\[
 U_n=\{z\in(\mathcal O/n)^\times:Q(z)=1\},\qquad
 G_n=U_n/\operatorname{im}(\mu_6).
\]
Every integral \(\mathcal O\)-ideal \(\mathfrak A\)
prime to two has the label
\[
           t_n(\mathfrak A)=[\gamma/\bar\gamma]\in G_n,
                    \qquad \mathfrak A=(\gamma).
\]
The [integral norm proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
gives class number one. Replacing \(\gamma\) by a unit
multiple changes the ratio by a relative norm-one
unit, hence a sixth root. Thus the label multiplies
under ideal multiplication, and conjugation inverts it.

The relative norm has \(3n^2/2\) elements in each
unit fiber. Modulo two, the ring is
\(\mathbb F_4[\pi]/(\pi^2)\). The norm of
\(1+\pi a\) is \(1+\pi(a+\bar a)\) and the unit
constant has norm one. There are six choices for
each target. Each doubling lifts a unit solution
by multiplication by \(1+n b\) with \(b\bmod2\).
The relative trace onto \(R/2\) has kernel of size
four, giving four lifts per target. Hence \(G_2\)
has order two and \(|G_n|=n^2/4\) for \(n\ge4\).

For \(n=2m,\ m\ge4\) the kernel of squaring on
\(G_n\) is **exactly** the kernel of reduction to
\(G_m\). Indeed if \(z^2\) is a sixth root, adjust
by a cube root so \(z^2=\pm1\bmod n\). The negative
case is already impossible modulo four. Otherwise
writing \(z=1+\pi w\) would give
\(1+\pi w+w^2=0\bmod2\), forcing \(w=1\bmod\pi\)
and then a nonzero \(\pi\)-coefficient modulo two.
For the positive case the two valuations of \(z\pm1\)
sum to at least \(v_\pi(n)>4\). The smaller is two,
so \(z=\pm1\bmod m\). Conversely squaring any lift
of one modulo \(m\) gives one modulo \(2m\). In
particular there is an injection \(G_m\to G_{2m}\)
given by squaring any lift.

For the signed grid \(Q(\gamma)=\alpha=\epsilon(x+y\pi)\)
is fixed modulo \(2m\) provided the two strides are
divisible by \(2m\). If \(Q(\gamma')\) has the same
residue, then \(z=\gamma'/\gamma\) belongs to
\(U_{2m}\) and the ratio of their labels is \([z]^2\).
Thus the label at \(2m\) distinguishes **exactly** the
prefixes modulo \(m\) up to the six rotations. Each
prefix lifts to the given relative target modulo
\(2m\) by the trace calculation. There are \(m^2/4\)
such prefix classes for \(m\ge4\).

At modulus four the group is cyclic. A lift of the
nonidentity in \(G_2\) can be normalized to
\(z=1+\pi\bmod2\). Its square is \(3+2\pi\bmod4\),
which is neither \(1\) nor \(-1\) and cannot be
another sixth root by reduction modulo \(\pi\).
Choose either generator \(X\) of \(G_4\). More
generally the label of an ideal is odd in \(G_4\)
precisely when its absolute norm is seven modulo
eight. Normalize its generator modulo two to
\(1+\pi a\) by a cube root. Both \(Q(\gamma)\)
and \(\gamma/\bar\gamma\) then reduce to
\(1+\pi(a+\bar a)\). A real unit \(u+v\pi\) with
odd \(u\) has norm \(u^2-2v^2=1\) or \(7\bmod8\)
according as \(v\) is even or odd.

## Exact parity of a grid

Take any desired subset \(\mathcal S\) of the grid
positions, including any row and address masks used
during descent. Require \(N=2y^2-x^2>0\) and
\(3\nmid x\) as in the full law. Put
\(I=(x+y\pi)=(\alpha)\), and use the binary group sum
\[
 \Theta_n(\mathcal S)=\sum_{(x,y)\in\mathcal S}
       \sum_{\operatorname{Norm}_{\mathcal O/R}(\mathfrak A)=I}
                t_n(\mathfrak A)\quad\in\mathbb F_2[G_n].
\]
Count positions with multiplicity even when their
ideals agree. By the norm proof, choosing a generator
of relative norm exactly \(\alpha\) accounts for
the six rotations. The remaining conjugation acts
freely since \(N=7\bmod8\). Each conjugate pair
has opposite odd labels at four, contributing
\(J=X+X^3\). This chooses one orientation regardless
of which odd generator was called \(X\), in place
of the two sign choices of the reflected theta
product. With \(T(x,y)\) the integer coefficient of
that product,
\[
          \Theta_4(\mathcal S)
                    =J\sum_{\mathcal S}T(x,y)\pmod2 .
\]
In characteristic two squaring pushes a group sum
along the square map. By the injection above,
\(\Theta_{2m}(\mathcal S)^{m/2}\) is exactly the
image of this last expression. Its next square is
zero since \(J^2=0\). This coarsening concerns
**fully validated integer lifts**. The same group
operation on all locally feasible residues has no
information about the high target.

## The four-class Euler product

Use formal symbols \(U_I\) for integral \(R\)-ideals
prime to six with \(U_IU_H=U_{IH}\). All sums below
are coefficientwise finite by ideal factorization.
Write \(F_n(I)\) for the inner sum defining \(\Theta_n\).
At a split base prime \(\mathfrak q\) let \(t\) be the
label above it on one side. Then
\[
 F_n(\mathfrak q^e)=\sum_{a=0}^e t^{2a-e},\qquad
 \sum_{e\ge0}F_n(\mathfrak q^e)z^e
        =\frac1{1+(t+t^{-1})z+z^2}.
\]
At an inert base prime only even powers occur and
the unique ideal has real generator. The series is
\(1/(1+z^2)\). At modulus four the nonzero case of
\(t+t^{-1}\) is \(J\), precisely for
\(\mathrm N\mathfrak q=7\bmod24\). Indeed splitting
requires norm one modulo three and odd orientation
requires norm seven modulo eight. The prime three is
absent on these grids. Since \(J^2=0\), multiplying
all local factors gives
\[
 \boxed{\displaystyle
  \sum_I F_4(I)U_I
     =\left(\sum_H U_{H^2}\right)
       \left(1+J\!\!\sum_{\mathrm N\mathfrak q=7\bmod24}
              \frac{U_{\mathfrak q}}{1+U_{\mathfrak q}^2}\right).}
\]
The index \(\mathfrak q\) runs over prime ideals.
No high-digit torus index remains. A nonzero selected
coefficient requires a unique odd exponent \(e\),
on such a prime ideal, with \((e+1)/2\) odd. This is
exactly the [complementary divisor bit](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md)
on selected slots, including common content. Indeed
the complementary ideals have opposite norm classes
modulo eight, and \(\mathrm N I=1\bmod3\) forces a
sole odd-exponent prime to have norm one modulo three.
The earlier [partial conjugation](quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle.md)
used specified odd valuation conditions for its
cancellations. The present product contracts all
such contributions symbolically. It needs the
corresponding prime-ideal or divisor coefficients
to extract the answer.

## Cost of the remaining input

At \(l=49966882,\ m=2^l\) even one bit per feasible
prefix tag before conjugation costs \(2^{99933762}\)
bits. The four-class formula permits working directly
at four. It needs the coefficient at each required
ideal or an aggregate extraction on the entire mask.
The indices in the product multiply as ideals, while
the two masks are on **additive** coordinates of their
generators. The formula supplies no conversion of the
high-address extraction into a fixed-cost operation.

For example, a literal table of prime factors through
the credited norm range must already include more
than \(2^{221490616}\) rational primes under the
[same GRH supply bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Every one is seven modulo 24 and splits in \(R\).
Going position by position instead also has a cost.
Use band count \(B=2^b,\ q=2^s\). A row has an open
index interval of length \(2\sqrt2 q y_j/T\). The
two permitted residues at three leave at least
\(4\sqrt2 q y_j/(3T)-2\) indices. The grid therefore
has at least
\[
        \frac{4\sqrt2}{3}qB\left(\frac58-\frac3{8B}\right)-2B
\]
positions before any optional strike. With equal
pricing per call, the per-position allowances follow from the
[one-year grid budgets](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md),
including proof, independent replay and applicable
late-screen reserves.

| Read | Positions per root, lower | Upper seconds per root | Time per position if visited separately, upper |
|---|---:|---:|---:|
| Parity at \(s=14,b=3\) | 142,000 | 7,518 | 53 ms |
| Bitmap at \(s=17,b=5\) | 4,840,000 | 58,756 | 12.2 ms |
| Bitmap and strike at \(s=19,b=5\) | 19,360,000 | 62,078 | 3.21 ms |

All setup, acquisition and retries must also fit in
these times. The last row averages over inputs to
the preliminary strike. These are conditional price
targets for literal visits. The effect of a genuinely
shared extraction across different ideals remains open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisray.py
~~~

The [independent counts](quadratic_line_radius_strip_singular_grid_cmspinoddeisray.py)
gave \(4,16,64,256\) classes at moduli \(4,8,16,32\)
with \(2,4,16,64\) distinct squares. At moduli
8, 16 and 32 both target fibers had 4, 16 and 64
distinct prefix tags. Omitting the extra digit gave
only 2, 4 and 16.

Across 48 grids the direct enumeration gave 6,278
ideals over 2,696 selected signed positions, including
241 positions of nontrivial content. The reflected
coefficients and local parity formula agreed everywhere.
The full \(G_{16}\) product matched all 50 cases on
the seven tested base primes, including 45 with a
repeated rational prime. Across 9,494 tree nodes
containing a selected position, 3,090 nonempty
polynomials vanished when coarsened to four. All
4,041 odd answers survived that step and were lost
on one further squaring. This validates the arithmetic
at small size. The high-target extraction has no
production or independent timing evidence.

One low-priority run used **.18 M4 CPU seconds**,
.19 wall and 24,920,064 bytes peak RSS. No fitted
ranking, production powers, GPU or cloud work.
