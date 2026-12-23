# Odd-prime neighbors on a normalized ternary shell

## Protocol · 2026-12-19

Use the [ordinary plan](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
and the unique even ternary lattice of determinant ten.
For \(y\) even, transfer the full signed shell to \(py\),
\(p\) an odd prime other than five. Seek one integral
similitude per isotropic line modulo \(p\), each mapping
the normalized sign choices to themselves. Predict a
correction on the common-coordinate branch with one
coefficient when \(p\nmid y\), another at repeated primes.
Preserve the full integer vector count before taking any
parity or selecting offsets.

Construct the matrices by matching two roots and their
orthogonal complement for \(p=3,7,11,13\) then \(17,19,23,31\).
Check the complete output vector histogram against
direct enumeration for centers twice each odd integer
through nine and their doubles, plus repeated factors.
Retain signed dyadic classes, a selector at five and a
toy strike mask. Compare all counts with the independent
binary theta interpretation or ordinary divisor bits.
Include both classes of two and of minus ten at \(p\).
Test omitting the common-coordinate correction, omitting
the normalization and using only the branch for \(p\nmid y\).
Reject each exact assertion at the first discrepancy.
Use only small low-priority local replays.

## One sign choice per matrix

Use \(v=(z,x,w)\) and the lattice
\[
 L=\{v\in\mathbb Z^3:x=w\bmod4,\ z=x\bmod2\},\qquad
 Q(v)=(2z^2+x^2+5w^2)/8 .
\]
Write \(B\) for the pairing with \(B(v,v)=2Q(v)\).
In the basis \(e_1=(1,1,1),e_2=(2,0,0),e_3=(1,-3,1)\)
its Gram matrix is
\[
                 G=\begin{pmatrix}2&1&1\\1&2&1\\1&1&4\end{pmatrix}.
\]
By the [determinant-ten argument](quadratic_line_radius_strip_singular_grid_cmspinclass.md)
this is the unique positive even ternary lattice of
determinant ten. Its automorphism group has order twelve.

For even \(y>0\) let \(S_y\) be the counting measure on
\[
   Q(v)=y^2/4,\qquad z=x=1\bmod4,\quad v\in L .
\]
At each signed \(x=1\bmod4\) all solutions of
\(2z^2+5w^2=2y^2-x^2\) have \(w,z\) odd by reduction
modulo eight. Of each four sign choices of the two
nonzero coordinates one occurs in \(S_y\). Thus
a test on \(x\) with the five selector and any further
strike mask gives exactly the desired representation
count before parity. In particular the [ordinary seed](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md)
equates this parity with \(\tau(2y^2-x^2)/2\bmod2\)
on selected labels.

The radical of \(B\bmod2\) is spanned in lattice
coordinates by \((1,1,1)\) with \(Q=1\bmod2\).
Each nonzero class of the two-dimensional quotient
has a unique lift of either prescribed quadratic value.
The three lifts with value one are reductions of the
three root axes \(e_1,e_2,e_1-e_2\). Their reflections
act as the transpositions on those axes modulo two.
Hence every isometry modulo two comes from the
automorphism group, with kernel exactly \(\{\pm I\}\).

Let \(A:L\to L\) be an integral similitude with
\(Q(Av)=m^2Q(v)\) for odd \(m\). Precompose with a
lattice automorphism to make \(A=I\bmod2L\).
This preserves \(z\bmod2\) and \((x-z)/2\bmod2\).
Thus on input from \(S_y\) the output coordinates
\(z',x'\) are odd and equal modulo four. Moreover,
the input is a **single class** modulo \(2L\) for
each parity of \(y/2\). Indeed the two linear tests
\(z=1\bmod2,\ (x-z)/2=0\bmod2\) leave the classes
of \((1,1,1)\) and \((1,5,1)\) in physical coordinates,
with \(Q=1,4\) respectively. Since \(A-I\) maps \(2L\)
into \(4L\), the change of \(x\bmod4\) is constant
on that class. Choose the remaining global sign to
give \(x'=z'=1\bmod4\). This normalization is preserved
by products of matrices for the same parity of \(y/2\).
For a scalar \(m\) the choice is
\(\widehat m=(-1)^{(m-1)/2}m\).

## Odd-prime transfer

Let \(p\) be a prime away from ten. The nonsingular
ternary space over \(\mathbb F_p\) has \(p+1\) isotropic
lines. For each line \(\ell\) choose a nonzero lift \(h\)
with \(Q(h)=0\bmod p^2\), possible by the nonzero
derivative. Form
\[
 H_\ell=\mathbb Z h+p\{v\in L:B(h,v)=0\bmod p\}.
\]
Its index in \(L\) is \(p^3\). Indeed the perpendicular
condition costs \(p\), scaling by \(p\) costs \(p^3\)
and adjoining \(h\) returns a factor \(p\).
All pairings on \(H_\ell\) are multiples of \(p^2\),
and \(Q(H_\ell)\subset p^2\mathbb Z\).
So \(H_\ell/p\) is even integral with determinant ten
and isometric to \(L\). This gives a unique normalized
matrix \(M_\ell\) with image \(H_\ell\), multiplier
\(p\), meaning the norm is multiplied by \(p^2\).
For a measure \(\mu\) write \(A\mu\) for its image
under \(v\mapsto Av\).

A vector on \(S_{py}\) nonzero modulo \(p\) lies in
exactly one \(H_\ell\). Its reduction fixes the line,
and writing it as \(a h+p v\) with \(p\nmid a\)
forces \(B(h,v)=0\bmod p\) by its norm. Any preimage
under \(M_\ell\) is normalized: it has the correct
class modulo \(2L\), and the change modulo four on
that class is zero. For a multiple \(\widehat p v\)
with \(v\in S_y\) the count is the number of isotropic
lines perpendicular to \(v\bmod p\). It is

* \(1+\left(\frac{-5}{p}\right)\) if \(p\nmid y\),
  by the discriminant of the perpendicular plane,
  since \(-\det G\cdot B(v,v)=-5y^2\),
* one if \(p\mid y,\ v\ne0\bmod p\), since the
  plane is tangent to the conic,
* \(p+1\) if \(v=0\bmod p\).

Consequently the integer identity is
\[
 \boxed{\displaystyle
 S_{py}=\sum_\ell M_\ell S_y
        -[p\nmid y]\left(\frac{-5}{p}\right)\widehat p S_y
        -[p\mid y]\,p\, (p^2 I) S_{y/p}.}                       \tag{1}
\]
In the middle term \(\widehat p\) acts as a signed
scalar on coordinates. In the last term the outside
\(p\) is multiplicity. This is an equality before
choosing any test function. Apply the desired signed
dyadic class, selection at five and the actual mask
at the **output** center to all terms. A struck position
at the input need not be struck after a matrix mixes
the three variables. At a new prime the modulo-two
formula has \(p+1\) matrix branches and a scalar
branch. At a repeated prime use the smaller center in
the last term instead. The odd part of a production
center is prime to five.

### Matrix generation and price

For small test primes take the images \(a,b\) of the
first two basis vectors of squared length \(2p^2\)
and pairing \(p^2\). Use their prescribed reductions
modulo two and fix the sign of \(a\) temporarily.
The possible third columns in physical coordinates are
\[
 c=(a+b)/3\ \pm\ (5/(3p))\,\operatorname{diag}(2,1,5)^{-1}
                                     (a\times b).
\]
The normal component is obtained by applying the
similitude to the original perpendicular vector.
Keep integral lattice columns with the required
reduction and rank one modulo \(p\). The rank-one
image line and the norm force the image inside
\(H_\ell\), with equality by determinant. This
enumeration is only for the finite check.

Even given all matrices for free, iterating (1)
as a tree of individual branches would be too costly
for the production odd part. The [row calculation](quadratic_line_radius_strip_singular_grid_cmspinoddrows.md)
counts the terms surviving exact cancellation of
coincident \(x\) functionals. It also gives a way to
define those rows without the factors of the center.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.py)
matched 86 full vector transfers, 12 with repeated
primes. There were 11,052 mapped points and 11,064
output points after integer corrections. Omitting the
correction changed 468 vector bits. Using the new-prime
rule at repeated primes changed 160. Using the temporary
orientation changed 9,598 vector bits. For the dyadic
residue depths 2, 3, 5, 8 and strike cutoffs 1, 7, 17,
all 18,524 selected label comparisons and 10,473 occupied
bins matched by parity. Timed **.99 M4 CPU seconds**,
1.01 wall, peak RSS 23,642,112 bytes. No target powers
or accelerator.
