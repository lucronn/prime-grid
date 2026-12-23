# Four simultaneous dyadic children of a relative norm class

## Protocol · 2026-12-19

Use the [affine completion](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
on the [unmasked shell](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Take a fixed full signed target \((x,y)\) and a parent with
low modulus \(m=2^l\), \(l\ge2\). Test whether all four
children at modulus \(2m\) can share a single basis and
one high residual. Keep the low-word carries and the
extra bit of the absolute norm. Predict that the exact
child union in parent lift coordinates has two affine
pieces with different homogeneous lattices. Try to
replace it by one, or cancel the pair sums modulo two.

For \(l=2,3\), then \(4,5\), use \(D=4m^2,\ T=2D\),
\(y=D/2+2\) and the two signed targets \(x=D/2-3\)
and \(x=-D/2-3\). Both have \(2y^2-x^2=D-1\bmod 2D\)
and are legal at the same start with stride \(D\).
Compare against fresh two-row solves and direct evaluation
of both coordinates on all 64 quotient classes per tested
parent. Require equal child kernels, exactly four accepted
classes, the two pair identities and the predicted order
of the mixed carry. Count failures of dropping that carry
or the absolute norm correction. Search for an odd exact
weight within a parent by a separate sum of two binary
forms at the indicated heights. Reject any identity on
one discrepancy. These are exact arithmetic controls,
with no fitted ranking, accelerator or production powers.

## A common basis and four origins

Write \(\pi=\sqrt2,\ \epsilon=1+\pi,\ \delta=1+2\omega\)
and use the integral coordinates \(1,\omega,\epsilon,\epsilon\omega\)
of the [norm model](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
Put \(Q(z)=z\bar z/\epsilon\), identified with the pair
\((x(z),y(z))\) in \(1,\pi\). Write \(J_z v=Q(z+v)-Q(z)-Q(v)\).
At the full signed target \(p=(x,y)\), \(x=1\bmod4\)
and \(y\) is even. For a parent residue \(r\in[0,m)^4\)
with \(Q(r)=p\bmod m\), use
\[
 c=(p-Q(r))/m,\quad P=\ker(J_r\bmod m),\quad J_ra=c\bmod m .
\]
All lifts through precision \(m^2\) have the form
\(\gamma=r+mt,\ t\in a+P\). The two rows have an odd
minor. Equivalently \(r\) is a unit at \(\pi\) and
the relative trace is onto, since \(\operatorname{Tr}(-\omega)=1\).

Write \(b=t\bmod2\) in the binary box, \(r_b=r+mb\)
and \(s=(t-b)/2\). The four binary choices solve
\(J_rb=c\bmod2\). At precision \(4m^2\) the exact
condition on \(s\) is
\[
          J_{r_b}s=(c-J_rb-mQ(b))/2\bmod 2m.               \tag{1}
\]
For any other choice \(b'\), \(b'-b\equiv r z\bmod2\)
for some \(z\in\mathbb Z[\pi]/2\). Indeed the trace kernel
is \(\delta\mathbb Z[\pi]\) modulo each power of two,
and \(\delta=1\bmod2\). Consequently
\(r_{b'}=(1+mz)r_b\bmod 2m\). Multiplication by this
real unit just changes the row coordinates. Thus all
four (1) share **one** lattice \(L=\ker(J_{r_b}\bmod2m)\).

Choose the right inverse \(S\) of \(J_r\bmod4\)
supported on the two pivot coordinates. Take each
output in the box modulo four. Double the two pivot
periods \(me_i\) of the parent graph. For each other
column \(k\) of that graph take
\[
             k'=k-m S(J_rk/m+J_a k)\pmod {2m}.
\]
This vector belongs to \(L\), by using \(b=a\bmod2\).
Its free coordinates are unchanged. The resulting
graph has index \((2m)^2\), so it is the full child
basis. This update only needs the next carry of the
parent row products.

To update the origins, use the residual pair on the parent
\[
 R(t)=\frac{Q(r+mt)-p}{m^2}
     =\frac{J_rt-c}{m}+Q(t).
\]
For \(U=\delta r,\ V=\pi U\), \(J_r U=J_r V=0\)
over the integers. Their reductions span the two
free binary directions. Set
\[
\begin{aligned}
 t_{00}&=a-m S R(a),\\
 u&=U-m S(J_a U+Q(U)),\\
 v&=V-m S(J_a V+Q(V)),\\
 w&=-m S(0,2),\\
 t_{ij}&=t_{00}+i u+j v+ij w,\qquad i,j\in\{0,1\}.
\end{aligned}                                                     \tag{2}
\]
Only \(R(a)\bmod4\) is needed in the first line.
In fact \(R(t-mk)=R(t)-J_r k\bmod4\) since \(4\mid m\).
The mixed term is \(J_U V=6\pi Q(r)=(0,2)\bmod4\).
These facts prove \(R(t_{ij})=0\bmod4\). Reducing
each \(t_{ij}\) modulo two gives its \(b\), then taking
the coordinatewise floor of \(t_{ij}/2\) gives an
origin in (1), including for negative coordinates.
Omitting \(w\) preserves the signed \(x\) condition
and shifts \(y\) by \(2m^2\bmod4m^2\).

For a recursive pass keep extra carry bits. With
\(d=iU+jV,\ t_{ij}=a+d-mk\), including the sum of
all corrections in \(k\), the exact update is
\[
 R(t_{ij})=R(a)+J_a d+Q(d)-J_r k
                -m J_{a+d}k+m^2 Q(k).
\]
The new residual in the child coordinates is
\(R(t_{ij})/4\). Obtaining it modulo four requires
this formula modulo sixteen. Each further level needs
two more bits unless the carry is recomputed.

### Absolute norm check

For \(H(z)=2y(z)^2-x(z)^2,\ g(z)=\nabla H(z)/2\),
the [absolute norm correction](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
at the **child** is
\[
 H(r_b+2ms)=H(r_b)+4m(1+m)\,g(r_b)\cdot s\bmod8m^2.
\]
The extra bit comes from \(-4m^2(J_{r_b}s)_x^2\).
Modulo two the square agrees with \(g(r_b)\cdot s\).
Alternatively expand at the target using \(Q=p+m^2R\).
Then
\[
 H(r+mt)-(2y^2-x^2)
    =2m^2(2y R_y-x R_x)\bmod8m^2.
\]
Since \(y\) is even and \(x\) odd, matching this
absolute norm only tests \(R_x=0\bmod4\). It misses
the mixed carry in (2) altogether.

## Exact sum with two different periods

In parent coordinates the common child period is
\(B=2L\subset P\), with \([P:B]=64\). The accepted
set consists of the four classes \(t_{ij}+B\).
To determine whether they merge, for \(k,k'\in P\)
write \(k=\delta r z,\ k'=\delta r z'\bmod m\) with
real \(z,z'\), by the trace kernel above. Then
\[
 R(t+k+k')-R(t+k)-R(t+k')+R(t)
   =J_k k'=2Q(r)zz'\bmod4.
\]
For \(k\) a difference of successful origins,
\(2k\in B\) precisely when \(2Q(r)z^2=0\bmod4\).
Indeed \(t+2k\) has the same binary child as \(t\),
so membership in that child is exactly this test.
In \(\mathbb Z[\pi]/2\), \(z^2=0\) precisely for
\(z=0,\pi\). Thus the only pairs that merge are the
two with a common \(i\) in (2). Also \(w\notin B\)
because its residual is \((0,2)\bmod4\), whereas
\(2w\in B\). The two pair periods are distinct.

For any finitely supported scalar or parity weight
\(W(t)\), the sum over all four children is therefore
\[
 \sum_{t\in t_{00}+(B+\mathbb Z v)} W(t)
 \quad+\quad
 \sum_{t\in t_{00}+u+(B+\mathbb Z(v+w))} W(t).               \tag{3}
\]
Each period has index 32 in \(P\). A single affine
coset would force the difference \(u\) to be a period
and hence \(t_{00}+2u\) to succeed, contradicting
the square test. Only requiring \(R=0\bmod2\) gives a
single affine coset of index four in \(P\). Its two
residual bits are affine by the displayed polarization
and onto by varying \(t\) by \(m S e\) with binary \(e\).

The exact-height and signed-slot weight can be odd
on a parent. For instance \(m=4,\ (x,y)=(-35,34)\)
and \(r=(0,1,1,1)\) give counts \((0,0,0,1)\) in
the order \(00,01,10,11\) of (2). This is a local
tuple statement. Globally each integer contribution
has twelve orientations, so direct parity of all
tuples would erase the desired coefficient.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisbranch.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisbranch.py)
used every parent for the specified relative target.
For each \(i,j\), varying the pivot correction over
the sixteen pairs modulo four gives one representative
of each class of that binary child in the parent
quotient. Direct evaluation gave four copies of
every residual pair modulo four per parent. The two
signed labels agree through \(4m^2\), so each solve
serves both. The exact weights use independent
enumeration of two binary forms at fixed height.

| \(l\) | Parents | Fresh child solves | Quotient classes | Wrong without absolute correction | Exact tuples |
|---:|---:|---:|---:|---:|---:|
| 2 | 24 | 96 | 1,536 | 768 | 24 |
| 3 | 96 | 384 | 6,144 | 3,072 | 48 |
| 4 | 384 | 1,536 | 24,576 | 12,032 | 60 |
| 5 | 1,536 | 6,144 | 98,304 | 50,048 | 72 |

The fresh solves agreed in all 8,160 cases. Every one
of 2,040 parents lost the fourth origin on deleting
the mixed carry. All four levels had a singleton
weight. One run used **1.20 M4 CPU seconds**, 1.22 wall,
peak RSS 30,818,304 bytes. The code uses existing norm
and affine solve routines for the reference and a separate
update for (2). An independent implementation is pending.

The two free columns need four \(l+1\)-bit pivot
entries for the whole sibling group. Each explicit
origin also has four signed entries of \(l+O(1)\)
bits for a bounded parent representative. Forming the
updates still requires parent row products, the target
residual and full-length additions. Formula (3) saves
separate solves but still requires evaluating both
weighted sums. No target-size price for those sums is
established. The [unmasked parity budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
remains 6,272–7,076 seconds per acquisition, including
input and all branches, after charging proof, replay
and reserves. A next test is whether a weight with the
true high center and address can evaluate the two
different periods directly, with the orientation
selection included.
