# Odd-prime multiplication on the signed Eisenstein shell

## Protocol · 2026-12-19

At a [forced prime](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
\(\ell\parallel \ell y,\ \ell\nmid 6y\), use left multiplication
by a quaternion of norm \(\ell\) on the
[oriented Eisenstein pairs](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md).
Predict exactly \(\ell+1\) normalized maps before projection.
Compare common ternary content with common signed address,
and test whether the two split branches giving zero address
modulo \(\ell\) cancel as functionals. Seek a transfer on the
input signed address alone, by combining maps before testing
the output address. Look for two integer inputs at the same
center with the same address and different combined outputs,
including after deleting all common-address outputs.

Start with seven, then check other primes from distinct
splitting classes and ordinary test centers divisible by four.
Compare the integer pairs and the shifted product, and check
the pointwise common-coordinate and common-address corrections.
Include a repeated prime as a control on the first-power rule.
Reject any identity on its first discrepancy. Use short
low-priority local runs with no production powers.

### Refinement after the first row calculation

At seven the six remaining rows pair with a common
difference \(24(p-q)\) on input \((p,q,r)\). Test an
exact three-term factorization and an address-only transfer
modulo 32. Require a counterexample modulo 64, and test if
the same low transfer survives removal of common addresses.
Use all signed residue triples modulo 32 with \(p\) even,
\(q,r\) odd and \(x=1\bmod4\), then the actual small
integer shells above.

## Multiplication by one prime

Take \(4\mid y,\ 3\nmid y\), and initially \(\ell\nmid6y\)
prime. Use \(E=\mathbb Z[\omega]\), \(\rho=\sqrt{-3}=1+2\omega\),
and the [Eisenstein pairs](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md)
\(Z=(A,B)^t\) with \(A=B=1\bmod2\), up to simultaneous sign.
Their norm sum is \(y\). Write
\[
 \eta=\bar A B=p+q\rho,\qquad r=(N B-N A)/2,\qquad
 v=(p,q,r)^t,\quad G=\operatorname{diag}(1,3,1),\quad
 L=(-1,-3,2).
\]
Then \(v^tGv=(y/2)^2,\ x=Lv=1\bmod4\), with \(p\) even,
\(q,r\) odd. Let \(S_y\) count the triples with each pair's
multiplicity. Its projection by \(L\) gives the full
[reflected coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
before parity.

Use the quaternion order
\[
 g=Q(\alpha,\beta)=
  \begin{pmatrix}\alpha&-\bar\beta\\ \beta&\bar\alpha\end{pmatrix},
 \qquad \alpha,\beta\in E,\qquad n(g)=N\alpha+N\beta .
\]
Multiplication on the **left** sends \(Z\) to \(gZ\).
Choose the norm-\(\ell\) elements with
\(\alpha=1,\ \beta=0\bmod2\), up to a simultaneous sign.
Call this list \(\mathcal H_\ell\). It has exactly \(\ell+1\)
members. On the triple their actions \(M_g\) are
\[
 \begin{split}
 \eta'&=\bar\alpha^2\eta-\beta^2\bar\eta-2\bar\alpha\beta r,\\
 r'&=(N\alpha-N\beta)r+\operatorname{Tr}(\alpha\beta\bar\eta).
 \end{split}                                                  \tag{1}
\]
Here \(M_g^t G M_g=\ell^2 G\), and \(M_{gh}=M_g M_h\).
In particular,
\[
 \boxed{\displaystyle S_{\ell y}=\sum_{g\in\mathcal H_\ell} M_g S_y
                  \qquad(\ell\nmid y).}                       \tag{2}
\]
The sum is exact for integer measures. The action before
projection also gives a bijection on the oriented pairs.

### Right ideals and normalization

The quaternion order is norm-Euclidean. In each complex
coordinate the covering radius of the Eisenstein lattice
is \(1/\sqrt3\) by its equilateral triangles, giving squared
error at most \(2/3\) in the pair. Approximating \(g^{-1}h\)
therefore gives right division with remainder of smaller norm.
In particular every right ideal is principal by minimizing norm.

Modulo \(\ell\) this order is \(M_2(\mathbb F_\ell)\), with norm
the determinant. To see this on the two-dimensional algebra
\(E/\ell E\), choose a unit \(\lambda\) of norm \(-1\), possible
both in the split product and the quadratic finite field.
Let elements of \(E\) act by multiplication and \(Q(0,1)\)
by \(z\mapsto\lambda\bar z\). This realizes the relations and
gives the full matrix algebra, since the maps
\(z\mapsto a z+b\bar z\) are independent in the two
coefficients by evaluation at \(1,\rho\). The determinant is
\(Na-Nb\), which gives \(n(g)\) with \(a=\alpha\),
\(b=\lambda\bar\beta\).

Each image line in this matrix algebra defines a right
ideal of index \(\ell^2\) by requiring image in that line.
The generator has norm \(\ell\) since left multiplication
has determinant \(n(g)^2\) on the four-dimensional order.
Every norm-\(\ell\) element arises this way. Generators
for one line differ by right units. These have one coordinate
zero and the other an Eisenstein unit. Exactly one coordinate
of \(g\) is nonzero modulo two, since the norm is odd.
Right multiplication by \(Q(0,1)\) if necessary puts this
coordinate first. The three powers of \(\omega\) then normalize
it to one, leaving only the common sign. This proves the list size.

For the chosen orientation put
\(\alpha=u+v_1\rho,\ \beta=w+z\rho\) in integer coordinates,
with \(u+v_1\) odd and \(w+z\) even. These conditions are
equivalent to the two residues in \(E\). The entries in (1)
are integral in the \(1,\rho\) basis. Also
\(\eta'=\eta\bmod4E,\ r'=r\bmod2\), so
\(x'=\operatorname{Tr}(\omega\eta')+2r'=x\bmod4\)
on all integral triples. The sign normalization therefore
works throughout compositions. In explicit matrix form write
\[
 \bar\alpha^2=C+D\rho,\quad \beta^2=E_1+F\rho,\quad
 \bar\alpha\beta=I+J\rho,\quad \alpha\beta=R+S\rho .
\]
Then
\[
 M_g=\begin{pmatrix}
 C-E_1 &-3(D+F)& -2I\\
 D-F & C+E_1 & -2J\\
 2R &6S &N\alpha-N\beta
 \end{pmatrix}.                                               \tag{3}
\]

A target quaternion \(Q(A',B')\) of norm \(\ell y\) is nonzero
modulo \(\ell\) when \(\ell\nmid y\). Its image line selects
exactly one normalized left divisor. Dividing recovers the
source residues at two since \(g=I_2\bmod2\), and the input
sign by the congruence for \(x\). This proves (2). At
\(\ell\mid y\), the same proof covers every target nonzero
modulo \(\ell\). A target divisible by \(\ell\) has all
\(\ell+1\) left divisors, so subtract
\(\ell\,(\ell^2 I_3) S_{y/\ell}\) from the right side of
(2) for the general identity. The outside \(\ell\) is
multiplicity. The other factor scales the triple.

## Image lines, common content and coincident rows

For a triple put
\[
 V=\begin{pmatrix}-r&\bar\eta\\ \eta&r\end{pmatrix}
    =ZZ^*-(y/2)I_2 .
\]
The action is \(V\mapsto gVg^*\). Multiplication by \(\rho\)
identifies this space with the trace-zero quaternions modulo
\(\ell\). In the split matrix model \(g^*\) is the adjugate.
For \(g\) of rank one, \(g(\rho V)g^*\) has image in the
line of \(g\), and kills that line. The map is nonzero, since
a trace-zero matrix can send the kernel of \(g\) outside
itself. The resulting one-dimensional image is the unique
nilpotent line attached to that image of \(g\). Thus the
\(M_g\) have rank one modulo \(\ell\) with all \(\ell+1\)
distinct isotropic image lines.

Now assume \(\ell=\pm1\bmod8,\ \ell\nmid y\), as for a
forced prime removed once. Put
\[
 \widehat\ell=(-1)^{(\ell-1)/2}\ell,\qquad
 h=1+\left(\frac{-3}{\ell}\right).
\]
A **special** map has image line inside \(Lv=0\bmod\ell\).
There are \(h\) such maps, since the perpendicular to
\(L^\#=G^{-1}L^t=(-1,-1,2)^t\) has discriminant class
\(3\cdot8\), and \(8\) is a square modulo \(\ell\).
Thus \(h=2\) for \(\ell=1,7\bmod24\) and zero for
\(\ell=17,23\bmod24\).

Every special map has exactly the row
\[
                           L M_g=\widehat\ell L.              \tag{4}
\]
Indeed write the row as \((a,b,c)\). By (3) it has \(3\mid b\),
and \(a^2+b^2/3+c^2=8\ell^2\). Divide by \(\ell\).
The row congruence modulo four gives odd first and second
coordinates and an even third one. Thus their absolute values
are \(1,3,2\). The first two signs give
\(a=-\widehat\ell,\ b=-3\widehat\ell\).
Since \(h=2\), \(\ell=1\bmod3\), so \(u^2+w^2=1\bmod3\)
and \(uw=0\bmod3\). Formula (3) now gives
\(a=-u^2+w^2,\ c/2=u^2-w^2\bmod3\). This fixes the last sign.

There are no other row coincidences. If two distinct normalized
representatives \(g,f\) had \(LM_g=LM_f\), then
\(LM_{gf^*}=\ell^2 L\). The quaternion \(gf^*\) cannot be
divisible by \(\ell\), since then \(gf^*/\ell\) would be a
unit reducing to the identity modulo two, hence \(\pm1\).
Thus its matrix image modulo \(\ell\) is the line of \(g\).
The trace-zero argument makes this line special, and reversing
the two representatives gives the same for \(f\). Consequently
the parity list has exactly \(\ell+1-h\) distinct rows after
combining functional coincidences.

### Common vector versus common address

Each triple \(v\) has \(h\) maps with \(M_gv=0\bmod\ell\).
Indeed the kernel is the perpendicular to the image of
\(M_{g^*}\), by the adjoint relation for \(G\). This image
must lie in \(v^\perp\), which has \(h\) isotropic lines by
\(v^tGv=(y/2)^2\). The common-vector histogram is exactly
\(h\,(\widehat\ell I_3)S_y\). To see the multiplicities
directly, \(V'=0\bmod\ell\) and \(\ell\mid y'\) imply
\(N A'=N B'=\bar A'B'=0\bmod\ell\). At an inert prime this
would make both coordinates divisible by \(\ell\), impossible.
At a split prime both must share one Eisenstein prime
\(\pi\) over \(\ell\), uniquely since \(\ell\parallel y'\).
Choose \(\pi=1\bmod2\). Divide both coordinates by \(\pi\)
to divide the triple by \(\ell\). When \(\ell=3\bmod4\),
also use \((A,B)\mapsto(\bar B,-\bar A)\) to negate all
three coordinates and restore the signed class. Both choices
of prime give bijections.

If \(h=0\) no output has \(\ell\mid x'\). If \(h=2\) the
integer histogram at the common addresses is
\[
 \boxed{\displaystyle
  \sum_{\ell\mid x'}[x']\, S_{\ell y}\{Lv'=x'\}
    =\sum_{v\in S_y}(4-\kappa(v))[\widehat\ell Lv],}          \tag{5}
\]
where brackets denote point masses and
\[
 \kappa(v)=
 \begin{cases}
 0,&\ell\nmid 2y^2-x^2,\\
 2,&v\parallel L^\#\bmod\ell,\\
 1,&\text{otherwise}.
 \end{cases}
\]
Indeed the cases \(\ell\mid x'\) are the union of a common
vector and a special map. The former count gives two copies
of the scaled address histogram and so does (4). To remove
their overlap use that \(g\mapsto g^*\) preserves the special
pair by (4). The required images of \(M_{g^*}\) are the
isotropic lines perpendicular to both \(v,L^\#\). When these
vectors are independent their perpendicular intersection is
isotropic exactly when the two-by-two Gram determinant
\(2y^2-x^2\) vanishes. In the dependent case both lines
qualify. This proves (5) without identifying a common address
with a common vector.

## Seven before projection

The norm-seven list in coordinates \((u,v_1,w,z)\) and
the corresponding output coefficients are

| Quaternion | Row on \((p,q,r)\) |
|---|---|
| \((0,1,-1,-1)\) | \((19,9,-2)\) |
| \((0,1,1,-1)\) | \((7,21,-14)\) |
| \((0,1,-2,0)\) | \((7,-27,10)\) |
| \((0,1,2,0)\) | \((7,21,-14)\) |
| \((0,1,-1,1)\) | \((-17,-3,10)\) |
| \((0,1,1,1)\) | \((-5,33,-2)\) |
| \((2,-1,0,0)\) | \((-13,9,14)\) |
| \((2,1,0,0)\) | \((11,-15,14)\) |

Put \(t=p-q\). Pairing the six ordinary rows gives an identity
in integer Laurent polynomials for each input triple,
\[
 \sum_g X^{L M_g v}
 =2X^{-7x}+(X^{12t}+X^{-12t})
             \big(X^{5x}+X^{12r-7x}(1+X^{8x})\big).           \tag{6}
\]
The sum actually closes on the address through five bits,
\[
             \boxed{\sum_g X^{LM_gv}=X^{x+8}(1+X^8)
                       \pmod{2,\ X^{32}-1}.}                  \tag{7}
\]
Indeed \(t=2r-x-4\bmod8\), so \(t=1\bmod4\). Factoring
\(X^{5x-12t}\) in (6) leaves
\[
   1+X^{24}+X^{12(r-x)}(X^8+X^{24}).
\]
This is \(1+X^8\) for \(r=1\bmod4\), or
\(X^{16}(1+X^8)\) for \(r=3\bmod4\). Since
\(5x-12t=x+8r\bmod32\), both give (7).

At \(y=16,\ x=13\) the two triples
\((-6,-3,-1),(-6,1,5)\) have the following outputs,
in the order of the table.

~~~text
−139, −91,  29, −91, 101, −67,  37, −35
−115, −91, −19, −91, 149,  53, 157, −11
~~~

Modulo 64 their odd residues are respectively
\(\{53,61\}\) and \(\{13,21,29,45\}\). Thus no function
of this one signed input address gives its pointwise
combined output one bit deeper. Without wrapping the two
inputs cancel at address 13 in parity while their contribution
at output 37 is odd. Deleting \(7\mid x'\) leaves distinct
odd residue sets \(\{21\}\) and \(\{21,29\}\) even modulo
32. The example concerns transfer on a single input point.
It leaves open more general identities after the whole
input shell has been summed.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeishecke.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeishecke.py)
checked \(\ell=7,5,11,13\) followed by
\(17,19,23,31,41,47,73\). Across 57 first-power center
transfers through 512 all 8,324 oriented outputs agreed
with the independent pairs, triple action and shifted product.
At forced-prime tests 404 outputs were common vectors and
714 had common address. The three overlap counts occurred
141, 90 and 19 times on the inputs. Seven repeated-prime
tests required the extra subtraction. The extended replay
matched (6) and (7) on all 2,048 admissible residue triples
modulo 32 and checked both counterexamples. The two runs
took **.17 M4 CPU seconds**, .20 summed wall and 22,020,096
bytes peak RSS. Only small arithmetic was used. Formula (7)
falls far short of the prescribed physical mask at \(K-24\)
bits in the forced law.
