# The rank of products at an intermediate even section

For the [unshifted fifth power](grid_parallel_pelldiskmiddenseimplicit.md),
one possible shortcut is to combine the sections of each unary factor
before multiplying them. At the actual prize prefix, the low part alone
requires more than **\(2^{83048159}\)** such products at the cut
\(d=83048166\). This allows polynomial shifts through \(2^{30}\)
and requires agreement only at the relevant residue modulo 15 after
another 44 even sections. Cutting earlier, at 128 bits, still needs
more than \(2^{121}\) products even when the comparisons are delayed
until section 110,730,889.

The bound uses the actual coefficients of the renumbered sections.
It covers an algorithm producing this intermediate prefix or representing
it by a sum of the specified products. A computation contracting directly
into the [final 216 bits](grid_parallel_pelldiskmiddense.md#the-216-coefficients)
could bypass the intermediate prefix.

[Replay](grid_parallel_pelldiskmiddensetransfer.py)

## What the products must return

Take
\[
 q=332192812,\quad Q=2^q,\quad K=1+30(2^{27}-1),\quad h=q/4+5,
 \qquad T(z)=\sum_{i\in\mathbb Z}z^{i(5i+1)/2}.
\]
Use either \(A=T\) or \(A=T_{\rm lo}\) obtained by dropping
exponents divisible by \(2^h\) using the
[three extra exclusions](grid_parallel_pelldiskmiddensebelow.md).
Work over the binary field.
With \(D=2^d,\ d\ge3\), set
\[
 A_r=\Lambda_{D,r}A,\qquad B_s=\Lambda_{D/4,s}A,\qquad
 0\le r<D,\quad 0\le s<D/4.
\]
The operator \(\Lambda_{b,c}\) retains coefficients at \(bj+c\)
and returns them at j. Frobenius gives
\[
 \Lambda_{D,0} A^5=A_0B_0+X\sum_{s=1}^{D/4-1}A_{D-4s}B_s .   \tag{1}
\]
In the dense query every remaining read is at a k with
\(Dk=2\bmod15\), since \(2^{q-3}=2\bmod15\). Use \(E=D\) for
the full input and \(E=2^{h+2}\) for the low input at the tabulated
cuts, where \(d<h\). Let \(\Pi\) retain k with both \(Dk=2\bmod15\)
and \(E\mid Dk\), at their original positions. Every requested
index passes both since \(E\mid 2^{q-3}\). Let
\(L=1+\lfloor QK/(8D)\rfloor\), the length through the last read.

Consider matching (1) through \(X^{L-1}\) after applying \(\Pi\).
Each allowed product has the form
\[
 \left(\sum_r a_r(X)A_r(X)\right)
 \left(\sum_s b_s(X)B_s(X)\right),
\]
with polynomial multipliers of combined degree at most J.
An output multiplier can be absorbed into one factor.
The following table reports exponents of strict lower bounds on
the number of products, and the cuts used.

| J | Full d | Full lower exponent | Low d | Low lower exponent |
|---:|---:|---:|---:|---:|
| 1 | 83,048,206 | 83,048,199 | 83,048,195 | 83,048,188 |
| 216 | 83,048,204 | 83,048,197 | 83,048,189 | 83,048,182 |
| \(2^{30}\) | 83,048,199 | 83,048,192 | 83,048,166 | 83,048,159 |

## Independent ordinary products

First use the full T at an arbitrary dyadic width \(E\ge8\).
Orient the square coordinates by \(x,y=1\bmod10\). Write
\[
 u=(x^2-1)/40,\quad v=(y^2-1)/40,\qquad
 a=(x+4y)/5,\quad c=2(x-y)/5.
\]
Then \(a\) is odd, \(4\mid c\), and
\(n=a^2+c^2=1+8(u+4v)\). For each
\(0\le r<E,\ 0\le s<E/4\), take the ordinary series adding \(z^n\)
for \(u=r\bmod E,\ v=s\bmod E/4\) with \(n=17\bmod120\).

These \(E^2/4\) series are linearly independent over constants.
Fix \(w=r+4s\bmod E\). There are \(E/4\) pairs in this group and
different groups have disjoint support. We give a triangular list
of coefficients within each group.

Use the Gaussian primes \(\pi=1+4i\) and \(11+4i\), of norms
\(p=17,137\). For each odd \(1\le k<E/4\) form
\[
 n=p^k 11^{2e}7^{2f},\qquad
 n=17\bmod120,\qquad n=1+8w\bmod8E.
\]
Both p are 2 modulo three and five. Choose \(f=0,1\) to give
the required residue at five. Then \(121^e\) runs through all
residues one modulo eight as \(0\le e<E\), since
\(v_2(121^{2^j}-1)=3+j\). This supplies the remaining residue.

Both 11 and 7 are inert in the Gaussian integers. Unique factorization
therefore gives all odd-first representations at this n, up to signs,
by taking an odd \(l=1,3,\ldots,k\), scaling \(\pi^l\) by
\(11^e7^f p^{(k-l)/2}\), and allowing conjugation.
Of the signed choices exactly one has
\(a=-1,\ c=1\bmod5\), as required by
\(x=a+2c,\ y=a-c/2\). Indeed \(a^2+c^2=2\bmod5\) forces
both squares one there. Modulo five each \(\pi\) is \(1-i\).
Its square is \(-2i\) there, so the directed power is
\(\ell=l\) or \(-l\) chosen to be \(1\bmod4\), where a negative
power here means the conjugate at absolute power l.

The slope \(\lambda=c/(4a)\) modulo \(E/2\) ignores the rational
scale and the overall sign. Its group law is
\[
 \lambda*\mu=(\lambda+\mu)/(1-16\lambda\mu).
\]
Each generator has odd slope. Doubling raises the valuation by one,
and odd multiples have odd slope, hence the difference of the slopes
at powers \(\ell,j\) has valuation \(v_2(\ell-j)\).
The directed powers in each list thus give distinct slopes, and the
two lists are disjoint because their slopes are respectively 1 and
3 modulo four. Together they give all \(E/4\) odd slopes.

For fixed w, an odd slope determines a distinct r. In fact
\[
 x^2\equiv (1+8w)\frac{(1+8\lambda)^2}{1+16\lambda^2}\pmod{8E}.
\]
The difference of the fractions at \(\lambda,\mu\) has numerator
\(16(\lambda-\mu)(1+3(\lambda+\mu)-16\lambda\mu)\)
over an odd denominator. Its valuation is \(4+v_2(\lambda-\mu)\),
so these squares are distinct modulo \(8E\).
Thus each k gives the earlier pairs of its list and exactly one
new pair. The coefficient matrix is triangular after ordering
the lists, proving independence.

## Keeping track of shifts after renumbering

Each coarse pair \((r,s)\)
corresponds to a disjoint set of fine pairs at width E. For the low
input discard pairs where u or v is zero modulo \(2^h\). Every coarse
pair still has a lift, even under the additional mask below.

Suppose
\[
 \Pi\sum_{r,s,j} b_{rsj}X^j A_r B_s=0\bmod X^L,\qquad 0\le j\le J .
 \tag{2}
\]
Replace X by \(z^{8D}\), then multiply by \(z^{1+16D}\).
The left side becomes \(P(z,z^8)\) with
\[
 P(z,Y)=\sum_{r,s,j} b_{rsj} Y^{2D-r-4s+Dj} F_{rsj}(z),
 \qquad \deg_Y P\le B=D(J+2).
\]
Here \(F_{rsj}\) uses the original powers \(z^n\) of the corresponding
coarse pair and the two masks
\[
 n\equiv1+8(2+r+4s-Dj)\pmod{120},\qquad
 n\equiv1+8(r+4s-Dj)\pmod{8E}.
\]
This follows by writing the output index as
\((u+4v-r-4s)/D+j\). In the low case write the fine pair as
\((r+iD,s+lD/4)\) with \(0\le i,l<E/D\).
The second mask requires \(i+l=-j\bmod E/D\). This also works
for any power of two \(2^{h+2}\le E\le 2^{q-3}\) in the low case.
As i runs over its range at most \(E/2^h\) choices violate the low
cutoff on u, and at most \(E/2^{h+2}\) violate it on v. Their sum
is less than \(E/D\) since \(d<h\), so some fine pair remains.
In the full case the second mask holds automatically.

If P is zero as a polynomial in Y, every
\(b_{rsj}\) with \(r+4s-Dj=0\bmod15\) vanishes. Indeed for any
one Y degree in this congruence the series are precisely in the
independent family above, including the 17 modulo 120 condition.
At fixed Y degree a given pair has at most one shift.

A long zero prefix of \(P(z,z^8)\) suffices to conclude \(P=0\).
The following argument gives the required finite bound.

## A finite contact bound

Each coefficient of P lifts to a holomorphic weight-one theta
combination. All its restrictions on \(a,c\) are residue classes
modulo \(M=60E\). For example changing c by M changes y by
\(30E\), preserving both the signs modulo ten and \(v\bmod E/4\).
The norm class modulo 120 is unchanged. Apply the standard theta
transformation for the even lattice with Gram matrix \(2M^2 I_2\),
whose level is \(N=4M^2\). For the cosets with integral shifts
\((a,c)\), the phase from the coset norm is one. On
\(\Gamma_0(N)\) the shifts are multiplied by a diagonal entry of
the matrix, and the character is \(\chi_{-4}\). A scalar b with
\(b^2=1\bmod 120E\) preserves all the norm and square conditions.
When b is negative one modulo five, flip both coordinates to restore
the chosen signs modulo ten. This preserves the theta sum. There
are eight such classes modulo M, given by independent signs at
\(4E,3,5\). Including the substitutions \(z\mapsto z^3\), use the
subgroup of \(\Gamma_0(3N)\) with lower right entry in these classes.
Its index is
\[
 I=3N(3/2)(4/3)(6/5)\varphi(M)/8=207360 E^3 .
\]
Here \(\varphi(60E)=16E\).

Let the constants be \(\overline{\mathbf F}_2\). Put
\(t=\Delta(z),\ t_3=\Delta(z^3)\) for the reduced modular
discriminant. Write \(A_0\) for the field generated by t and the
coefficients of P. Let A here denote the compositum of \(A_0\) with
its image under \(z\mapsto z^3\). Products of the generators of total weight at most w
span a space of dimension at most \(1+\lfloor wI/12\rfloor\).
Indeed the ordinary sum-of-two-squares theta series is a weight-one
form reducing to one and permits padding to the same weight.
All weight-w terms have the same character \(\chi_{-4}^w\).
Squaring the padded sum removes the character and doubles both the
weight and vanishing order. Sturm's bound gives the dimension estimate by
injectivity on the prefix. Extension of the constant field preserves
that rank.

For any nonconstant generator g of weight b, or a linear combination
of generators of the same weight,
\[
                   [A:\overline{\mathbf F}_2(g)]\le bI/12 .
\]
To see this, clear common denominators in any finite independent list
over the indicated field. Multiply the resulting polynomials by
\(1,g,\ldots,g^m\). They remain independent over constants and have
weight at most \(bm+O(1)\). Let m tend to infinity. In particular
A is finite over the field of t, of degree e at most I.

For any algebraic function f over the field of t write \(H(f)\)
for its total pole degree in a finite containing field divided by
that field's degree over the field of t. This is independent of the
containing field, by multiplicativity of degrees. A nonconstant
function has positive height, \(H(f^3)=3H(f)\), and the height of a
difference is at most the sum of heights. If P is nonzero with roots
\(\alpha_i\) counted with multiplicity, then
\[
                       e\sum_i H(\alpha_i)\le I/12 .             \tag{3}
\]
Indeed at each place the Gauss norm of a polynomial is multiplicative.
Factoring into linear factors therefore expresses the sum of the pole
heights of the roots by the sum of the local maximum pole orders of
the coefficients, with the leading coefficient's divisor cancelling
globally. This is bounded by the pole degree of a generic constant
linear combination of the coefficients. At their finitely many poles
choose this combination to avoid cancellation, using the infinite
constant field. Its weight-one degree bound proves (3).

Extend \(\sigma:z\mapsto z^3\) to the algebraic closure of the
Laurent series field. This is possible because the image of the base
field has finite index. The z valuation v satisfies
\(v(\sigma f)=3v(f)\) by unique extension of the complete valuation.
The height satisfies \(H(\sigma f)=H(f)\). Indeed the
[ternary identity](grid_parallel_pelldiskmidjump.md#first-dissection)
\(tt_3=t^4+t_3^4\) gives a parameter \(w=(t+t_3)^2/t\) with
\[
             t=w/(1+w^2)^2,\qquad t_3=w^3/(1+w^2)^2 .
\]
Both rational maps have degree four. Thus replacing the field of
t by that of \(t_3\) in the definition of height gives the same
normalization. Applying \(\sigma\) to numerator and denominator
fields preserves their degrees.

### A linear bound in the shift degree

Factor P over \(A_0\). For one monic irreducible factor of degree b
with nonconstant roots \(\alpha_1,\ldots,\alpha_b\) listed with
multiplicity, all b heights coincide by conjugacy over \(A_0\).
Thus the following product of differences is nonzero, since each
cube has three times the height of each image under \(\sigma\).
It is in A by symmetry in the two root lists separately.
\[
             R_F=\prod_{i,j}(\alpha_i^3-\sigma\alpha_j).
\]
At any place w of A, extend the valuation to a splitting field,
retaining its normalization on A. Set \(p_w(x)=\max(0,-w(x))\).
Every term
\[
 w(\alpha_i^3-\sigma\alpha_j)+3p_w(\alpha_i)+p_w(\sigma\alpha_j)
\]
is nonnegative. The sum over i and j is independent of the extension
by the Gauss norm for the two monic polynomials. Summing over the
places of A gives \(4be\sum_i H(\alpha_i)\). Indeed the valuations
of the nonzero function \(R_F\) sum to zero. Each total pole sum
can be computed by pulling the polynomials to the splitting field
and dividing by its degree over A.

At the place v of the given series, let \(W=z^8\). If
\(r=v(W-\alpha_i)>0\), then
\(v(W^3-\sigma\alpha_i)=3r\) and \(v(W^3-\alpha_i^3)\ge r\).
Hence the single diagonal term at i is at least r. This bounds the
sum of positive contacts with all the roots of this factor at once.
Constant roots contribute at most eight per root. Summing over
factors with multiplicity, using \(b\le B\) and (3), and allowing
\(I/12\) for the leading coefficient gives
\[
             P\ne0\quad\Longrightarrow\quad
             v(P(z,z^8))\le 8B+(1+4B)I/12 .                   \tag{4}
\]
This includes cancellation between the different shifts before
applying the section.

## Consequence for the selected prefix

The right side of (4) is at most
\[
 [17280(1+4(J+2))+8(J+2)]D E^3 .
\]
At every tabulated cut this is strictly below \(QK<8DL\).
The replay checks the inequalities by integer bit lengths. Equation
(2) therefore forces \(P=0\), and all its coefficients with
\(r+4s-Dj=0\bmod15\) must be zero as proved above.

Subtract (1) from any proposed sum of products. Take the columns
\(s=1\bmod15,\ 1\le s<D/4\), and the corresponding rows \(D-4s\).
At shift \(j=1\) the entire submatrix lies in the forced congruence.
Its coefficient matrix before subtraction must be the identity.
The size exceeds \(D/64\) for the tabulated cuts. One allowed product
has rank at most two at shift one, since that coefficient is the sum
of the two outer products of degrees zero and one. Hence more than
\(D/128\) products are necessary. Without the residue mask, all
coefficient matrices are forced, giving rank \(D/4\) over the
rational functions in X for the unfiltered full input.

For \(J=2^{30}\) the bracket in the prefix bound is below \(2^{47}\).
Thus \(d+3\log_2 E\le332192796\) suffices. For example \(d=128\)
allows \(\log_2 E=110730889\), giving the second bound at the top.

## Controls

The replay checked 5,456 Gaussian coefficient witnesses at widths
8 through 128, verifying the directed powers, exact residues and
triangular support. It also constructed the renumbered products
directly from the square lists. It tested a 15,360-term prefix
with the residue modulo 15 and a 122,880-term low prefix with
the additional stride eight. Shifts zero, one and two were included.
For these controls the low cutoff was \(2^h=2D\). The last column
measures the dimension added by the forced terms after including
every other shifted product.

| D | Input | Extra stride | Unmasked rank | Other masked rank | Added masked rank |
|---:|---|---:|---:|---:|---:|
| 8 | Full | 1 | 48 | 39 | 3 |
| 8 | Low | 1 | 48 | 45 | 3 |
| 8 | Low | 8 | 48 | 45 | 3 |
| 16 | Full | 1 | 192 | 170 | 13 |
| 16 | Low | 1 | 192 | 179 | 13 |
| 16 | Low | 8 | 192 | 179 | 13 |
| 16 | Low | 16 | 192 | 178 | 13 |
| 32 | Full | 1 | 768 | 699 | 51 |
| 32 | Low | 1 | 768 | 717 | 51 |
| 32 | Low | 8 | 768 | 715 | 51 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensetransfer.py
~~~
