# Excluding balanced factor pairs in entire residue classes

Take the [coprime-pair diffusion](proth_diffusion_unitary.md) inputs

\[
 t=55\,365\,473,\quad B=2^t,\quad M=6t-31=332\,192\,807,\quad
 n=1+k2^M,\qquad k=2+3i,\quad 0\le i<2^{28}.
\]

For **every** input, there is no factor pair \(1<d<e<4d,\ de=n\)
with the following two low digits of the smaller factor

\[
                 d=c+Bu\bmod B^2,\qquad |u|\le 2^L .
\]

Here \(c\) is odd, \(u\) is signed and each row gives sufficient conditions.
The first result covers both signs of one. The broader rows cover arbitrary
odd shifts, including multiples of three.

| Conditions on the shift | Extra condition | \(L\) | Weights |
|---|---|---:|---|
| \(c=\pm1\) | none | 18,241,837 | 60 |
| \(\lvert c\rvert\le2^{16}\) | \(3\nmid c,\ 3\mid u\) | 18,145,528 | 42 |
| \(\lvert c\rvert\le2^{100}\) | \(3\nmid c,\ 3\mid u\) | 18,008,114 | 30 |
| \(\lvert c\rvert\le2^{512}\) | \(3\nmid c,\ 3\mid u\) | 17,775,038 | 20 |
| \(\lvert c\rvert\le2^{2048}\) | \(3\nmid c,\ 3\mid u\) | 17,438,273 | 14 |
| \(\lvert c\rvert\le2^{16}\) | none | 17,716,747 | 18, 20 |
| \(\lvert c\rvert\le2^{512}\) | none | 17,711,371 | 18, 20 |
| \(\lvert c\rvert\le2^{2048}\) | none | 17,694,720 | 18, 20 |
| \(\lvert c\rvert\le2^{4096}\) | none | 17,672,520 | 18, 20 |
| \(\lvert c\rvert\le2^{8192}\) | none | 16,559,655 | 8, 10 |
| \(\lvert c\rvert\le2^{16384}\) | none | 16,509,684 | 8, 10 |

All the displayed classes together occupy less than
\(2^{-92\,489\,105}\) of the odd residues modulo \(B^2\), by adding
their sizes. There are \(2^{2t-1}\) odd residues and the first row
accounts for at most \(2(2^{L+1}+1)\). The rest of the table adds
less than \(2^{18\,146\,000}\). These identities set one part of
the 63-bit sum to zero. Other possible factor pairs remain even for
the same input. No candidate is certified prime by this calculation.

[Modular certificate](proth_diffusion_digitcertificate.py) ·
[Symbolic certificate](proth_diffusion_digitshift.py) ·
[Extraction on larger offsets](proth_diffusion_shortdigit.md)

## Reduction to a curve

Write \(d=c+Bu+B^2a,\ c^2 e=c-Bu+B^2b\). The second expression follows
by inversion modulo \(B^2\). Since \(de=1\bmod B^4\), expansion shows
that \(j=(c(a+b)-u^2)/B,\ r=(j+u(b-a))/B\) are integers. Put

\[
 x=u^2/c^2,\quad C=j/c^2,\quad R=r/c^2,\quad K=k/2^{29}.
\]
Then
\[
 d/c+ce=2+B^2x+B^3C,\qquad
 R=C/B+2x/B^2+(u/c)(ce-d/c)/B^3.
\]
Squaring the gap or eliminating \(a,b\) gives
\[
 R^2=(C^2-K)x+\frac{2C(x^2+R)}B+
           \frac{x^3+4xR-C^2}{B^2}.                         \tag{1}
\]
In particular \(4xR=C^2-x^3\bmod B\), using the odd denominators
as units. This congruence also works when \(u\) is even.

For \(|c|\le2^z\), the two displayed expressions give
\(0<|C|<2^{z+2},\ |R|\le2^{L+z+2}\). Indeed \(e<2\sqrt n\),
\(d+e\le(5/2)\sqrt n<1.54B^3\), and
\(|d/c+ce|\ge2\sqrt n>2^{-14}B^3\), whereas \(2L+16<t\).
For \(c=\pm1\), \(C\) is an integer of the same sign as \(c\)
and \(|C|<2\). Also \(d+e=0\bmod3\). When \(3\nmid c\) the sum
identity gives \(C=x-1\bmod3\). Thus \(c=1\) is impossible,
and \(c=-1\) forces \(C=-1,\ 3\mid u\). In that case
\(a+b=B-u^2,\ a,b\ge0,\ |R|\le |u|\) by the expression for r
(and \(u=0\) is impossible by integrality of r).
The strict product bound from the sum gives \(K<1\).

## Cancelling large terms

For an even weight w form the columns
\[
 B^i x^a R^b,\qquad i,b\ge0,\quad 0\le a<3,\quad
 2i+2a+b\le w,\quad 2i+2a+b=w\bmod3.
\]
Use (1) to reduce powers of R to degree at most one. An output
\(B^\ell x^f R^g\) has \(m=2f+g,\ h=2\ell+m\le w,\ h=w\bmod3\).
Each reduction preserves the weight or decreases it by three or six.
Also \(\ell\ge-2w\). Both scripts include every possible output in
these ranges. Require a zero coefficient at all rows with
\[
       \ell\ge0\quad\text{or}\quad (3w-4)\ell+(w-2)m>0.
\]
The remaining terms are small. Suppose the original integer column
combination P has a reduced coefficient 1-norm below \(2^A\).
The script checks for every remaining row
\[
        \ell t + m(L+z+2)+2wz+A<0.                         \tag{2}
\]
Since \(c^{2w}P(B,x,R)\) is an integer, this forces \(P(B,x,R)=0\).
For the first row of the table use \(mL\) instead of \(m(L+z+2)\).

Every such P yields a polynomial in \(T=x^3\) of degree at most w
by taking \(B=0\) formally and multiplying by \((4x)^w\).
A retained term with \(i=0\) becomes
\[
       4^{w-b}T^{(w+a-b)/3}(C^2-T)^b .
\]
This follows directly from the congruence below (1), without division
by \(4x\). After clearing odd denominators the polynomial vanishes
modulo B at the particular \(T=x^3\). For two such polynomials their
integer resultant must be a multiple of B by the Sylvester identity.
It suffices to obtain a nonzero resultant of magnitude below B.

## A single matrix modulo three

In the restricted rows \(C=-1,\ K=1\bmod3\). Modulo three,
(1) becomes
\[
      R^2=(x^2+R)/B+(x^3+xR-1)/B^2.
\]
The modular script computes all columns using this recurrence.
At \(w=60\) the 931 columns have rank 929 on the 929 cancellation
rows. The two kernel vectors give coprime polynomials in T of
degrees 59 and 60. Independent elimination gave the same rank and
gcd. Replacing the two vectors by any other basis preserves
coprimality and the presence of a term of degree w.

To lift this result over the integers, scale a column by
\(\lambda_b=2^{29\lfloor b/2\rfloor}c^{2b}\). This clears the
denominators of (1) recursively and gives a unit modulo three.
The unscaled reduction norm is at most \(2^{(z+5)b}\), by the
recursion with multipliers bounded by \(3(2^{z+2})^2\) and
\(3\cdot2^{z+2}\). At \(c=-1\) one may use \(8^b\) since the
multipliers are at most five and six.

Use a full minor invertible modulo three and one free column at a time.
The signed maximal minors give two exact combinations. Undo the column
scaling by multiplying each coefficient by its own \(\lambda_b\).
The corresponding minor omits this column, so including the norm of
the omitted column once bounds each contribution by \(2^H\), where
\[
 H=\sum_{\rm columns}(29\lfloor b/2\rfloor+(3z+5)b).
\]
Use \(3b\) for the last summand at \(c=-1\). This also bounds the
individual unreduced coefficients. With N columns take
\(A=H+\lceil\log_2 N\rceil\) in (2), allowing equality in the
coefficient bound because the script includes one extra bit.
Multiply the T polynomials by \(c^{4w}\) to clear denominators.
Their coefficient norms are at most \(2^{A+(6z+7)w}\), or
\(2^{A+2w}\) for \(c=-1\). The Sylvester determinant is bounded by
the product of its row norms. At weight 60 its bit bound is
38,056,320, below \(t=55,365,473\), and it is nonzero modulo three.
The other modular rows use the same checks at their stated weights.

## Arbitrary odd shifts

Choose \(\lambda^3=C\ne0\) and set
\[
  B'=-\lambda B,\quad x'=x/\lambda^2,\quad R'=R/\lambda^4,
  \qquad \alpha=1-K/C^2.
\]
The transformed equation is
\[
 R'^2=\alpha x'-2(x'^2+R')/B'+(x'^3+4x'R'-1)/B'^2 .
\]
The symbolic script solves the cancellation equations in the primed
variables by fraction-free elimination over \(\mathbf Z[\alpha]\).
It verifies each output against every original equation. It forms
the two T polynomials at \(B'=0\) and takes their resultant in T.
For weights 8 and 10 these parameter resultants have degrees 10 and
16 and gcd \(3\alpha+1\) up to a constant. For weights 18 and 20
their degrees are 87 and 105 and the gcd is \((3\alpha+1)^2\)
up to a constant. The sole exceptional value would require
\(3kc^4=2^{31}j^2\), impossible since c is odd and \(v_2(k)\le29\).
For each shift at least one weight in a pair has nonzero resultant.

Here are the size checks for using these symbolic identities.
Let D be the maximum degree in \(\alpha\) of the column coefficients,
and bound the sum of their coefficient norms by \(2^s\).
Put \(J=2^{29}j^2\). Multiply the primed combination by
\(\lambda^w J^D j^w c^{2w}\). Each monomial acquires a power
\(C^v\) with \(v=(w+i-2a-4b)/3\) integral and \(-w\le v\le w\).
Thus \(j^w c^{2w}C^v=j^{w+v} c^{2w-2v}\) is integral. Since
\(|j|<2^{3z+2}\) and \(\alpha=(J-kc^4)/J\), this gives an integer
polynomial in \(B,x,R\) with coefficient norm bounded by \(2^H\),
\[
                  H=s+(34+6z)D+(6z+4)w.
\]
Scaling preserves the cancellation rows. Use \(A=H+(z+5)w\)
in (2). If the primed T polynomial is \(Q_0\), the unprimed one is
\(J^D j^{2w}Q_0(T/C^2)\). Its coefficients are integral since the
coefficient of \(T^h\) gains the factor \(j^{2w-2h}c^{4h}\).
Its norm is at most \(2^{H+2w}\) by the binomial formula.
The resultant at the formal degrees retains nonvanishing under this
invertible rescaling and has bit bound \(2w(H+2w)<t\).
This proves the unrestricted rows.

## Reproduction

The small inverse check verified 37 nonempty examples, including
15 with \(3\mid u\). The scripts use Python 3.12 and python-flint 0.9.
The full-exponent checks operate only on small matrices, polynomial
identities and size inequalities.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_digitcertificate.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_digitshift.py
~~~
