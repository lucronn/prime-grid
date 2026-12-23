# Small sums of powers expose 21,953 more composites

Factoring 695 integers of at most 120 bits and reusing their factors
eliminated **21,953** of the [8,930,928 surviving positions](grid_parallel_sqprimitive.md)
in the balanced grid. The largest useful factor was 4,578,737,833
at \(r=28519857\). This leaves **8,908,975** after these particular
screens. Deeper trial sieves can overlap this count.

A separate bound limits an approach based on polynomial factorization.
Every rational quadratic polynomial substitution leaves the defining
quartic irreducible. Even a splitting rational function of degree
three with 1,024-bit coefficients reaches at most **27** of the
positions that passed the exponent test, allowing arbitrary rational
inputs to that function.

[Single-threaded replay and factor generator](grid_parallel_sqsplits.py)

## A single congruence for every factor

The labels have \(1\le r\le52397582\), \(H=83048203\),
\(v=H-\lfloor r\log_2 3\rfloor\), adding one when necessary to make
\(r+v\) odd. Write
\[
 a=2v+1,\qquad b=2r+1,\qquad U=2^v3^r,\qquad
 N=1+36U^4=1+4^a9^b.
\]
The previous screens excluded \(\gcd(a,b)>1\) and trial factors
through one million.

Take odd coprime \(h,k>0\). With \(t=k\) use the source
\(1+4^h9^k\), and with \(t=-k\) use \(4^h+9^k\).
Either way an odd prime divisor \(q>3\) gives
\(4^h9^t=-1\bmod q\). Set
\[
 m=\operatorname{lcm}(\operatorname{ord}_q4,\operatorname{ord}_q9),
 \qquad D=h b-t a .
\]
Then
\[
                 q\mid N\quad\Longleftrightarrow\quad D=0\bmod m .
\]
In fact, for \(J=4^a9^b\),
\(J^h=-9^D,\ J^t=-4^{-D}\bmod q\) by oddness of a and b.
The two powers equal minus one precisely when \(m\mid D\).
As h and t are coprime odd integers, this is equivalent to \(J=-1\).

The small sources used \(h\le59,\ k\le37\), keeping both signs
when their individual lengths were at most 120 bits. FLINT found
960 distinct primes above one million and confirmed each primality.
Use one source per prime. Dividing \((q-1)/2\) by its prime factors
while both powers remain one gives the exact period m.

On each of the [16,288 strips](grid_parallel_sqprimitive.md),
\(r=15601x+y\), v has slope \(-15601-2\cdot4563\) in x.
Thus D has slope \(2(15601h+24727t)\). One linear congruence
per strip gives all positions. If
\(m>h(2\cdot52397582+1)+|t|(2H+1)\), only \(D=0\) can work.
For \(t>0\) binary search finds this possible exact equality since
D is strictly increasing in r. For negative t, D is positive.

## Measurements

The new sieve, including factorizations and rechecking every hit
by substitution, took 2.2409 CPU seconds excluding the previous
screens. It gave 170,447 incidences on 170,113 labels, using 255
of the source primes. The replay reproduces the old survival mask
and verifies its SHA-256. After applying that mask there were 21,982
incidences on 21,953 labels. The most frequent new factor comes from
\(2^{34}+3^{26}\). It has a period of only 1,370.

| Source prime | h | t | Period | Previously surviving labels hit |
|---:|---:|---:|---:|---:|
| 1,422,061 | 17 | −13 | 1,370 | 11,065 |
| 1,057,993 | 41 | 5 | 6,782 | 2,599 |
| 1,479,721 | 29 | −21 | 6,490 | 2,183 |
| 32,397,061 | 13 | 5 | 12,470 | 1,302 |
| 32,295,661 | 31 | −21 | 25,510 | 390 |

Each row of the following table starts with the old one-million
screen and exponent test. The last column removes duplicates with
smaller factors in this same source set. To combine with a deeper
external sieve, apply its actual survival mask to the pairs
\((r,q)\) yielded by **grid_parallel_sqsplits.hits()**.

| Cutoff | Positions hit above cutoff | Above cutoff only |
|---:|---:|---:|
| 1 million | 21,953 | 21,953 |
| 2 million | 3,802 | 3,799 |
| 16 million | 2,075 | 2,074 |
| 20 million | 2,028 | 2,028 |
| 32 million | 1,800 | 1,800 |
| 80 million | 70 | 70 |

On 24,030 smaller examples including 21 hits, direct integer division
agreed with the congruence on every decision.

## Quadratic polynomial substitutions never split the quartic

Put \(P(X)=1+36X^4,\ \alpha=(1+i)/(2\sqrt3)\). Then
\(P(\alpha)=0,\ i=6\alpha^2,\ \sqrt3=(1+i)/(2\alpha)\), so
\(\mathbf Q(\alpha)=\mathbf Q(i,\sqrt3)\) has degree four.
For any quadratic \(g(T)=AT^2+BT+C\) over the rationals with
\(A\ne0\), a root of \(g(T)=\alpha\) has degree eight over the
rationals unless \(D+4A\alpha\) is a square in that field, where
\(D=B^2-4AC\).

If \(D\ne0\), the norm of such a square would give a rational square
\[
                D^4+(4A)^4/36 .
\]
This makes a rational right triangle with legs \(D^2,(4A)^2/6\)
and area \(3(2AD/3)^2\). Such triangles do not exist. To see this,
clear denominators and take a primitive integer example of smallest
hypotenuse. Its area is three times an integer square. The standard
parametrization gives its area as
\(xy(x-y)(x+y)\) for coprime \(x>y>0\) of opposite parity. These
four factors are pairwise coprime. Each is a square except one
which is three times a square. If \(3\mid x\), the two squares
\(x\pm y\) have opposite nonzero residues modulo three, impossible.
If neither x nor y is divisible by three, their sum is 2 modulo
three, also impossible. Thus \(x=u^2,\ y=3w^2,\ x+y=s^2,\ x-y=t^2\).
Here s and t are odd, so \(2y=s^2-t^2\) is divisible by eight and
w is even. The legs \((s+t)/2,(s-t)/2\) give a smaller triangle of
hypotenuse u and area \(3(w/2)^2\), a contradiction.

If \(D=0\), completing the square gives a translate of
\(1+36A^4T^8\), irreducible by the binomial criterion. In
\(T^8-(-1/(36A^4))\) the constant inside the parentheses is negative
and cannot equal \(-4z^4\) for rational z by its valuation at three.
This proves irreducibility in both cases.

The replay factored 294 quadratic controls. Higher-degree substitutions
can split. For \(g=(-T^3+4T^2+8T-8)/48\), \(P(g)\) has factor
\(T^4-4T^2+16\). For \(g=T+107603P(T)\), \(P(g)\) has factor
\(P(T)\), and \(g(1)=2^{14}3^5\) is a reduced label with coprime
odd exponent pair.

## Coverage bound for rational substitutions

Let \(f=F/G\) be a fixed rational function of degree \(2\le D\le16\),
written with relatively prime homogeneous integer forms F and G
of degree D and coefficient magnitudes at most \(2^{1024}\).
Suppose \(G^4+36F^4\) is reducible over the rationals. Among all
labels with \(\gcd(a,b)=1\), at most **16** when \(D=2\) or
**\(D^3\)** when \(3\le D\le16\) can have \(U=f(x:y)\) for a
rational projective point. This counts all preimages that exist,
including ones where a formal split would supply no proper factor.

If each form has just one distinct projective root, each is a
rational multiple of a D-th power of a rational linear form.
After a change of variable this would give \(U=c z^D\) and
\(1+36c^4 Z^{4D}\) reducible. But the
[binomial irreducibility argument](grid_parallel_sqprimitive.md)
applies here. The exponents \(1+2v_2(c),1+2v_3(c)\) reduce to
a and b modulo D, excluding simultaneous divisibility by any
odd prime of D. The sign and valuation at three exclude the two
remaining exceptions. Thus this case contributes no labels.

**Height of a preimage.** Use coprime integers x and y, and let
\(M=\max(|x|,|y|)\). Write \(G(x,y)=c,\ F(x,y)=cU\) with
\(c\ne0\). The Sylvester matrix of F and G has nonzero integer
determinant R. Its adjugate expresses \(RX^{2D-1}\) and
\(RY^{2D-1}\) as combinations of F and G with coefficient forms
of degree \(D-1\). Each coefficient is bounded by
\((2D-1)!\,2^{1024(2D-1)}\) by expanding a minor. Evaluating at x,y
gives \(c\mid R\) by coprimality, then
\[
 M^D \le (2D)!\,2^{1024(2D-1)} U
        \le 2^{40000}U,\qquad 2^H\le U<2^{H+2}.                 \tag{1}
\]

**Nearest roots at three places.** At each of 2 and 3 choose a nearest
projective root of F. At infinity choose one of G. Work in an
algebraic closure at each place. Normalize the input and each linear
factor to have maximum coordinate or coefficient absolute value one.
Distance here means the absolute value of a normalized linear factor
at the normalized point. Denote the three chosen distances by
\(d_2,d_3,d_\infty\) and their root multiplicities by
\(m_2,m_3,n\). With \(\lambda=400000\),
\[
 d_2^{m_2}\le2^\lambda 2^{-v},\qquad
 d_3^{m_3}\le2^\lambda 3^{-r},\qquad
 d_\infty^n\le2^\lambda/U .                                 \tag{2}
\]

Here are explicit separation details for (2). For either form the
absolute value of the multiplier of the normalized linear factors
is at least \(2^{-1024}\) at 2 and 3 by the Gauss norm, and at least
\(2^{-16}\) at infinity by expansion. For the primitive squarefree
part the corresponding multiplier is one at finite places and at
most \(2^{1030}\) at infinity by the Mahler measure bound
\((D+1)2^{1024}\) and multiplicativity. For s distinct roots the
absolute discriminant is the multiplier to power \(2s-2\) times
the squared product of their pair determinants. For \(s\ge2\)
it is a nonzero integer of magnitude at most
\(2^{1030(2s-2)+s(s-1)}<2^{32000}\). At finite places each pair
determinant has absolute value at most one. At infinity each is
at most two. Thus each individual determinant has absolute value
at least \(2^{-20000}\) at every place. The case \(s=1\) has no
other root to separate.

For the nearest factor and any other factor the determinant is
at most twice the other distance by expanding using a unit coordinate
of the point. Hence every other distance is at least \(2^{-20001}\).
The normalized finite values of F are bounded by \(2^{-v},3^{-r}\)
since \(F=cU\). At infinity \(|G|=|F|/U\le2^{1030}/U\).
Inserting the multiplier and the other distances proves (2) with
room to spare.

**Counting by an integer determinant.** Fix the three selected roots,
put \(m=\max(m_2,m_3)\), and divide \(0\le r\log_2 3<H\) into
\(K=mn\) equal parts, doubling K at \(D=2\). For two different labels
with the same selected roots and part, \(T=x_1y_2-y_1x_2\) is a
nonzero integer. At a finite place its absolute value is bounded
by the larger of the two distances to the same normalized factor.
Using (2), truncating negative valuation bounds at zero, gives
\[
 \log_2|T|\ \ge\
 \frac{\min(v_1,v_2)+\min(r_1,r_2)\log_2 3-2\lambda}{m}
 \ \ge\ \frac{H-H/K-2\lambda}{m}.
\]
At infinity apply the same determinant bound with a factor two
and multiply by the two heights from (1). This gives
\[
 \log_2|T|\le 1+\frac{2(H+2+40000)}D+\frac{\lambda-H}{n}.
\]
The replay checks with exact fractions that the first bound exceeds
the second by over 239,630 bits for every \(2\le D\le16\) and
\(1\le m,n\le D\) except \(m=n=D\), handled above. Thus at most
one label occurs per part for this root triple. Finally
\(mn\le m_2m_3n\). Summing \(m_2m_3n\) over all root choices gives
\(D^3\), as each form has total multiplicity D.

This bounds any one fixed parametrization under the stated degree
and height limits. Different maps may reach different labels.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqsplits.py
~~~
