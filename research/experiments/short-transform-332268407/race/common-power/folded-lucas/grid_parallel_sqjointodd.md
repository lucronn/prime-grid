# Extra digits of location and signs of the underlying prime

Let \(J=201326595,\ E=3^J,\ T=2\cdot3^E\).
I evaluated two new signed grids for solutions
\[
                        T=t^2+p s^2 ,
\]
where p is prime, t is odd and \(t=1\bmod3\). The calculations
use the [three-coordinate walk and inherited-prime correction](grid_parallel_sqjointmarks.md).
For every group below the ideal over three has class order \(2E\)
at the guaranteed solution, so the [bound of 192,114,381 digits](grid_parallel_sqjointsize.md)
applies to p. Each grid guarantees at least 157,282 different primes.
The grids can overlap. Their counts and individual prime properties
must be used within the respective grid.

* At modulus \(35\cdot2^{24}\), the group at \(t=1\) has a prime in
  **six possible classes modulo 840**. A further quartic sign is known.
* At modulus \(25\cdot2^{25}\), **17,472 groups** give a further
  base-five digit of t, and 827 give two. Every one of the 17,472
  requires \(5\mid s\), which rules out the label itself being prime.
  In 8,376 groups we can prove both \(1+\sqrt6\) and \(1-\sqrt6\)
  are quadratic nonresidues modulo p.
* An extra sign determined for **156,455 groups** in the second grid
  distinguishes actual primes with identical residues modulo 840
  and identical quartic sign. Used as a cheap Jacobi test on candidate
  labels, it accepted **all 711,628 composites** in the reduced
  comparison. Locating and proving an
  individual prize prime remains open.

[Single-thread replay](grid_parallel_sqjointodd.py) ·
[Uniform sampling limits](grid_parallel_sqjointaudit.md)

## Finite odd-modulus calculation

At exponent \(e=2m+1\), normalize the triple \(w=(t,x,y)\)
modulo q by dividing it by \(3^m\). Its squared norm is six.
The three maps are the permutations
\[
               w\mapsto 3^{-1}(3I-2\mathbf1\mathbf1^\top)D_iw
                    \pmod q ,
\]
where \(D_i\) flips the indicated coordinate. Let M be the sum of
the pullbacks over the binary field. The replay starts with an identity
matrix stored as bit rows. For every point it XORs the three successor
rows, verifying \(M^L=I\) and \(M^{L/\ell}\ne I\) for each prime
divisor \(\ell\) of L on the entire space. The transposed action has
the same order.

| q | States | L | B |
|---:|---:|---:|---:|
| 35 | 1,680 | 336 | 24 |
| 25 | 750 | 2,040 | 25 |

For the binary component use the three unscaled exponents
\(((t-1)/2,(x-1)/2,y/2)\) in the product of the formal series
\((1+X_i)^{b_i}\) over the binary field. Truncate at total degree
\(2^{B-1}\). Each affine map has linear part equal to the identity
modulo two, so the degree-preserving part of its substitution is
the identity. In L steps the joint map is \(I+H\), with H raising
degree by at least one. Raising this to \(2^{B-1}\) gives the identity
after truncation. Setting the last two variables to zero recovers
the signed t histogram modulo \(2^B\) in each auxiliary state, since
\((1+X)^i\) for \(0\le i<2^{B-1}\) form a basis. This argument
retains the entire odd triple.

In both rows the replay verifies
\[
 3^L=1\bmod q,\quad E=27\bmod L2^B,\quad E/3=9\bmod L2^B .
\]
Thus the depth shifts are multiples of \(L2^{B-1}\), with the odd
normalization factor also returning. The two histograms agree with
their sources at exponents 27 and 9. The real and imaginary
coefficients of the cubing correction agree modulo both components,
since \(3^{E/3}=3^9\bmod q2^B\).

At the source the replay evaluates all \(3^{13}\) incidences,
then removes the images of the \(3^4\) earlier ones by XOR.
A separate divisor-count sieve confirms every signed source address.
The source radius is below \(2^{B-1}\), so these addresses cannot
collide even using the binary component alone.

## A simultaneous reading at five and seven

At \(q=35\) use the ordinary parity of incidences with the specified t.
The sign convention always applies to t in both components. Since
six is a nonsquare modulo seven, \(7\nmid T-t^2\). When
\(5\nmid T-t^2\) as well, both quadratic symbols of p equal those
of \(T-t^2\), because \(s^2\) is a unit square. These are simultaneous
conditions on the same p.

| Symbol of \(T-t^2\) at 5 | Symbol at 7 | Groups |
|---:|---:|---:|
| −1 | −1 | 39,782 |
| −1 | +1 | 53,235 |
| +1 | −1 | 20,141 |
| +1 | +1 | 26,652 |
| 0 | −1 | 7,493 |
| 0 | +1 | 9,979 |

At \(t=1\bmod35\cdot2^{24}\) the signs are \((-1,+1)\).
Since \(p=5\bmod24\), this gives
\[
             p\bmod840\in\{53,197,317,533,557,653\}.
\]
The [quartic formula](grid_parallel_sqjointangle.md) also gives
\(6^{(p-1)/4}=-1\bmod p\), and the sign defined below is +1.
The combination constrains a prime
somewhere in the class. The representative \(t=1\) still fails
at 47.

## Reading beyond modulus 25

At \(q=25\) retain only incidences with both x and y divisible by
five and sort by
\[
                  \beta=(x/5)^2+(y/5)^2\bmod5 .
\]
Both the condition and the digit use only x and y modulo 25.
For \(n=T-t^2\) divisible by 25, this counts the ordinary circle
parity \(G(n/25)\) in the bucket \(\beta=n/25\bmod5\).
Division by five preserves the x-odd, y-even convention, with
signs reselected if needed.

On these spheres \(G(n/25)=G(n)\) when \(25\mid n\). Indeed
a mark means exactly \(n=p s^2\) with \(v_p(s)\) even. For
\(p\ne5\) inserting or removing a square factor 25 preserves the
criterion. The only possible exception would be \(n=5s^2\) with
\(5\mid s\). For exponents that are powers of three the unique
representation for p equal to five arises by cubing from \((t,s)=(1,1)\).
The multiplier \(3^d-2t^2\) is \(-3^{d+1}\bmod5\) there, hence a
unit. This excludes the exception at both exponents and their sources.

To remove inherited contributions at \(e=3d\) apply
\[
        t'=3^{d+1}t-2t^3,\qquad
        (x',y')=(3^d-2t^2)(x,y)
\]
to lower incidences. They have the target norm and remain signed
one modulo three. For a multiplier coprime to five, projecting these
images counts \(G(n/25)\) when \(25\mid n\). For a multiplier
divisible by five all lower incidences project and the parity is
\(G(n)\). In both cases the new digit is fixed by \(n'=(3^d-2t^2)^2n\)
at that t. Thus this computes exactly the inherited projection,
including cases where the multiplier introduces five.

The ordinary transfer gives \(t=t_0\bmod25\) for each source address.
The extra reading gives \(T-t^2=25\beta\bmod125\) at a guaranteed
solution. Since \(T=124\bmod125\) and \(2\cdot3^{27}=99\bmod125\),
\[
              t=t_0+25(2t_0)^{-1}\pmod{125}
\]
where the inverse is taken modulo five. Every such location changes.
When \(\beta=0\), \(125\mid p s^2\) and \(p\ne5\) force \(25\mid s\).
The unique lift of the simple root to modulus 625 gives a second
digit using \(T=499\bmod625\).

| \(\beta\) | Groups | Symbol of p at 5 |
|---:|---:|---:|
| 0 | 827 | unresolved |
| 1 | 4,197 | +1 |
| 2 | 4,109 | −1 |
| 3 | 4,160 | −1 |
| 4 | 4,179 | +1 |

For example the jointly guaranteed conditions in three groups are

| Signed \(t_0\bmod2^{25}\) | Extra residue of t | \(\beta\) |
|---:|---|---:|
| 493 | 18 modulo 125 | 2 |
| 1,357 | 82 modulo 125 | 1 |
| 3,793 | 318 modulo 625 | 0 |

## A further quadratic character of the prime

Write \(r=3^m,\ T=6r^2,\ u=t/r\bmod p\), so \(u^2=6\bmod p\).
Let \(c=(p/5)\). Define a sign depending only on p by
\[
 A(p)=\begin{cases}
 \left(\frac{1+u}{p}\right)&c=1,\\
 \left(\frac{(1+u)(2+u)}{p}\right)&c=-1.
 \end{cases}
\]
Here the outer parentheses denote Legendre symbols. The two choices
of u give the same value because the product of the arguments at
opposite roots is \(-5\) or 10 respectively, and
\((-5/p)=c,\ (10/p)=-c\). Pick a sign for which
\(a=r\pm t\) is coprime to five. We have
\(p s^2=5r^2\bmod |a|\) and \(\gcd(a,r)=1\). Writing
\(|a|=2^k h\) with h odd and using \(p=5\bmod24\), reciprocity gives
\[
 \left(\frac{1\pm u}{p}\right)
  =(-1)^{m+k}\left(\frac{5}{h}\right)
  =(-1)^m\left(\frac{a}{5}\right).
\]
For \(c=-1\), multiply this by the corresponding
[root sign](grid_parallel_sqjointangle.md)
\[
 \left(\frac{2\pm u}{p}\right)
  =(-1)^m\left(\frac{2}{|2r\pm t|}\right).
\]
It follows from \(p s^2=2r^2\bmod |2r\pm t|\), with odd denominator.
The two formulas use t only modulo five and eight. For \(c=1\)
and \(5\nmid s\), \(1-(t/r)^2\bmod5\) must be a nonzero square.
This forces \(t=0\bmod5\) and the sign is positive. For \(c=1\)
and \(5\mid s\), choose \(a=2r\bmod5\) and the sign is negative. This gives a
positive sign in 46,793 groups and a negative sign in 8,376 more
where the new digit establishes \((p/5)=1\).

The modulus-25 grid gives the following results. The residual 827
groups need another measurement of c.

| \(5\mid s\) | c | \(A(p)=-1\) | \(A(p)=+1\) |
|---|---:|---:|---:|
| No | −1 | 46,480 | 46,537 |
| No | +1 | 0 | 46,793 |
| Yes | −1 | 4,143 | 4,126 |
| Yes | +1 | 8,376 | 0 |

The source prime 610,047,725,141 for \(t_0=1357\) and the prime
18,341 are both 701 modulo 840 with quartic sign +1 for six.
Their extra signs are −1 and +1 respectively. For \(c=-1\), the
primes 15,251,194,969,973 and 15,173 are both 53 modulo 840 with
negative quartic sign and have extra signs +1 and −1 respectively.
The replay checks the predictions on the new source marks.

## Why the cheap test fails

For a direct candidate \(n=6r^2-t^2\) coprime to five, the same
reciprocity calculation applies to the **Jacobi** symbols modulo n
with s set to one. This also works modulo \(n/25\) when \(v_5(n)=2\)
with s set to five, since the denominators in the reciprocity
formulas are coprime to five for the chosen sign. Both calculations
return the predicted sign regardless of primality.

At exponent 27 I tested every positive t coprime to six in these
two cases. All 864,368 labels passed. Independent primality tests gave

| Candidate | c | Primes | Composites |
|---|---:|---:|---:|
| n | −1 | 90,826 | 429,877 |
| n | +1 | 45,676 | 214,676 |
| n/25 | −1 | 8,074 | 33,583 |
| n/25 | +1 | 8,164 | 33,492 |

For instance
\(t=5\) gives \(12097\cdot1260741917\) and passes. Exploiting
the new information would require access to the actual core or
another measurement that distinguishes composites.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointodd.py
~~~
