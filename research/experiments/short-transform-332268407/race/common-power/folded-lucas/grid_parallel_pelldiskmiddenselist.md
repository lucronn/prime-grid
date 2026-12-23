# A linear scan for five marked tags

On a synthetic sample of **9,156,169** distinct tags in
\(\mathbf F_{2^{24}}^\times\), four odd power sums admitted **6,726**
five-sets. A 13-bit XOR check left exactly the planted set. The
checked scan took **0.382109 CPU seconds** on one low-priority thread.
FLINT independently recomputed all four sums on all 6,726 sets. The
test starts from supplied power sums and check bits. Producing those
109 bits on the prime grid remains separate work.

[Python decoder and replay](grid_parallel_pelldiskmiddenselist.py) ·
[Native scan](grid_parallel_pelldiskmiddenselist.cpp)

## Interface

Use the function decode_five(tags, checks, odd_sums, target_check).
Inputs are one-dimensional integer sequences for tags, checks and the
four sums, and an integer for the target check. Supply distinct nonzero
tags in the polynomial basis of FLINT's binary field of degree 24.
The modulus packed with the constant term at bit zero is 0x101e6a9.
Checks and target use 13 bits each. The result is a list of five-tuples
of zero-based indices, each tuple in ascending order. Supplying zero
checks and zero target lists all five-sets with the requested sums.

## The affine family

Write \(p_k=\sum_j x_j^k\). Supply \(p_1,p_3,p_5,p_7\) in that order.
Set \(p_0=1\) for five points and \(p_{2i}=p_i^2\) through \(p_8\).
For a monic locator
\[
 F(X)=X^5+aX^4+bX^3+cX^2+dX+e
\]
put
\[
 a=p_1,\quad D=p_3+a^3,\quad B=p_5+a^2p_3,\quad
 C=p_7+a p_3^2+a^2p_5+a^7 .
\]
The Newton equations for the odd indices give exactly
\[
 c=D+ab,\qquad e=B+Db+ad,\qquad Bb+Dd=C.
\]
Indeed the last three odd sums are
\(a p_2+b p_1+c,\ a p_4+b p_3+c p_2+d p_1+e\) and
\(a p_6+b p_5+c p_4+d p_3+e p_2\). The even sums follow by squaring.
Consequently every monic polynomial satisfying these equations with
five distinct roots in the allowed tags gives a valid answer.

If \(B=D=0\), then \(p_0,\ldots,p_5\) agree with the singleton a,
allowing zero. A five-set is impossible. Its symmetric difference
with that singleton has at most six points, and the Vandermonde matrix
of their first powers starting at zero has independent columns.
Otherwise choose \(b=C/B,d=0\) when B is nonzero and \(b=0,d=C/D\)
in the remaining case. Call the resulting polynomial \(F_0\).
All solutions are
\[
 \begin{aligned}
 F_\lambda(X)&=F_0(X)+\lambda W(X),\\
 W(X)&=DX^3+aDX^2+BX+D^2+aB .
 \end{aligned}
\]
This follows by varying \((b,d)\) by \(\lambda(D,B)\).

## Every valid tag has a unique parameter

The four identities
\[
 D p_{i+3}+aD p_{i+2}+B p_{i+1}+(D^2+aB)p_i=0
 \quad(0\le i\le3)
\]
follow by substitution and squaring. Thus on any solution of five
distinct tags, \(\sum_j W(x_j)x_j^i=0\) for \(i=0,1,2,3\).
If even one \(W(x_j)\) vanished, the other four would vanish by
Vandermonde independence. The nonzero polynomial W of degree at most
three cannot vanish on all five points.

Drop tags where W vanishes and put every other tag x in the bucket
\(\lambda=F_0(x)/W(x)\). Each bucket has at most five entries by
the degree of \(F_\lambda\). Every full bucket gives exactly one
compatible five-set. Keep a bucket if its five check values XOR to
the target. This also proves that two different five-sets with the
same sums are disjoint.

A four-set with the same sums can be augmented by the zero tag to
give five distinct roots with \(p_0=1\). The same argument applies.
Its own bucket will have only four entries when zero is excluded,
while all complete five-set buckets remain available. A tie between
five and at most three distinct nonzero tags would give a nonempty
symmetric difference of at most eight tags with zero sums at powers
one through eight. Multiplying a Vandermonde matrix by the diagonal
of the nonzero tags excludes this possibility.

## Implementation and controls

The scan uses a constant number of field operations per tag.
For small inputs the replay evaluates both polynomials by Horner's
rule and uses a dictionary. At 4,096 tags the Python entry point
switches to a temporary native helper. It uses the factorizations
\[
 F_0(x)=(x+a)((x^2+b)x^2+d)+Dx^2+B+Db,\quad
 W(x)=(x+a)(Dx^2+B)+D^2 .
\]
Prefix products and a reverse traversal invert the nonzero
denominators with one reciprocal per block of 512. A 32 MiB table
holds one 16-bit word per field element, using three bits for the
count and thirteen for the XOR. A second pass returns indices for
successful parameters. The table initialization is fixed for this
field. The table does not grow with the sample.

An exhaustive comparison over the 15 nonzero elements of the
16-element subfield checked all 3,003 five-sets. Two separate tests
used the roots of \(X^5+1\) and \(X^5+X+1\). Both polynomials split
over this field of degree 24 since the second factors as
\((X^2+X+1)(X^3+X^2+1)\). Their disjoint root sets give the same
four sums. Equal zero checks recovered both sets, changing one
check selected one, and a missing target selected neither.
Adding one to every root and removing zero produced an explicit
four-set and five-set with the same sums.

The full synthetic run used NumPy seed 20261220, a shuffled list of
all nonzero field words truncated to 9,156,169, and independent
13-bit checks. The four sums were \(5033495,9878410,12800407,14346973\)
with check 4533. Returned indices were
\(1095349,2776940,3745304,5392460,7331762\). The timing excludes
input generation, compilation and the independent verification pass.
Other checks can leave multiple answers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenselist.py
~~~
