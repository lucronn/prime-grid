# A unique pair of smaller quaternions for the full sampling law

[Protocol](quadratic_neighbors.md) ·
[Fraction and integer controls](quadratic_fraction.py)

Use the original [four-square description](quadratic_single.md).
Write a Hamilton quaternion as
\(\lambda=(a,b,c,d)\), with integer coefficients in
the basis \(1,i,j,k\). Its squared length is \(N\lambda\)
and the signed value is
\[
                   D(\lambda)=a(b-d)+c(b+d).
\]
Take \(T=2\sqrt X=2^{83048212}\). This works for
**every** original start since \(2T\mid F\) and
\(A<X=T^2/4\). The exact four-square vectors have
unique centered lifts from their residues modulo \(T\).
This calculation was motivated by a prime-researcher
split of \(A+1\) in the octavians. The following
construction uses only integer Hamilton quaternions.

## Bijection

For any dyadic \(T\ge8\) put \(e=1+T/2\). Take
ordered pairs \(p,q\) with
\[
         u=Np\text{ odd},\qquad Nq=T-u,\qquad 0<u<T/2
\]
up to simultaneous right multiplication by one of
the eight integer quaternion units. There is an
exact bijection to the residues of norm \(-1\bmod 2T\):
\[
    g=q\bar p,\qquad \rho=g/u\bmod T,\qquad
    \lambda=e\rho\bmod T .
\]
Norm modulo \(2T\) is well defined on residues modulo
\(T\). Here \(N\rho=(T-u)/u=T-1\bmod 2T\), since
one can also lift the odd inverse modulo \(2T\).
The factor \(e^2=1+T\bmod 2T\) flips this to
\(-1\), with \(e^2=1\bmod T\). It also preserves
every homogeneous quadratic observable modulo \(T\).

If two inputs have the same residue, then
\(q_i=\rho p_i\bmod T\). Their quaternionic inner
product
\[
           w=\bar p_1p_2+\bar q_1q_2
\]
is divisible by \(T\) coordinatewise. Cauchy gives
\(|w|\le T\). Zero would force \(u_1u_2=(T-u_1)(T-u_2)\),
impossible by the strict inequalities. Equality gives
a right unit relating the two pairs, since the
squared length of the second vector minus the first
multiplied on the right by \(w/T\) is zero.

The number of inputs is
\[
 \frac{8^2}{2\cdot8}\sum_{\substack{0<u<T\\u\ {\rm odd}}}
                   \sigma(u)\sigma(T-u)=T^3/2 .
\]
Indeed Jacobi's four-triangular-number formula gives
\(\sigma(2j+1)\) at \(j\) for ordered nonnegative
arguments. The convolution is the number of eight
triangular representations at \(T/2-1\), equal to
\(\sum_{d\mid T/2,\ d\ {\rm odd}}(T/(2d))^3=T^3/8\)
by the eight-triangular-number identity. Alternatively,
expand the odd four-square theta series twice.
The target set has the same size. At \(T=4\) there
are 32 choices, and each doubling gives eight
norm-preserving lifts since the next norm equation
has a nonzero linear part. This proves surjectivity.

## Two inverse calculations

Given the target residue, set \(\rho=e\lambda\bmod T\).
In the rank-eight lattice \(q=\rho p\bmod T\) of
index \(T^4\), every squared length is divisible
by \(T\). The minimum is \(T\) by the bijection.
At this length \(Np\) is odd since
\(Np+Nq=(1+N\rho)Np=T\,Np\bmod 2T\).
There are eight minimal vectors with the smaller
first norm. There are also eight with larger first
norm. Indeed the count of ordered pairs with that
ordering is the same and the injectivity argument
works with both inequalities reversed. The two
orbits are orthogonal by the inner product argument,
so the two first norms are complementary. Thus an
exact shortest-vector calculation followed by the
ordering and unit choice recovers the pair.
No integer factorization is required.

One can also try odd \(u<T/2\) and form the centered
coordinates \(g=[u\rho]_T\). The unique solution of
\[
                   Ng=u(T-u)
\]
gives the numerator. Necessity follows from
\(|q\bar p|=\sqrt{u(T-u)}<T/2\). Sufficiency follows
by factoring the norm into the coprime parts \(T-u,u\).
The [unit-count argument](quadratic_neighbors.md)
applies directly in the integer Hamilton order,
now with eight units and \(8\sigma\) elements of
odd norm. This gives \(g=q\bar p\) uniquely up to
the simultaneous right units. This second inverse
is inexpensive for the small controls only.

## An early determinant test

Regard pure quaternions as vectors in three dimensions.
Direct multiplication gives
\[
 2D(\lambda)=\langle i+k,\lambda j\bar\lambda\rangle,\qquad
 2u^2 D(\lambda)\equiv
       \langle\bar q(i+k)q,\bar p j p\rangle\pmod{2T}.
\]
The second identity is exact at \(g\) before
reducing modulo \(2T\). The scalar flip and the
odd denominator preserve the extra bit after doubling.
Thus the modular value can be tested by a dot product
of two separately computed triples. At the target
each unmultiplied quaternion coordinate uses at most
41,524,106 magnitude bits.

To recover an individual integer point use the
four centered remainders of \(eg/u\bmod T\), check
the exact norm \(A\) and orientation, then require
\(D(\lambda)=Zs\) at an allowed signed label
\(s=1+4i\). The formula with \(g\) alone does not
give the odd determinant residues. If
\(u\lambda=eg+Tw\), the exact correction is
\[
   u^2D(\lambda)=e^2D(g)+eT\,\nabla D(g)\cdot w+T^2D(w).
\]
This includes the choice of lift. Dropping the
integer correction can reject valid outputs.

### Exact price of a residue list

On the full residue set each even \(D\bmod T\)
occurs exactly \(T^2\) times. At \(T=4\) the two
counts are each 16. In each doubling the norm and
determinant bits have independent binary linear parts
\(\lambda,\nabla D(\lambda)\) of weights three and
two. Hence four lifts per prescribed pair of bits.
For each \(z=0\bmod8\) there are exactly \(T^2/16\)
canonical residues at \(D=z\bmod T\). The original
rotation and reflection preserve both forms, act
freely and choose one representative at residues
\(a=1\bmod4,\ c=2\bmod4,\ b+d=2\bmod8\).
The same argument works modulo \(T\) because it
only uses the low three bits.

The signed indices are consecutive, so the number
of distinct requested residues is
\(\min(R,T/\gcd(T,4Z))\). Even **one** such residue
leaves exactly \(2^{166096420}\) canonical pair
orbits before imposing the exact integer norm and
odd conditions. The full fraction domain has
\(T^3/2=2^{249144635}\) pairs after unit and ordering
choices. Computing each triple list, building their
matches, rejecting excess residues and extracting
a label cannot fit the [selection allowance](quadratic_neighbors.md)
by explicit listing. A calculation imposing the
integer norm during aggregation remains possible
in principle.

## Measurements

Use [quadratic_fraction.py](quadratic_fraction.py)
with the [one-core command](quadratic_prefix.md).
The full controls at 8, 16 and 32 checked 18,688
distinct orbits and 279,552 denominator trials.
Every smaller denominator was unique and the other
was its complement. The dot products, scalar flip,
raw determinant residue and exact counts all agreed.
All 32 scalar flips at \(T=4\) failed as predicted.
An independent prime-researcher implementation used
a half-period shift in the coordinate opposite the
even entry and checked all 18,688 orbits, 28 even
determinant bins and seven canonical bins.

The centered controls at 16, 32 and 64 began with
149,504 canonical pairs and 55,360 independent
four-square points. The orientation and divisibility
test left 2,336 pairs, then the norm range left
856 records across 514 signed labels. Each exact
count matched the unrestricted four-square count
divided by 16. On those records the shortcut
\(D(g)/u^2\bmod p\) was wrong in 1,990 of 2,864
unit-denominator checks at \(p=3,5,7,11\). This
is a negative arithmetic control, with no prime
labels used. The replay took 0.619 CPU seconds
inside the program.

The [original mean and schedule](quadratic_reverse.md)
continue to apply after exact recovery. With the
[one-bit loss](quadratic_fold_sieve.md), conditional
bounds exceed 58.7499968% for all coefficients or
50.4171266% at the 160 million record cap under
the previous moment assumptions and timing limit.
The missing operation is affordable coefficient
or record generation. The direct estimate including
proof and replay stays at 400,722 T4 GPU-years
for a 50% chance.

## Follow-up protocol · count denominators after the exact norm

Use \(\eta=\lambda p\bar q\) for a fraction in
this file. Check that the real part is uniquely
determined by \(u,A,T\) and that the three imaginary
coordinates are multiples of \(T\). Invert by a
left ideal of prescribed norm followed by the
coprime split of the cofactor. Test the prediction
that the number of right-unit orbits at each
\((u,\eta)\) is \(\sigma(\gcd(A,u(T-u),\mathrm{content}(\eta)))\).
Include all contents, true zeros and the two-label
ambiguity proposed by prime-researcher at \(T=16,\ A=63\).
Compare direct four squares with the sum of three
squares, the integer shell counts with every fiber,
and the determinant congruence with the signed
positive pairs. Use \(T=8,16,32,64\) and all
\(A=-1\bmod 2T,\ 0<A<T^2/4\), plus the endpoint
example if outside this range.

For the original target intervals bound the actual
fraction of the \(T/4\) smaller odd denominators
occurring after exact norm, before imposing the
determinant. Use the sawtooth of the real part to
condition on its residue, the three-square theorem
and dyadic uniformity along a progression. Seek
agreement within \(10^{-6}\) of \(5\pi\sqrt3/48\)
at the target, uniformly over every permitted
\(A\). Count the exceptional denominators requiring
a nontrivial content branch. Use small dyadic
controls with \(T\le2^{16}\) for the carry formula,
residue frequencies, the three-square test and
conditioning. Charge initial visits, empty shells,
all factorizations, the label test, proof and replay.
These tests do not use primality holdouts.
