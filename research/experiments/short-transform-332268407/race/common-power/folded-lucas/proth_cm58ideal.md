# Ambiguous ideal classes of discriminant −3n

For \(n=1+58S^2,\ S=2^u s\), \(u\ge1\), \(s>0\) odd and
\(3\nmid s\), let \(D=-3n\). Then \(n\equiv17\bmod24\).
The class group of the order of discriminant \(D\) gives
\[
       h(D)\equiv2\bmod4\quad\Longleftrightarrow\quad
       n\text{ is a prime power}.
\]
The [target pool](proth_diffusion_fareypool.md) excludes proper
powers. Finding any extra reduced class of order two immediately
gives a proper factor. The two known classes are easy to construct.
The following calculation limits direct searches near them.
[Arithmetic replay](proth_cm58ideal.py)

## All classes fixed by inversion

Use primitive positive definite forms. The inverse of a reduced
form \([a,b,c]\) has middle coefficient \(-b\). Since \(D\) is
odd, the fixed classes occur precisely on the boundaries
\(b=a\) or \(a=c,\ b>0\), with the standard reduced sign convention.
Each fixed class corresponds to one unordered unitary pair
\(AB=3n,\ A<B,\ \gcd(A,B)=1\). Put
\(m_0=(A+B)/4,\ t=(B-A)/2\). The form is
\[
 \begin{cases}
 [A,A,m_0] & B>3A,\\
 [m_0,t,m_0] & B<3A .
 \end{cases}
\]
Indeed the forms are equivalent by substituting \(x-y\) for \(x\)
in the second and swapping with a sign. The case \(B=3A\) would
make \(n\) square. Conversely recover the pair as
\((a,4c-a)\) in the first case or \((2a-b,2a+b)\) in the second.
The factors are odd and primitivity is exactly their coprimality.
This includes nonmaximal orders.

There are \(2^{\omega(n)}\) fixed classes. The cases \(A=1,3\)
give the principal class and the ramified ideal above three.
All other cases yield \(1<\gcd(A,n)<n\). A class has a sign
defined by its nonzero represented residue modulo three, unique
because the form has rank one there. The sign is multiplicative
by composing forms with coprime leading coefficients prime to
three. Such representatives exist by avoiding finitely many
primes in the first column of a unimodular substitution. The
ramified class has sign \(-1\), since \((n+3)/4\equiv2\bmod3\).
It therefore splits off a factor of order two. Inversion pairs
all nonfixed classes in the sign kernel. The kernel has odd
order exactly when its only fixed class is the identity. This
gives the displayed class number test.

## The first possible ideal norms

Both 2 and 29 are inert, by \(D\equiv5\bmod8\) and
\((-3/29)=-1\). Ideals over those factors of \(n-1\) contribute
only principal classes. The [split prime above two](class_skip.md)
in the earlier Riesel calculation concerned a different discriminant.

In the class of \([A,A,m_0]\) an integral ideal of norm \(m\)
coprime to \(3n\) has
\[
 4m=A r^2+B y^2,\quad r=2x+y,\qquad
 L=(Ar^2-By^2)/2,\quad J=ry,\quad 4m^2=L^2+3nJ^2.       \tag{1}
\]
Indeed \(I=(A,(A+\sqrt D)/2)\) has \(I^2=(A)\).
Each ideal in its class is \((\gamma)/I\) where
\(\gamma=(Ar+y\sqrt D)/2\in I\). Its square has generator
\(\gamma^2/A=(L+J\sqrt D)/2\). For any extra class,
\(\gcd(2m+L,n)=\gcd(A,n)\) and
\(\gcd(2m-L,n)=\gcd(B,n)\) are proper nontrivial factors.

For \(A>1\), both \(r,y\) must be nonzero by coprimality.
This gives \(m\ge m_0\), attained at \(r=y=1\). Moreover,
\[
       2m\ge\sqrt{3n}\,|ry|.
\]
The equal parities imply \(|ry|=1\) or \(|ry|\ge3\).
Thus in the first interval
\(\sqrt{3n}/2\le m<3\sqrt{3n}/2\), a coprime norm occurs in an
extra class exactly when **\(4m^2-3n\) is a square**. Given its
root \(t\), use \(A=2m-t,\ B=2m+t\). These are coprime since
\(m\) is coprime to \(3n\) and \(t\) odd. The two known pairs
have \(m_0\ge(n+3)/4>3\sqrt{3n}/2\) for the family \(n\ge233\).
This tests existence at a given norm. Several classes may
represent the same norm.

For a unitary pair \(d(n/d)=n,\ 1<d<\sqrt n\), the two
associated minima are \((d+3n/d)/4\) and \((3d+n/d)/4\).
The second is smaller. Searching only the first interval
therefore misses composites with all their unitary factors
far from \(\sqrt{n/3}\).

## Lower bounds for sparse formulas at the target

Set \(M=332192806,\ K=58s^2,\ 0<s<2^{29}\) odd and
\(n=1+K2^M\). A position is a nonnegative shift \(e\) in
a sum of terms \(c_e2^e\). Coefficients are signed units or
signed integers of magnitude below \(2^w\). The following are
lower bounds on required positions. In the first row count
both factors separately. In the other rows count the union of
positions across coordinates.

| Output | Signed units | 64-bit words | 1,024-bit words |
|---|---:|---:|---:|
| Any factorization \(n=ab,\ a,b>1\) | 26 | 22 | 18 |
| Extra ideal certificate \((m,L,J)\) in (1) | 19 | 18 | 15 |
| Any extra positive \(x^2+58y^2=n\) point or any \(x^2+2y^2=n\) point | 20 | 19 | 15 |

These bounds concern explicit outputs. Deciding a parity or
a coefficient without constructing a witness remains open.

### Lifting the positions

Use the [separated exponent argument](proth_chunks.md) on the
expanded integer identity. Sort the terms by exponent. Split at
each gap where the sum up to its left endpoint is zero. Inside
each resulting group record all consecutive exponent differences
as linear equations on the shifts and \(M\). Fix one shift at
zero for each factor in the first row, possible since both are odd.
For (1) subtract a common shift from the three coordinates if
needed, using homogeneity. For the theta equations \(x\) is odd.
With \(t\) positions there are at most \(t-1\) variables including
\(M\) for a factorization and at most \(t\) for the other identities.

If an integral homogeneous solution varies \(M\) by \(v>0\),
replace each original \(2^e\) by \(2^e Z^{v_e}\) with that
position's variation \(v_e\). The terms in each group now have
equal powers of \(Z\), preserving cancellation. The lifted \(n\) is
\[
                      F=1+K2^M Z^v .
\]
This polynomial is irreducible over \(\mathbf Q\) for every \(v\).
For a monic factor of degree \(d\) of its reciprocal, the
\(v\)-th power of the constant term is \(\pm(K2^M)^d\).
The valuations \(M+1\) at two and \(1+2\nu_{29}(s)\le11\)
at 29 are coprime, forcing \(v\mid d\).

* A factorization would make one factor a unit in the integral
  Laurent ring since \(F\) is primitive. At \(Z=1\) this gives
  magnitude one.
* In (1), \(F\) divides one of \(2m+L,2m-L\) as a Laurent
  polynomial. Gauss's lemma gives integral divisibility.
  Specializing to one would put all of \(n\) in that factor.
* For \(x^2+2y^2=n\), irreducibility also holds over
  \(\mathbf Q(\sqrt{-2})\). The valuation at two doubles and
  the one at 29 stays odd. Both conjugate factors would be
  divisible by \(F\), impossible.
* For \(x^2+58y^2=n\) write the lifted factors as \(H,\bar H\)
  over \(\mathbf Q(\sqrt{-58})\). They have equal extreme
  exponents, so the minimum exponent is zero and \(v\) is even.
  The two polynomials \(1\pm S\sqrt{-58}Z^{v/2}\) are irreducible
  over this quadratic field. Any root has degree \(v\) over
  \(\mathbf Q\) and generates a field containing \(\sqrt{-58}\).
  Therefore \(H\) is one of these factors times a constant.
  Its constant coefficient belongs to \(\mathbf Z[\sqrt{-58}]\)
  and has norm one. It is \(\pm1\), giving only \((1,S)\)
  among positive points.

### Bounding the fixed exponent

Consequently the linear equations determine \(M\). Choose \(k\)
independent rows spanning the row space and an invertible set
of \(k\) columns including \(M\). Set all other variables to
zero and use Cramer's rule on this subsystem. Each remaining
row after deleting \(M\) is a sum of two coordinate differences,
with zero allowed. Any square minor of size \(k-1\) is bounded
by \(2^{k-1}\) by multilinearity, since incidence minors are
zero or signed units. For a factorization each row is a sum of
one difference in each factor's disjoint variables. Only choices
matching the number of columns from the first factor can contribute.
This improves the minor bound to
\(\binom{k-1}{\lfloor(k-1)/2\rfloor}\).
Multiply the minor bound by the sum of selected exponent gaps
to bound \(M\).

In the binary factor case suppose \(t\le25\), so \(k\le24\).
The ordinary terms including the unit have mass at most
\(12\cdot13+1=157\). At a selected positive gap \(g\) after
exponent \(z\), the preceding partial sum is nonzero and divisible
by \(2^{z+g}\). Any \(g\ge8\) therefore has \(z\ge M\) and
\(2^g\le157+K2^{M-z}\). Since \(K<2^{64}\) and
\(1-157/256>1/4\), this implies \(z+g\le M+65\).
These disjoint large gaps together cost at most 65. Thus
\[
            M\le\binom{23}{11}(24\cdot7+65)=315034174<M .
\]

For the word factor cases use \(t\le21,17\) respectively
and bound each gap by \(2w+8\) from total coefficient mass.
For the ideal identities take \(w=0\) for signed units and
use \(t\le18,17,14\). The mass is at most
\(t^2(8+174\cdot2^{58})2^{2w}<2^{2w+76}\).
For the theta identities take \(t\le19,18,14\). At a gap after
\(z\), fix the first shift of a quadratic term. The distinct
second shifts contribute a geometric sum at most \(2^{z+1}\)
after multiplication by the first power of two. The partial
sum divided by \(2^z\) is bounded in magnitude by
\(2t\cdot59\cdot2^{2w}+1+58\cdot2^{58}<2^{\max(64,2w+12)}\).
The resulting bounds on \(M\) are all below 332192806, including
330301440 in the 64-bit theta case.

## Controls

Exhaustive reduction on 21 labels with \(1\le u\le3\) found
2,826 classes and 54 fixed classes. Every unitary prediction,
class number residue and direct first-interval square check agreed.
At \(u=9,\ s=3073+6i,\ 0\le i\le11070\), construction from known
factors gave 78,410 fixed classes. Of 9,280 composites only 3,154
had an extra class represented in the first interval.
At \(i=8,\ n=148100134469633\), the norm \(m=28592359\)
gives \(t=53158175\) and
\(\gcd(2m-t,n)=1342181\).
The final replay used 1.009 internal CPU seconds, 5.01 elapsed
seconds and 26,607,616 peak resident bytes. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58ideal.py
~~~
