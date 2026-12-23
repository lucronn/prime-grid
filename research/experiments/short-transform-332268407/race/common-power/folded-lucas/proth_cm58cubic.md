# Six cyclic cubics for the quadratic prime pool

Consider the [13,880,821 survivors](proth_cm58period.md)
\(n=1+58S^2,\ S=2^{166096403}(3073+6i)\).
For each survivor choose six equations from a fixed library of
49 monic cubics, with absolute coefficients at most **4,007**.
Ask whether each has an odd number of roots modulo \(n\).
Every prime passes. Each failure proves compositeness, including
on inputs with repeated factors. The [budget calculation](proth_cm58cubicbudget.md)
gives a conditional target of 1.86 T4 seconds per cubic
decision when stopping on the first failure.

The open operation is obtaining that parity cheaply without
knowing the factors. The [implementation](proth_cm58cubic.py)
constructs the cubics and tests the mathematics on smaller
inputs. Its direct evaluation costs more than Proth testing.

## Selecting the equations

Use the seven moduli \(m_j=7,9,13,19,31,37,43\).
For units modulo each, take the discrete log to the smallest
positive generator and reduce it modulo three. This is a
homomorphism to \(\mathbf F_3\), since each group is cyclic
with order a multiple of three. Write \(v(a)\) for the seven
values. These inputs need only \(a\) modulo the small moduli.
For example, the target \(v(n)\) needs seven short powers
of two. It is the **individual prime factors'** values that
are expensive.

Choose the first nonzero position \(j\) of \(v(n)\), defaulting
to the last position for a zero vector. Examine the other
positions \(i\) in increasing order. If \(v_i(n)=0\), use
the form \(v_i\). Otherwise use
\[
              v_j-v_j(n)v_i(n)v_i .
\]
This vanishes at \(n\) since \(v_i(n)^2=1\).
The library has seven single-coordinate forms and two per
unordered pair. For a prime \(p\mid n\), all six forms vanish
at \(p\) exactly when \(v(p)\) lies on the line spanned by
\(v(n)\), or the last coordinate line when \(v(n)=0\).

In fact the first \(k\) tests restrict the first \(k+1\)
coordinates of \(v(p)\) to the corresponding line for the
truncated input. If the pivot lies beyond this prefix, the
first \(k\) single-coordinate equations leave the last
prefix coordinate free. In every case the line has index
\(3^k\). For \(X=2^{332192870}\) it suffices to enforce
this for \(p\le\sqrt X\). A larger factor can occur just
once and then its vector is the input vector minus those
of the other factors with multiplicities.

## Why a single cubic realizes each form

For a library form \(\ell\) let \(d\) be the product of
its one or two moduli. Let \(\xi\) be a primitive \(d\)-th
root of unity and put
\[
 Y_r=\sum_{\substack{a\bmod d,\ (a,d)=1\\\ell(v(a))=r}}\xi^a,
 \qquad f_\ell(X)=\prod_{r\in\mathbf F_3}(X-Y_r).
\]
Only coordinates used in \(\ell\) enter this expression.
The Galois action permutes the periods by translation.
Consequently the monic cubic has integer coefficients.
The replay constructs all of them in
\(\mathbb Z[Z]/(\Phi_d(Z))\) and checks every coefficient
is constant, the constant terms are nonzero, the discriminants
are positive squares and every prime dividing a conductor,
constant term or discriminant is at most 4,007. For example,
the first three single-coordinate polynomials are
\[
 X^3+X^2-2X-1,\qquad X^3-3X+1,\qquad X^3+X^2-4X+1.
\]

At every prime of the screened labels, Frobenius sends
\(Y_r\) to \(Y_{r+\ell(v(p))}\). Distinctness persists by
the discriminant check. The cubic has exactly three roots
when \(\ell(v(p))=0\), zero otherwise. They lift uniquely
at every power by simplicity. Over \(n\) the count is
therefore **zero or \(3^{\omega(n)}\)**. Root existence
and odd parity are the same decision here.

## Two quadratic observations suffice for one decision

For \(f=X^3+aX^2+bX+c\) from the library, take
\[
      Q_1=y-x^2,\qquad Q_2=xy+a x^2+b x+c.
\]
The parity of the number of \(x,y\bmod n\) where **both**
\(Q_i\) are nonzero equals the root parity. Inclusion and
exclusion start with \(n^2\) points. There are \(n\)
zeros of the first quadratic, and \(\varphi(n)\) zeros of
the second since \(c\) is a unit, forcing \(x\) a unit
and determining \(y\). Their intersection has one point per
root. The same parity results if both values must be units.
Apply the nonzero argument over each prime field and use
CRT and the odd lift multiplicities.

In contrast, a [single quadratic with arbitrary affine unit
conditions](proth_cm58chip.md) is decided locally by matrix
ranks. A fixed finite family of those observations is eventually
constant on primes, whereas a nontrivial cyclic cubic splits
on one third of the reduced classes and remains irreducible
on the rest.

## Why merging every decision into one polynomial costs degree

Fix a line in the first \(k+1\) coordinates. Suppose a finite
list of nonconstant rational polynomials has the following
property for all sufficiently large primes splitting in
\(\mathbf Q(\sqrt{-58})\). The polynomials all have odd root
counts modulo \(p\) if and only if \(v(p)\) lies on the line. Then the product of their degrees
is at least \(3^k\), even if their splitting fields are larger
than the prescribed cyclic extensions.

Indeed remove repeated roots and use the compositum of their
splitting fields, the relevant cyclotomic fields and
\(\mathbf Q(\sqrt{-58})\). Its Galois group maps onto
\(G=\mathbf F_3^{k+1}/\text{line}\) by CRT. A Sylow
three-subgroup \(P\) still surjects onto \(G\) and fixes the
quadratic field. For the permutation module over
\(\overline{\mathbf F}_2\) on the Cartesian product of the
distinct root sets, its trace at each element of \(P\) is the
indicator of the kernel of \(P\to G\). This follows by the
Chebotarev density theorem applied to its conjugacy class,
since root counts at unramified primes are fixed point counts
outside finitely many exceptional primes.

Average over the kernel. Its odd order is invertible, so the
projection onto the kernel-invariant subspace has the same
trace condition on the quotient, now the delta function at
zero of \(G\). The quotient acts diagonally in characters.
Fourier inversion gives multiplicity one **modulo two**
for every character. The dimension is at least \(|G|=3^k\),
proving the assertion. Six independent cubics attain 729
in product degree. This is a bound on a fixed local root-count
criterion, with no time bound on evaluating it.

## Measurements and falsification

Recompute the small input \(n=1+58(2^u(3073+6i))^2\).
Discard only inputs sharing an exceptional prime of the
library, to make every comparison well defined. Use known
factors for these checks. Compute \(\deg\gcd(f,X^p-X)\)
over each prime field and independently compare it to the
discrete-log rule. Check each input by base-three Proth and
FLINT primality. These are deterministic arithmetic controls
on reduced examples, with different trial depth from the
actual prize pool.

| \(u\), inclusive index range | Eligible | Primes | Repeated factors | Composite passes after tests 1 through 6 |
|---|---:|---:|---:|---|
| 18, 0–4,095 | 3,385 | 537 | 15 | 534, 150, 44, 18, 5, 3 |
| 23, 58,117–59,140 | 846 | 99 | 6 | 150, 42, 17, 8, 1, 0 |

All 636 primes passed. Early stopping would have used
6,821 and 1,559 cubic decisions respectively. The two
quadratic counts matched direct cubic enumeration on
226 additional cases. A separate check used cosine sums
to reconstruct all 49 polynomials, checked 1,387 local
root counts through \(p=127\) and verified all 13,122
prefix ranks across 2,187 possible input vectors.

There is a 197-bit Proth counterexample to using this as a
proof. Take \(u=64,\ s=2317794331\), a wider multiplier than
in the prize pool. Then \(1+58(2^us)^2\) factors as
\[
 17135747\cdot 6187485436635306590597554184604020247647392237131307 .
\]
Both factors are prime and above \(2^{24}\). The first has
zero profile and the second has the input profile
\((2,2,0,0,1,1,1)\). Each selected cubic has nine roots.
The Proth congruence rejects the input.

Keeping that first prime and varying \(u\) gives an example
**inside the actual multiplier range** at reduced exponent
\(u=71,\ i=14240471,\ s=85445899\). This 201-bit number
has prime cofactor
\(137773846423437990194723295588824325330377891495056939\).
Each test again has nine roots. The direct Proth test rejects
this label too. The construction uses both possible roots of
\(1+58S^2\bmod17135747\) and the resulting progressions in
\(i\). Neither counterexample addresses the fixed prize exponent.

## Cost

For each univariate enumeration use \(s=1\) and check every
residue of all six cubics. The time for Proth is an average
over 2,000 calls. These timings compare the actual
implementations on the same small inputs.

| \(n\) | Root counts | CPU seconds | Proth microseconds |
|---:|---|---:|---:|
| 59,393 | 3, 3, 3, 3, 3, 3 | 0.08491 | 0.948 |
| 237,569 | 0, 0, 9, 0, 0, 0 | 0.36927 | 1.096 |
| 950,273 | 9, 9, 0, 0, 0, 0 | 1.45300 | 1.157 |

On the two larger blocks factorization and input checks took
2.689 and 4.486 CPU seconds. Proth took 0.050 and 0.017.
The six root calculations with known factors and consistency
checks took 1.713 and 0.587. The one-thread nice-19 M4 replay
used 11.991 internal CPU seconds, 28.44 elapsed and 36,732,928
peak resident bytes. The added 201-bit example took a separate
0.030 CPU seconds. Pilots and independent checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58cubic.py
~~~
