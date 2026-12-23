# One prescribed Gaussian digit for the base-three test

All 6,553,600 raw labels in the product grid admit one deterministic
base-three checkpoint. Its target is a single Gaussian unit at index
**738,755** or **1,787,331** in the candidate's complex radix. The
checkpoint saves 22 terminal binary squares out of over 332 million.
Computing its target takes only the two coordinates modulo three.
The modular power leading to the comparison remains unevaluated for
the prize labels.

[Replay](grid_affine_word_twist_proof.py) ·
[Related binary orientation](grid_affine_word_orientation.md) ·
[Earlier degree-32 norm](construction_gaussian_twist.md)

## Candidate and exact criterion

Write
\[
 m=2^j,\quad M=4m,\quad w=2^k z,\quad z=a+bi,\quad
 \alpha=1+i w^m,\quad N=|\alpha|^2 .
\]
Use \(j\ge4,\ k\ge j+4,\ P=|z|^2<2^k,\ 3\nmid P\).
The product grid takes \(j=21,k=54\). Each z is a product of two
Gaussian primes. Their norms are from the first 1,280 and next 1,280
rational primes congruent to one modulo four above 38,570,000.
The endpoints are 38,570,069 through 38,615,141 and 38,615,149
through 38,659,981. Use positive odd real part and both signs of the
even imaginary part for each factor.

For the signed representatives \(u=x+yi=w\bmod3\) with
\(x,y\in\{-1,0,1\}\), put
\[
 A=(3^m-1)/M,\qquad
 C=
 \begin{cases}
 -x-yi & xy=0,\\
 x i^{[x=y]} w^{m/2} & xy\ne0 .
 \end{cases}
\]
Because \(w^m=i\bmod\alpha\), the expression \(w^{-A}C\)
reduces to a Gaussian unit times \(w^r,\ 0\le r<m\).
Compute A modulo M by reducing \(3^m\) modulo \(M^2\) before
subtracting one and dividing. The criterion is
\[
 \boxed{\displaystyle
 N\text{ prime}\quad\Longleftrightarrow\quad
 3^{(N-1)/M}=w^{-A}C\pmod{\alpha}.}
\]
Equivalently, the ordinary integer Euler test
\(3^{(N-1)/2}=-1\bmod N\) decides primality.

For the production parameters, \(A=6601277\bmod8388608\).
Counting the raw pairs by their coordinate residues gives the table
below. The zero-based positions are for the radix w before any
subdivision into shorter digits. Rotating z by a unit preserves N
and can permute the units.

| r | Unit 1 | Unit i | Unit −1 | Unit −i |
|---:|---:|---:|---:|---:|
| 738,755 | 819,177 | 819,595 | 819,595 | 819,177 |
| 1,787,331 | 818,616 | 818,789 | 819,862 | 818,789 |

### Why either pass suffices, including nonprimitive coordinates

Write \(z=(1+i)^e z_0\) with \(P_0=|z_0|^2\) odd. For the production
grid \(e=0\). Since \(8\mid m\), we have
\(w^m=X z_0^m\) with \(X=2^{km+em/2}\).
Put \(L=P_0^m<X,\ D=\operatorname{Im}(z_0^m)\).
Then \(N=1-2DX+LX^2\) with \(|D|\le\sqrt L\).
Since \(w^m=1\bmod3\) in \(\mathbf F_9\),
\(N=2\bmod3\) and \(N=1\bmod4\). At a prime N quadratic
reciprocity gives the Euler sign −1.

The exponent on w after absorbing C is odd. Raising a successful
checkpoint to \(M/2\) gives \(\alpha\mid 3^{(N-1)/2}+1\).
Taking norms shows N divides the square of this integer. Thus every
rational prime q dividing N sees the Euler sign −1, including when
the coordinates of \(\alpha\) have a common factor. As X divides
\((N-1)/2\), the order of three modulo q is divisible by \(2X\).
An ordinary Euler pass gives the same condition.

If N were composite, write it as \((1+2Xv)(1+2Xt)\) for positive
integers v and t by grouping its prime factors. Hence
\[
                   v+t+2Xvt=LX/2-D .
\]
As \(L=1\bmod4,\ |D|<X/2\), we have \(vt<(L+1)/4\) and
\(v+t\le vt+1\le(L+3)/4\). Yet \(v+t=X/2-D\bmod 2X\),
whose least nonnegative representative exceeds \((L+3)/4\)
since \(X/2-\sqrt X>(X+3)/4\) here. This is a contradiction.

In particular, the code can compare the checkpoint without any
inversion. For \(\alpha=U+iV\), an integer output t and target
\(c+di\), check that both \((t-c)U-dV\) and \((t-c)V+dU\) vanish
modulo N. This tests whether \((t-c-di)\bar\alpha/N\) is integral.

## Why a prime gives the stated target

Take a primitive M-th root \(\zeta\) with \(\zeta^m=i\) and
\(K=\mathbf Q(\zeta)\). For \(\pi=1-w\zeta^{-1}\),
\[
           \mathrm N_{K/\mathbf Q(i)}(\pi)=1+i w^m=\alpha .
\]
Indeed the m conjugates of \(\zeta\) over the Gaussian field solve
\(Y^m=i\). If N is prime then \(\pi\) generates a prime ideal of
norm N, the quotient is the prime field and \(\zeta=w\) there.
The restriction of reduction to the Gaussian integers has kernel
\((\alpha)\) by the norm and the displayed identity.

At the dyadic place with \(v(2)=1\), \(v(\pi-1)\ge k\).
Thus \(v(\log(\pi)/M)\ge k-j-2\ge2\) and
\(\pi=\exp(\log(\pi)/M)^M\) is a local M-th power.
The infinite places are complex and \(3\nmid N\). Power reciprocity
by the Hilbert product formula gives
\[
                         (3/\pi)_M=(\pi/3)_M .
\]
The left side reduces to \(3^{(N-1)/M}\) modulo \(\pi\).
[Milne, Class Field Theory, VIII §§5.7–5.11](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

The order of 3 modulo M is m by \(v_2(3^{2^j}-1)=j+2\).
The primitive M-th roots over \(\mathbf F_3\) split into two
Frobenius orbits represented by \(\xi,\xi^{-1}\), since −1 is
outside the subgroup generated by 3 modulo eight. Put
\(I=\xi^m,\ u=x+yI\) in \(\mathbf F_9\). The second orbit sees
\(x-yI=u^3\), and transporting its output back inverts its root
of unity. The product at 3 therefore reduces in the first embedding to
\[
          \left(\frac{1-u\xi^{-1}}{1-u^3\xi}\right)^A .
\]
Here \(A=5\bmod8\), starting at \(m=4\) and using
\(A_{2m}=A_m(1+2mA_m)\). When \(xy=0\) we have \(u^4=1\),
so the ratio is \(-u\xi^{-1}\) and the result is \(-u\xi^{-A}\).

When \(xy\ne0\), we have \(u^4=-1,\ u^3=-1/u\).
Write \(s=\xi/u\), a primitive M-th root. The product is
\[
             u\xi^{-A}\left(\frac{1-s}{1+s}\right)^A .
\]
Since \(3^{m/2}=1+M/2\bmod M\), \(s^{3^{m/2}}=-s\).
As \((1-s)^A\) is an M-th root of unity, the ratio to power A
is \((1-s)^{AM/2}=\mathrm N_{\mathbf F_{3^m}/\mathbf F_3}(1-s)\).
Now \(q=\xi^{m/2}=s^{m/2}\) because \(m\ge16\), and
\(\tau=q+q^3=q(1+I)\) belongs to \(\mathbf F_3\).
The minimal polynomial of s has degree m and is
\(Y^m-\tau Y^{m/2}-1\), by substitution. Its value at one gives
the norm \(-\tau\). Finally \(-\tau u=xqI^{[x=y]}\)
in characteristic three, proving the second case of C.
These identities determine the root of unity uniquely since
\(3\nmid M\). Reduction at \(\pi\) now gives the target.

## A bound one more square back

For a prime label, suppose that the square root required at the next
shorter exponent is expressible as \(F(w)/G(w)\bmod\alpha\) for
Gaussian integer polynomials of degrees below m, with \(G(w)\)
a unit. Write the target as \(w^e\) for odd \(0<e<M\).
Then
\[
 \sum_{\nu=0}^{m-1}(|F_\nu|^2+|G_\nu|^2)
       \ \ge\ |\alpha|^{1/m}\ \ge\ |w|-1.
\]
Indeed \(F(\zeta)^2-\zeta^eG(\zeta)^2\ne0\). The degree bound
ensures \(G(\zeta)\ne0\), and a square root of \(\zeta^e\) would be
a primitive \(2M\)-th root, of larger field degree. The displayed
difference belongs to \((\pi)\), so its relative norm to the
Gaussian field is a nonzero multiple of \(\alpha\).
For each of the m complex embeddings fixing i, bound its magnitude
by \(|F|^2+|G|^2\) evaluated at that embedding. The geometric mean
is at most their arithmetic mean, equal to the coefficient sum above
by orthogonality on the m roots of \(Y^m=i\).

At the production parameters \(|w|-1>2^{79}\). Two length-m vectors
with both real and imaginary magnitudes at most \(2^{28}\) have
sum at most \(4m2^{56}=2^{79}\). Thus even a ratio of such vectors
cannot supply the next checkpoint. This restriction concerns the
specified coefficient bound.

## Checks and possible trial primes

If a split prime q divides N then one of the reductions of w at q
has order \(4m\), hence \(q=1\bmod 4m\). If q is inert, w has that
order over \(\mathbf F_{q^2}\). Since \(v_2(q-1)=1\), write
\(q+1=2m j'\). The extra condition
\(2^{2k}P=w^{q+1}=(-1)^{j'}\bmod q\) uses only the small norm.

The replay evaluated the two characteristic-three symbols independently
for both orbits and all eight residues at \(m=16,32,64,128,256\).
All 80 checks agreed. The following controls use all odd a from 1 to
35, all even b from −34 through 34 and \(j+4\le k\le j+8\),
subject to \(P<2^k,\ 3\nmid P\). Both tests agreed with FLINT
on every input. In both rows, proven primes realized all eight
residue classes for w modulo three.

| m | Inputs | Nonprimitive \(\alpha\) | Primes |
|---:|---:|---:|---:|
| 16 | 1,739 | 59 | 20 |
| 32 | 2,216 | 54 | 20 |

The nonprimitive examples include \(z=9+2i,k=8,m=16\) with
\(\gcd(U,V)=193\) split and \(z=9+16i,k=9,m=16\) with
\(\gcd(U,V)=31\) inert. At \(z=5-8i,k=8,m=16\) the prime
has 360 bits and the target is \(w^{11}\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist_proof.py
~~~
