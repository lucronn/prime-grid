# Periodic paths in the complementary prime grid

For the [binary tree](grid_parallel_sqjointgold.md) at depth
\(j=332398591\), I tested all **16,360** repeating sign words of
least period at most 14 whose block has an odd number of plus signs.
A small resultant recovers the entire common divisor of the two
coordinates on every irreducible side. No resultant exceeded 67 bits.

| Side | Proper polynomial split | Common coordinate divisor | Further fixed content | Open |
|---|---:|---:|---:|---:|
| \(n=a^2+2b^2\) | 0 | 3,268 | 2,186 | 10,906 |
| \(m=c^2+4d^2\) | 1,856 | 1,968 | 502 | 12,034 |

Each split side has **no prime factor above 50.1 million digits**.
All other sides exceed 100 million digits. A nontrivial coordinate
gcd or content proves the label composite. Its other factors may still
be large. There were 7,770 paths with two open sides, 7,400 with one
and 1,190 with neither. The counts are path visits since different
words can land on the same position. Even at zero setup cost, removing
the ineligible visits from an equal-cost search of this list gives
at most \(32720/22940<1.4264\) times the throughput. Primality of the open
targets is unknown. [Replay](grid_parallel_sqjointgoldword.py)

The asymmetry of the first column holds beyond this scan. For
**every** period and partial block in this class the first quartic
is irreducible over the two-adic numbers. The proof appears below.

## The all-plus path

Write \(t_{-1}=-1,\ t_0=1,\ t_{k+1}=-t_k-2t_{k-1}\), and use
\(u=t_k,\ v=t_{k-1}\). Substitution into two successive plus moves
gives the state and norm at depth \(2k\)
\[
 (u^2+2uv+2v^2,-uv,u^2,v^2),\qquad u^2+uv+2v^2=2^{k+1}.
\]
Here \(m=u^4+4v^4=((u+v)^2+v^2)((u-v)^2+v^2)\).
Both factors exceed one for \(k\ge2\) since a unit factor forces
\(|v|=1,\ u=\pm v\), which forces \(k=0\) or \(k=1\) by the norm identity.

At depth \(2k+1\) the coordinates are
\[
 (u^2+2uv+4v^2,u^2,u(u+2v),-uv),
 \qquad m=u^2(2^{k+3}-3u^2).
\]
The cofactor equals \((u+2v)^2+4v^2\ge5\). The Lucas identity
\(V_{k+2}^2+7u^2=2^{k+4}\), using the power sum of the roots of
\(X^2+X+2\) for V, puts \(|u|=1\) among the solutions of the
Ramanujan–Nagell equation. Its possible exponents are \(3,4,5,7,15\).
The recurrence verifies \(k=0,1,3,11\) here. Thus this word gives
no prime pair from depth 24 onward.
[Ramanujan–Nagell equation](https://en.wikipedia.org/wiki/Ramanujan%E2%80%93Nagell_equation)

At the target \(k=166199295\), \(23\mid u\). The first label gives
\[
 n=18\bmod27,\qquad n=1034\cdot3643\bmod3643^2,\qquad
 n/3643=6\bmod7 .
\]
The last two facts, with 3,643 prime and six a nonsquare modulo seven,
exclude every prime times a square. Hence this particular path lands
at an **unmarked** position. The factor three alone has even exponent.

## Reducing a repeated block to two Lucas terms

Let \(P\) be the product of the r moves
\(T_s(a,b,c,d)=(a+2sd,c,a-2sd,b)\) in their application order.
Write \(D=\operatorname{diag}(1,2,1,4),\ Q(z)=z^\top Dz\),
\(L=2^r,\ \tau=\operatorname{tr}P\). Then \(P^\top DP=LD\).
Each move has determinant \(-4s\), so \(P/\sqrt L\) reverses
orientation. Its eigenvalues after rescaling back are
\(\sqrt L,-\sqrt L,\alpha,\beta\), with
\(\alpha+\beta=\tau,\ \alpha\beta=L\). All move matrices coincide
modulo two, and their powers have trace one there. Thus \(\tau\)
is odd and \(\tau^2<4L\), giving four distinct eigenvalues.

Put \(j=2rk+h,\ 0\le h<2r\), and let S apply the first h moves of
the repeated block. Take \(U_0=0,U_1=1,U_{k+2}=\tau U_{k+1}-L U_k\),
\(X=U_{k+1},Y=U_k\). Then
\[
 X-\beta Y=\alpha^k,\quad X-\alpha Y=\beta^k,\quad
 X^2-\tau XY+LY^2=L^k .
\]
With \(z=(1,1,1,1)^\top\), the final vector \(SP^{2k}z\) consists of
four homogeneous quadratic forms in X,Y. Indeed its eigencomponents
are multiplied by the squares of the first two expressions or by
the third. Equivalently, putting \(P^\dagger=D^{-1}P^\top D=LP^{-1}\),
the coefficient vectors before applying S are
\[
 z,\qquad (P-P^\dagger-\tau I)z,\qquad (P^\dagger)^2z .
\]
These expressions agree on each eigenspace. To see integrality,
the adjoint of one move sends \((a,b,c,d)\) to
\((a+c,2d,2b,s(a-c)/2)\). After one, two and three adjoint steps
from z the vectors are \((2,2,2,0),(4,0,4,0),(8,0,0,0)\);
the remaining adjoints preserve integrality by their transposed
integer matrices on D times the vector. The replay obtains the
same three coefficients by sampling \(k=0,1,2\) with the suffix S
always applied last.

For coordinate forms
\(f=aX^2+bXY+cY^2,\ g=uX^2+vXY+wY^2\), let
\[
 R=\left|(aw-cu)^2-(av-bu)(bw-cv)\right| .
\]
This is the absolute Sylvester determinant. If \(R\ne0\), the
adjugate expresses \(RX^3\) and \(RY^3\) as combinations of f,g.
Since consecutive U terms are coprime by the recurrence and odd
trace, \(\gcd(f,g)\mid R\). Therefore this gcd is exactly the gcd
of R and the two values computed modulo R. The doubling formulas
\(U_{2k}=Y(2X-\tau Y),\ U_{2k+1}=X^2-LY^2\) cost logarithmically
many steps. A zero resultant gives a common factor, hence a split
quartic. Content means the gcd of the quartic's integer coefficients.

## Sizes of the actual values and factors

All scanned quadratic coefficients have magnitude below \(2^{23}\).
For \(Z=\max(|X|,|Y|)\),
\(Z^2\ge L^k/(1+|\tau|+L)>2^{j/2-30}\).
The adjugate entries have magnitude at most \(6(2^{23})^3\).
Thus \(\max(|f|,|g|)\ge Z^2/(24\cdot2^{69})\) when \(R\ne0\).
The resulting norm exceeds \(2^{332398383}\).

For the upper bound the geometric sum for the Lucas terms gives
\(Z\le(k+1)L^{k/2}<2^{83099676}\). All nonconstant irreducible
factors of the split quartics have degree at most two. A rational
linear factor of a sum of two squares must occur with multiplicity
at least two because both coordinates vanish there. This also applies
at infinity when the dehomogenized degree falls. The replay verified
the factor degrees and a bound \(2^{45}\) on their absolute coefficient
sums and the contents. Each prime divisor of any split value is
therefore below \(2^{166199397}\).

## Why the first quartic cannot split

Work over \(\mathbf Q_2\). The roots of the trace quadratic are now
distinct lifts of 1 and 0 modulo two. Write \(\alpha\) for the unit
root. Let \(z_+,z_-,z_0\) be the projections of z to the
\(\alpha,\beta\) eigenspaces and their common complementary plane
respectively. The latter is the kernel of \(P^2-LI\).
Put \(A=Sz_+,\ B=Sz_0,\ C=Sz_-\). Under the invertible substitution
\(x=X-\beta Y,\ y=X-\alpha Y\), the coordinate vector becomes
\[
                    Ax^2+Bxy+Cy^2 .
\]
Use the inner product with matrix D. The two eigenlines are isotropic,
and B is orthogonal to both. The projections satisfy
\[
 \text{each component of A is odd},\qquad
 C=2^h(8r_1,8r_2,16r_3,4r_4)^\top\quad(r_i\text{ odd}),\qquad
 Q(B)/2^{h+3}=3\bmod8 .
\]

Indeed \(z_+=\lim_{\ell\to\infty}P^{2^\ell}z\), since the unit root
to these powers tends to one and all other powers decay. Every move
preserves oddness. Similarly \(z_-=\lim(P^\dagger)^{2^\ell}z\).
In computing \(Sz_-\), the last h adjoint steps cancel S for a
factor \(2^h\). The other adjoint steps are ordinary transpose
steps on D times the vector:
\[
                 (a,b,c,d)\mapsto(a+c,d,b,2s(a-c)).
\]
Starting at \(Dz=(1,2,1,4)\), the first three steps give \((8,0,0,0)\).
After six or more steps the result is
\(8(r_1,2r_2,2r_3,2r_4)\), all \(r_i\) odd; at even lengths
\(r_1=1\bmod4\), because it starts at one at length six and
changes by two modulo four each step. Applying \(D^{-1}\) gives
the required form of C. At \(h=0\) the length is even, so
\(\langle z,z_-\rangle/8=1+2+2+2=3\bmod4\). Hence
\(Q(z_0)=8-2\langle z,z_-\rangle=8(3\bmod8)\). S multiplies the
norm by \(2^h\).

Remove the largest common power of two from B to get a primitive
two-adic vector \((a,b,c,d)\). Orthogonality to C and A forces
a,c even. If b is odd then its norm has valuation one.
The congruence on \(Q(B)\) gives
\[
       1+2(a/2)^2+2(c/2)^2+2d^2=3\bmod8.
\]
Exactly one of \(a/2,c/2,d\) is odd. Orthogonality to A after
division by two makes one of \(a/2,c/2\) odd; orthogonality to
\(C/2^{h+3}\), again after division by two, forces \(a/2\) odd.
If b is even then d is odd. The same orthogonality conditions modulo
four give \(a=c=2\bmod4\). Now the norm has valuation two and its
quotient by four is \(3+2(b/2)^2=3\bmod8\), forcing \(4\mid b\).
Consequently the removed power in both cases is \(2^{1+\lfloor h/2\rfloor}\).
The odd-b case occurs for even h and the even-b case for odd h.

Let \(\delta=\sqrt{-2}\) and \(\ell(v)=v_1+\delta v_2\). The quadratic
with coefficients \(\ell(A),\ell(B),\ell(C)\) has discriminant
\(\Delta=\ell(B)^2-4\ell(A)\ell(C)\).
The rational component of \(\Delta/2^{h+3}\) is **5 modulo eight**.
Indeed the B term contributes \((a^2-2b^2)/2\) for even h and
\((a^2-2b^2)/4\) for odd h. Both are one modulo eight. The remaining
term contributes four modulo eight.

If \(\Delta\) were a square in \(\mathbf Q_2(\delta)\), removing a
square would leave a square with rational component five modulo eight
for odd h, or three modulo eight for even h, using
\(\delta^2=-2\) for the extra factor of two. A square
\((s+t\delta)^2\) with unit rational component must have s odd
and t integral because \(s^2,2t^2\) have distinct valuations.
Its rational component is one or seven modulo eight. This contradiction
proves irreducibility of the quadratic over the extension. Its
conjugate is distinct up to scalars because the first two components
of A are odd while those of the primitive B have different valuations.
Their product is therefore irreducible over \(\mathbf Q_2\).
The argument concerns polynomial factorization; individual integer
values can and do have divisors.

## Controls

Through period ten the replay checked the discriminant congruence at
all 18,268 partial-block phases. At depths 63, 95 and 127 it independently
iterated all 1,012 shorter-period paths, compared the four coordinates
and checked the exact gcd at every nonsingular side.

| Depth | Gcd checks | Open sides | Prime sides by FLINT |
|---:|---:|---:|---:|
| 63 | 1,910 | 1,434 | 82 |
| 95 | 1,867 | 1,406 | 66 |
| 127 | 1,815 | 1,407 | 46 |

All 194 prime visits survived. The share of primes increased from
3.19% over all 6,072 visits to 4.57% over 4,247 retained visits.
These controls give no prime probability at the target depth.
The one-thread replay took 1.28 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldword.py
~~~
