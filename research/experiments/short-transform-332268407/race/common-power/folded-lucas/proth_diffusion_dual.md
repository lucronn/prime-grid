# Trace-dual selectors for the first theta residue

The Hasse basis of the [theta section](proth_diffusion_trace_ratio.md)
has a simple trace-dual basis. Invert the single series \(H\)
before reading its coefficients. Pairing against this inverse
recovers the whole input polynomial. One chosen coordinate only
requires the corresponding inverse coefficient.

For the first label, the exact single-bit tester for arbitrary
polynomial weights on the actual shifted inputs has minimum
conjugate rank **\(2^{166096403}+1\)**. With constant weights,
the theta-axis gap and a residue calculation give a tester of rank
at most **\(2^{166096381}+1\)**. Its scalar weights use at most
**249,144,573 bits** of the inverse unit \(A\) at very large
indices. Evaluating those bits remains the computational problem.
[Replay](proth_diffusion_dual.py)

## A reciprocal series gives the dual

Work over the perfect closure \(K\) of
\(\overline{\mathbf F}_2(t)\) with
\(t=t(q)=\sum_{n>0\ {\rm odd}}q^{n^2}\). Put \(y=t^8\),
\(D=2^b,\ M=8D\). Let \(L/K\) be the
[cyclic theta extension](proth_eta_field.md) of degree \(D\).
Use the [inverse unit](proth_diffusion_ghost.md)
\(A(x)=(x/Q(x))^{1/8}\), with \(Q\) the compositional inverse of
\(t\). Thus \(t/A(y)=q\).

Retain the original powers in the residue \(1+8r\bmod M\)
of \(t\) and \(t S(y)\), calling the series \(Y_r,J_r\)
respectively, where \(S(y)=\sum_{a\ge0}y^{2\cdot4^a}\).
In \(L[W]/(W^D)\) put
\[
 H(W)=\frac{A(y(1+W))}{A(y)},\quad
 X(W)=\frac{H(W)^8}{1+W},\quad
 \psi(W)=\frac{H(W)}{1+W}.
\]
The [inverse substitution formulas](proth_diffusion_trace_ratio.md)
give, for a polynomial \(P\) over \(K\),
\[
 N_r(P)=[W^{D-1}]\psi(W)X(W)^rP(W),\qquad
 N_0(1)=Y_0/t,\qquad \sigma_r N_0(P)=N_r(P).
\]
Here \(\sigma_r\) corresponds to the unit \(1+8r\) modulo \(M\).
The same substitution gives
\(\sigma_r H(V)=H(V)X(V)^r\), by taking the reciprocal of
\(\sigma_r g=g^{1+8r}\) there.

For a second variable \(V\) modulo \(V^D\) one obtains
\[
 \boxed{\operatorname{Tr}_{L/K}\left(\frac{N_0(P)}{H(V)}\right)=P(V).}
                                                                    \tag{1}
\]
In fact the sum over \(r\) inside the \(W\) coefficient is
\[
   \sum_{r<D}(X(W)/X(V))^r
        =(1+X(W)/X(V))^{D-1}
        =(1+V)(W+V)^{D-1}.
\]
For the last step divide \(1+X(W)/X(V)\) by \(W+V\). Against
\((W+V)^{D-1}\), the quotient can be evaluated at \(W=V\)
since \((W+V)^D=0\). Its value is
\(X'(V)/X(V)=1/(1+V)\). Raising to \(D-1\) gives \(1+V\).
Extracting \([W^{D-1}]\) against \((W+V)^{D-1}\) evaluates
at \(V\), so the remaining factor \((1+V)\psi(V)/H(V)\)
is one.

It follows that the basis and its trace dual are
\[
             e_j=N_0(W^j),\qquad \theta_k=[V^k]H(V)^{-1},
             \qquad \operatorname{Tr}(e_j\theta_k)=\delta_{jk}.
\]
The coefficient \(\theta_k\) is the same at every depth \(D>k\).
In particular, with \(A(x)^{-1}=\sum_i B_i x^i\), it is
\(A(y)\sum_{i:\ k\subseteq i} B_i y^i\), by Lucas' theorem.
The containment refers to binary set positions.

### Exact rank of any linear functional

For \(T=\sum c_k\theta_k\ne0\) with \(c_k\in K\), the conjugate
rank of \(T\) is
\[
                        1+\max\{k:c_k\ne0\}.                          \tag{2}
\]
Indeed the cyclic group of order \(D\) acts by a single Jordan
block, by the normal basis \(Y_r/t\). Hence there is a unique
invariant subspace of each dimension, as seen from the ideals
in \(K[Z]/((Z+1)^D)\). The rank formula in the
[theta section](proth_diffusion_trace_ratio.md) gives
\(\operatorname{rank}(e_j)=D-j\). Therefore the span of
\(e_j,\ldots,e_{D-1}\) is the invariant subspace of dimension
\(D-j\). Its orthogonal complement under the trace is the
span of \(\theta_0,\ldots,\theta_{j-1}\). This gives (2).
An individual \(\theta_k\) generates the cyclic subfield of
degree the least power of two strictly larger than \(k\).
It already belongs to that depth by truncation, while the
next smaller field has dimension at most \(k\) for \(k>0\).

### What the raw numerator returns

For \(P=S(y(1+W))\), the identity \(J_r=tN_r(P)\) follows
by linearity from the two corrected formulas in the theta
section. The scalar \(S(y)\) need not be fixed by every
automorphism. Use the indexed pairing, holding that scalar
constant throughout, to get
\[
    \sum_{r<D}(\sigma_r\theta_k)J_r/t
    =
    \begin{cases}
    S(y)& k=0,\\
    y^k& k=2\cdot4^a<D,\\
    0&\text{otherwise}.
    \end{cases}                                                     \tag{3}
\]
Thus a single coordinate pairing reads the monomial sent into
the transform. Recovering the selected coefficient of \(J_0\)
also requires the weights of the corresponding \(e_j\)'s.

## The normal basis itself

Write \(G=\{1+8r\bmod 8D:0\le r<D\}\) for the units
congruent to one modulo eight, with multiplication modulo \(8D\).
Use the notation \(Z_{1+8r}=Y_r/t\), and in the group algebra
let \(\mathcal Z=\sum_{g\in G}Z_g[g]\). It has augmentation one,
so \(\mathcal Z^D=1\). With \(\dagger\) sending \([g]\) to
\([g^{-1}]\), the trace-dual normal basis is given by
\[
       \mathcal Z^*=(\mathcal Z^{-1})^\dagger
                 =\left(\prod_{i=0}^{b-1}\mathcal Z^{2^i}\right)^\dagger .
\]
The trace of \(Z_g Z_h^*\) sums all simultaneous translations
and is the coefficient of \([gh^{-1}]\) in
\(\mathcal Z(\mathcal Z^*)^\dagger=1\). In particular the
dual element also has full rank.

For \(D\ge4\) the field has **no self-dual normal basis**.
Any such basis traces down to one in the degree-four subfield.
Indeed transitivity of trace and summing a coset of the
orthogonality equations give the smaller orthogonality equations.
For four cyclic conjugates \(v_0,\ldots,v_3\) the adjacent
pairing is
\[
          \sum_i v_i v_{i+1}=(v_0+v_2)(v_1+v_3)\ne0
\]
by linear independence. For the normalized theta basis the two
factors are the two degree-two theta sections divided by \(t\).
Their product is \(t^8=y\) by the first quadratic in the
[theta tower](proth_eta_field.md). This explains the obstruction
in the Gram matrix at every depth.

## A sharp rank for the single output with variable weights

From here put \(b=332192804,\ D=2^b,\ M=8D\) and
\(N=1+29M\). Consider the linear problem of outputting
\([q^N]tN_0(P)\) for
\[
        P(W)=\sum_{d<D} c_d(y)y^d(1+W^d),\qquad
        d=2\cdot4^a,\quad c_d\in\mathbf F_2[y].
\]
These are precisely the positive shifts in (3) with their
associated constant terms, allowing polynomial weights.
A tester is a fixed \(T\in L\) giving the same bit from
\([q^N]t\operatorname{Tr}(T N_0(P))\) for this whole class.
It may depend on the target and the depth.

Write \(A(y)=\sum_i A_i y^i\). Extracting at \(D-1\) in the
definition of \(e_d\) and applying Lucas to
\(\binom{i-1}{D-1-d}\) gives
\[
   t(e_d+e_0)=q\sum_{k\ge1} A_{kD-d} y^{kD-d}.                        \tag{4}
\]
Indeed \(d\) is a power of two, so the surviving indices before
the addition of \(e_0\) are \(0,-d\bmod D\).

At any power of two \(d\), use the formula for \(e_0\) at
depth \(d\). Its theta axis gives
\[
 \sum_{k\ge0} A_{kd} y^{kd}
  =Y_0(d)/q
  =\sum_{j\in\mathbf Z}(q^8)^{d(2d j^2+j)} .                         \tag{5}
\]
Here \(Y_0(d)\) means the residue \(1\bmod8d\) of \(t\).
The roots of one modulo \(8d\) are \(\pm1\bmod4d\).
Enumerating the signed integers \(1+4dj\) gives each positive
root exactly once. The first positive order in (5) is
\(d(2d-1)\) from \(j=-1\), so
\[
              A_{kd}=0\quad(0<k<2d-1),\qquad A_{2d^2-d}=1 .
\]
In particular \(A_{uD-d}=0\) for \(uD<2d^2\).

Let \(d_*=2\sqrt D=2^{166096403}\). All \(d>d_*\) in this
class are at least \(4d_*\), so (4) has no contribution to
the target even with arbitrary polynomial weights. The tester
\[
       T=\sum_{d\le d_*}\theta_d
                \big((e_d+e_0)\bmod y^{29D-d+1}\big)
\]
therefore works by (1). Truncation here is the power-series
expansion at the chosen branch \(q=0\), giving polynomials over
the base. This construction has rank at most \(d_*+1\).

For sharpness use
\[
     P(W)=y^{21D+d_*}(W^{d_*}+W^{4d_*}).
\]
This is allowed by taking two monomial weights. The terms at
\(e_0\) cancel. For \(d=d_*\), (4) starts at \(q y^{8D-d_*}\)
by the set bit of (5), and \(4d_*\) cannot contribute at this
precision. The requested bit is one. Every tester of rank at
most \(d_*\) annihilates this input by (2). Thus the minimum
is exactly \(d_*+1\).

## The requested coefficient with constant switches

For the actual \(J_0\) all these weights are one. The remaining
terms of \(S(y(1+W))\) with \(d\ge D\) contribute
\(S(y)^D Y_0\), since \(b\) is even. By (5) at \(d=D\),
\(Y_0\) agrees with \(q\) through the target degree.
The powers in \(S(y)^D\) are \(16D n^2\), so this tail cannot
contribute at \(N\).

For a shift \(d<D\) the series
\(t y^d(e_d+e_0)\) is the residue \(1\bmod M\) of \(t^{1+8d}\).
This follows by the inverse substitution for (3), applied to
\(P(W)=y^d(1+W^d)\). Equivalently, expand \(t^{1+8d}=q y^d A(y)\).
A power \(y^i\) with \(i\) a multiple of \(D\) has every exponent
divisible by \(M\). Otherwise its exponents have 2-adic valuation
\(3+\nu_2(i)<b+3\), since \(t\) has only odd exponents.
This gives (4) times \(y^d\) directly.

Because \(q y^{uD}=q t^{uM}\), the output weight at \(u\)
is \([q^{29}]t(q)^u\). Among \(1\le u\le29\) this equals
one exactly at \(u=5,21,29\) by expanding
\(t=q+q^9+q^{25}+O(q^{49})\). The bit from this shift is
\[
                     \bigoplus_{u=5,21,29} A_{uD-d}.                 \tag{6}
\]
A tester for constant binary switches uses the weight
\(\sum_{u=5,21,29} A_{uD-d}y^{uD-d}\) on \(\theta_d\).
Indeed the pairing supplies \(y^d\) and \(t y^{uD}\)
can replace \(q y^{uD}\) for this bit. Only the residue
\(1\bmod M\) of \(t\) enters, and it agrees with \(q\) here.
The weights of this tester are exactly the data still required
for (6).

### Removing the highest surviving shift

The inverse \(Q\) obeys \(Q(y)=q^8=y/A(y)^8\).
Take a \(d\)-th root in (5) and let \(d=d_*\). Then
\[
 A_{uD-d}=[y^{u d/4-1}]
                  \sum_{j\in\mathbf Z} Q(y)^{2d j^2+j}.
\]
For \(u=5\) there is no contribution. For \(u=21,29\) only
\(j=\pm1\) are possible by order. The \(+1\) term is excluded
by its residue modulo eight. The other uses
\(Q(y)^{2d}=y^{2d}(1+O(y^{16d}))\) and
\(Q(y)^{-1}=A(y)^8/y\), giving \(A_{(u-8)d/32}\).
This vanishes by (5) at \(d/32\).

### Removing ten more shifts by residue arithmetic

For \(d=2^{166096403-2i}\), \(1\le i\le10\), test all
\(h\in\{5,13,21,29\}\). The coefficient at \(q^{1+hM}\)
of \(t^{1+8d}\) counts, modulo two, the pairs
\[
       x^2+8d\ell^2=1+8hD,\qquad x,\ell>0\text{ odd}.
\]
Choose the sign of \(x\) so \(x=1+4dj\). Using \(D/d^2=2^{4i-2}\)
gives
\[
 \ell^2=(F-2j^2)d-j,\qquad F=h\,2^{4i-2},\qquad j=-1\bmod8.
\]
The last condition follows from oddness of \(\ell\). Also
\(|j|\le\lfloor\sqrt{F/2}\rfloor\). Outside this interval
the right side is negative since \(d>F\) and \(2j^2-F\)
is positive, exceeding \(|j|\) once \(|j|>F\).

For every admissible \(j\) at least one odd prime up to 79
makes the right side a quadratic nonresidue. The replay only
needs \(d\) modulo the small prime, computed by modular powering.

| \(h\) | Offsets ruled out | Largest prime used |
|---:|---:|---:|
| 5 | 276,325 | 71 |
| 13 | 445,558 | 73 |
| 21 | 566,296 | 79 |
| 29 | 665,475 | 79 |

By (4) the four zero bits are the combinations of
\(A_{uD-d}\) with coefficients \([q^h]t^u\).
Only \(u=5\bmod8\) with \(u\le h\) occurs and the diagonal is
one. Inverting this triangular system gives zero for all four
individual \(A\) entries. Consequently the largest shift still
needed in (6) is at most \(2^{166096381}\). There are 83,048,191
odd binary positions from 1 through 166,096,381 inclusive, giving
at most 249,144,573 input bits over the three requested labels.
The bound counts individual queries. It leaves their evaluation
and any cancellation shared between them open.

## Checks

The replay constructs the inverse rows by power-series arithmetic
and the normal dual by group convolution. At \(D=1,2,\ldots,128\)
through powers of two it checks 1,007 Hasse pairings, 255 raw
pairings against direct positive square-pair counts and 255 normal
pairings. All adjacent degree-four Gram obstructions equal \(y\).
The series precision is 257 in \(s=q^8\) after removing the first
\(q\).

Direct multiplication of the Artin–Hasse factors through degree
14,848 checks (6) against the square equation at all 18 shifts
for \(D=16,\ldots,512\) through powers of two. One is set.
The highest-shift formula also agrees with direct enumeration
at \(b=8,12,16,20,24\), including the vanishing for \(b\ge16\)
in that range.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_dual.py
~~~

One low-priority thread used 1.9941 CPU seconds in the script,
2.31 seconds elapsed and 59,539,456 bytes peak resident memory.
