# Computing the complete unit parity table by combining norms

The [unit parity test](grid_parallel_squnit.md) can be evaluated without visiting any unit of the product P. I computed the whole table for a 111-bit product of five composite labels by combining separate norm sums. It had **120 nonzero entries** at depth five. Adding a sixth label, the prime 1,237,843, made every entry zero. An independent squarefree-divisor calculation matched every bit.

The producer still scans over a square-root-sized range for each label. Direct integer divisor enumeration was faster on the reduced examples. At the certified depth \(h=62877110\), a nonzero answer also has a large intrinsic rank under a natural cyclic action. The normalized field sum has binary conjugate rank **greater than \(2^{99657859}\)**, even after the full sum is taken. These calculations leave the actual row results open. [Replay](grid_parallel_squnitsum.py)

## A universal map out of a cyclic group

Write \(Q=3^h,\ L=Q/3\), and use \(k(d)=\log_4(d\bmod Q)\bmod L\) for each positive divisor d of a label product. This exists since every prime factor is 1 modulo three. In \(\mathbb F_2[Z]/(Z^L-1)\) define
\[
 C_P=\sum_{d\mid\operatorname{rad}(P)} Z^{k(d)}
     =\prod_{p\mid P}(1+Z^{k(p)}).
\]
For pairwise coprime labels \(N_i\), the product of their \(C_{N_i}\) by cyclic convolution is exactly \(C_P\). The [address rows](grid_parallel_sqaddress.md) have the required coprimality within a row.

For \(0\le i<L\), lift \(4^i\bmod Q\) to the odd residue \(d_i\bmod 2Q\) and take \(j_i\) to be its least positive inverse modulo \(2Q\). Make the column
\[
 B_i(X)=\sum_{j=0}^{j_i-1} X^{jd_i}\pmod{X^Q-1,\,2}.
\]
The complete parity vector, written as a polynomial, is
\[
 S_P(X)=\sum_i [Z^i]C_P\ B_i(X).
\]
Indeed, inclusion–exclusion supplies a progression of length \(P/d\) for each squarefree divisor d. Since \(P=1\bmod 2Q\), the length equals \(j_{k(d)}\bmod 2Q\). Two complete periods cancel. The column matrix has rank L by the argument below, so one may also recover the codes from separate parity vectors and combine them without knowing any factors.

## Getting every squarefree divisor from the row norm

For one label put \(U=uY-2,\ z=vY,\ N=(U^2+3z^2)/4\). Enumerate
\[
   a^2+3b^2=N,\qquad a>0,\quad b\in\mathbb Z,\qquad
   d=\gcd(N,za-Ub).
\]
Include imprimitive representations. The d values are exactly the positive divisors of N, each once.

To see this, in the Eisenstein integers write \(\pi=(U+z\sqrt{-3})/2\). Its norm is N and \(\gcd(U,z)=1\). For each \(p^e\parallel N\), exactly one of the two conjugate primes above p occurs in \(\pi\), with exponent e. A norm element \(\gamma=a+b\sqrt{-3}\) assigns j copies to that prime and \(e-j\) to its conjugate, independently for each p. Every assignment has one representative of this form with \(a>0\). Indeed, reduction modulo two lets one rotate a generator to 1 by a unit uniquely up to sign, which makes the two coordinates integral. The real coordinate cannot vanish because three does not divide N. These labels are nonsquares by the [proper-power argument](grid_parallel_sqangular.md).

Modulo the chosen prime to exponent e, \(z\gamma=za-Ub\). Since z is a unit there, the gcd extracts exactly \(p^j\). This proves the bijection. Retaining the divisors with no nontrivial square divisor, tested against the same list, gives exactly \(C_N\).

There is a simpler variant for only the zero decision. Using primitive pairs alone retains the divisors with \(\gcd(d,N/d)=1\), hence computes
\[
 C_N^{\rm prim}=\prod_{p^e\parallel N}(1+Z^{e k(p)}).
\]
At any certified depth, \(p^e=1\bmod Q\) is impossible for a proper prime power divisor, and no label is a proper power. Therefore the product of these primitive codes is zero precisely when a prime label occurs. For the converse evaluate at a primitive L-th root in characteristic two. Each factor is nonzero unless \(p^e=1\bmod Q\). When the label is squarefree the primitive code equals the original one. Repeated factors can change the bits. For instance \(2107=7^2\cdot43\) gives distinct codes at depth three, both nonzero.

## Exact conjugate rank after complete summation

Let \(\zeta\) be a primitive Q-th root in characteristic two, \(T(x)=x^4\), \(w=(1+\zeta)^{-1}\), and
\[
 V_P=\frac{S_P(\zeta)}{1+\zeta}=C_P(T)w.
\]
The latter identity follows by summing each column geometrically. Over the binary field the T-conjugates of w have rank exactly L. For \(0\le j<h\) project using
\[
 R_j=\sum_{i=0}^{L/3^j-1} T^{i3^j},
 \qquad R_j w=\frac{1}{1+\zeta^{L/3^j}}.
\]
The conjugates in this sum replace \(\zeta\) by its multiples by all \(L/3^j\)-th roots of unity. The rational function identity follows from the logarithmic derivative of \(1+x^{L/3^j}\), since the exponent is odd. As \(T^L=1\) with L odd, \(R_j\) keeps exactly the components of orders dividing \(3^j\). The first projection is nonzero and consecutive projections differ, so every order occurs. For \(j\ge1\), \(\Phi_{3^j}\) is irreducible over \(\mathbb F_2\) since two has order \(2\cdot3^{j-1}\) modulo \(3^j\). Thus the annihilating polynomial of w has every factor of \(Z^L-1\), proving the rank claim and independence of the columns \(B_i\).

Put \(m=\max_{p\mid P}v_3(p-1)\). If \(m\ge h\), the parity vector is zero. Otherwise the product \(C_P(T)\) kills exactly the components of orders dividing \(3^{m-1}\), since \(v_3(4^k-1)=1+v_3(k)\). Consequently
\[
 \operatorname{rank}_{\mathbb F_2}\{T^i V_P:0\le i<L\}
       = L-3^{m-1}\ \ge\ 2L/3 .
\]
In particular \(V_P\) is moved by \(T^{L/3}\). Inversion of \(\zeta\) fixes \(V_P\), since \(x\mapsto P-x\) on the units gives \(S_P(\zeta^{-1})=\zeta^{-1}S_P(\zeta)\). Hence the nonzero normalized sum has degree L over the binary field. The unnormalized value \(S_P(\zeta)\) has degree **\(2L\)**. Inversion is a Frobenius power, so the field generated by the value contains its inverse-character conjugate, whose ratio with the value recovers \(\zeta\).

This rank concerns linear representations of the complete orbit. A symbolic circuit or an algorithm that computes a single zero decision directly might bypass it.

## Controls and timing

The [single-threaded program](grid_parallel_squnitsum.py) checked 111 reduced labels. Norm enumeration and direct divisor enumeration gave identical lists. The exact codes matched the independently expanded unit tables, including 25 literal unit traversals. Ten labels had repeated prime factors and all ten had different primitive and exact codes, with the same zero decision. The actual primitive-field orbit lengths and binary ranks also agreed.

For the last two rows below use \(Y=243,\ u=9\) and \(v=3,7,9,11,13\), then add \(v=1\). The smaller products use \(Y=27\). Each time for a norm or divisor method averages five evaluations, including conversion to the full table. The one-time column setup took 0.026–0.051 ms at depth three and 1.25–1.49 ms at depth five. The two small products were also recovered from their separate unit tables by inverting the column map.

| Product or addresses | h | Nonzero bits | Rank | Norms, ms | Divisors, ms | Direct units, ms |
|---|---:|---:|---:|---:|---:|---:|
| \(703\cdot2107\) | 3 | 14 | 6 | 0.0156 | 0.0066 | 62.07 |
| \(703\cdot5077\) | 3 | 0 | 0 | 0.0088 | 0.0046 | 150.68 |
| Five addresses | 5 | 120 | 54 | 0.4732 | 0.2948 | — |
| Six addresses | 5 | 0 | 0 | 0.4702 | 0.2810 | — |

Even a single prize-size label has \(\lfloor\sqrt{N/3}\rfloor>2^{166096406}\) positive b positions for this implementation. The measured savings against literal enumeration do not make the norm scan practical at that size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_squnitsum.py
~~~
