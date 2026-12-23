# A base-seven checkpoint for the three surviving norm candidates

For each listed [norm-chain candidate](grid_affine_norm_chain.md),
the following deterministic equivalence uses a single target
\[
           n\text{ prime}\quad\Longleftrightarrow\quad
           7^{(n-1)/m}=a^e\bmod n .
\]
The exponents on the right are 77, 1,357 and 1,899. The checkpoint
saves **8, 11 and 11 binary squarings** respectively out of more than
332 million. It changes the exponent digits and adds target construction.
The wall-clock benefit is unmeasured. The three full-size modular
powers remain unevaluated.

[Short-parameter replay and reduced tests](grid_affine_norm_witness.py)

| m | a modulo 21 | Dyadic i | Cubic c | e | Full Euler exponent bits | Checkpoint exponent bits |
|---:|---:|---:|---:|---:|---:|---:|
| 768 | 16 | 77 | 2 | 77 | 332,192,810 | 332,192,802 |
| 3,072 | 9 | 333 | 1 | 1,357 | 332,192,811 | 332,192,800 |
| 6,144 | 9 | 1,899 | 0 | 1,899 | 332,192,810 | 332,192,799 |

## The target determines primality

Use \(m=3D,\ D=2^j,\ t=D/2,\ a=2^s u,\ y=a^t\) and
\(n=y^2-y+1\). Here \(a=2\bmod7\) and \(s>2j\). The
[base-seven proof](grid_affine_norm_chain.md#why-base-seven-alone-suffices)
gives the equivalence with \(7^{(n-1)/2}=-1\bmod n\).
Every prime divisor is one modulo m and \(a^{m/2}=-1\bmod n\).
All three e are odd. Raising a passing checkpoint to \(m/2\) proves
the ordinary base-seven congruence, even for an unknown n.

For necessity suppose n is prime. The next two calculations give
\[
    7^{(n-1)/D}=a^{3i},\qquad
    7^{(n-1)/3}=a^{Dc}\pmod n .
\]
Choose \(e=i\bmod D,\ e=c\bmod3\). The quotient of
\(7^{(n-1)/m}\) by \(a^e\) has both cube and Dth power one, hence
equals one. For the three targets the ordinary integer values
\(a^{77},\ (y-1)a^{333},\ ya^{875}\) suffice, using \(y^2=y-1\bmod n\).

## The dyadic component across all primes above seven

Let \(\zeta\) be a primitive mth root, \(K=\mathbf Q(\zeta)\) and
\(\pi=1-a\zeta^{-1}\). Its norm is \(\Phi_m(a)=n\), so under the
prime assumption it generates a prime ideal with residue field
\(\mathbf F_n\) and \(\zeta=a\bmod\pi\). At each place above two
\(\pi\) is a Dth power. Apply Hensel to \(T^D-\pi\) at one, since
the valuation of \(1-\pi\) is s times that of two and the derivative
has valuation j times that of two. The complex places give no
correction either. Power reciprocity gives
\[
                 (7/\pi)_D=(\pi/7)_D .
\]
Here the symbol at a prime ideal of norm Q reduces to the numerator
raised to \((Q-1)/D\), and the symbol at a product multiplies the local
symbols. The cited theorem uses the product of local Hilbert symbols at
the infinite places and those dividing D as its correction.
[Milne, Class Field Theory, VIII.5.7–5.11](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

For the degrees in the replay, \(f=\operatorname{ord}_m(7)=D/8\).
The primitive mth roots in characteristic seven split into eight
Frobenius orbits of size f. Let R contain one k from each orbit of
multiplication by seven on the units modulo m. With
\(z=Z\bmod\Phi_m(Z)\) over \(\mathbf F_7\), form
\[
 C(z)=\left[\prod_{k\in R}(1-2z^{-k})^{k^{-1}\bmod D}
             \right]^{(7^f-1)/D}.
\]
Indeed, in a fixed embedding sending \(\zeta\) to a primitive root w,
the other prime ideals above seven are represented by
\(\zeta\mapsto w^k\). The symbol computed there uses \(1-2w^{-k}\).
Raising a Dth root of unity by \(k^{-1}\bmod D\) transports its value
back to the fixed embedding. The formula applies to every w, hence
holds in the complete polynomial quotient. Replacing k by 7k
has no effect by Frobenius and the compensating inverse exponent.

The resulting polynomials in the three rows are
\[
                   z^{231},\quad z^{999},\quad z^{577}-z^{1601}.
\]
Using \(z^{2t}=z^t-1\), these are \(z^{3i}\) with i as in the
table. The quotient computation checks them with two different sets
of orbit representatives. Reducing the symbol at \(\pi\) now gives
the claimed dyadic congruence.

## The cubic component

In the Eisenstein integers take \(\omega^2+\omega+1=0\) and
\(\lambda=1+y\omega\). Its norm is n and \(\omega=y^2=a^D\bmod\lambda\).
Choose \(\lambda'=\lambda\) for \(3\mid a\) and
\(\lambda'=-\omega\lambda\) otherwise. Since t is even, both choices
give \(\lambda'=1\bmod3\). Cubic reciprocity gives
\((7/\lambda)_3=(\lambda'/7)_3\). In the Hilbert-symbol formulation,
both seven and \(\lambda'\) are in \(U_2\) at the prime \(1-\omega\).
The pairing is trivial on \(U_2\times U_2\), since \(U_4\) consists
of cubes and the generators of orders of vanishing two and three
pair trivially by the formula for \(\eta_i,\eta_j\) with \(i+j\ge4\).
[Milne, VIII.5.11–5.12](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=248)

The two reductions above seven send \(\omega\) to 2 and 4.
Transport the second back by conjugation. In the first reduction
the product is \(\lambda'(2)^2\lambda'(4)^4=2^c\bmod7\), where
the notation substitutes the indicated value for \(\omega\).
This gives the c column. Cubic value one is allowed in the last
row because the deterministic test uses the two-part of the order.

## A bound on one more binary step

Consider predicting \(7^{(n-1)/(2m)}\) for a prime label in the table
as \(A(a)/B(a)\bmod n\) with integer polynomials of degree below D
and B a unit at the label. The prediction must square to \(a^e\).
If all coefficient magnitudes are below \(2^b\), this is impossible
at these b, even if each candidate gets its own polynomials.

| m | b |
|---:|---:|
| 768 | 648,805 |
| 3,072 | 162,193 |
| 6,144 | 81,090 |

Indeed \(n=\Phi_m(a)\) would divide the integer
\[
     R=\operatorname{Res}(\Phi_m(Z), A(Z)^2-Z^e B(Z)^2).
\]
It is nonzero. Otherwise \(B(\zeta)\ne0\) by its degree and
\(A(\zeta)/B(\zeta)\) would square to \(\zeta^e\). As e is odd this
would give a primitive \(2D\)th root of unity in K. K already
contains a primitive cube root, so it would contain a primitive
\(2m\)th root, of degree \(2D>[K:\mathbf Q]\). On each complex
embedding both A and B have magnitude below \(D2^b\), giving
\[
 0<|R|<2^{D(1+2(j+b))}\le 2^{332192810}<n .
\]
This contradiction applies to that polynomial representation of
the next target. Each b exceeds the bit length of the corresponding
u. Other computations or larger representations require separate
analysis. The argument extends the [algebraic checkpoint method](grid_parallel_roottower.md)
using the oriented target to obtain a quadratic resultant relation.

## Checks

The replay regenerates the recorded seed-2310 inputs by their original
draw numbers and checks the stored residue of each u. It bounds
\((n-1)/2^{332192810}\) from 81 leading bits of u, obtaining
approximately 1.66172, 2.56084 and 1.70767. The omitted subtraction
of \(y/2^{332192810}\) costs less than \(2^{-100}\). These intervals
give the exponent lengths in the table.

At orders 48, 96 and 192, use \(s=24\) and all odd \(u<1800\)
giving \(a=2\bmod7\). All 384 checkpoint decisions agreed with
the full deterministic base-seven test and FLINT's independent
probable-prime decisions. Four labels passed, with both reciprocity
components also checked separately.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_norm_witness.py
~~~
