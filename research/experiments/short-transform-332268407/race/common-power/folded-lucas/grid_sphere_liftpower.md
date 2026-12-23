# An exact prime count by two shared Euler calculations

The [80-bit readout](grid_sphere_shortlift.md) can be produced from
the affine coefficients directly. Each of two progressions needs
two modular powers, a triangular matrix product and gcds. The program
evaluates the product in square-root-sized blocks. It takes no list
of prime addresses and uses no factorization. The prime count, the
empty-set bit and up to two addresses are exact. [Replay](grid_sphere_liftpower.py)

The blocks replace millions of separate primality tests with
calculations on much larger integers. At 845 bits the shared method
took **32.5 times as long** as direct Euler tests at the known prime
addresses. At prize size one dense residue takes at least **747 TB**
and the intercept power still needs 332,192,809 binary squarings.
The prize-size answer remains unevaluated.

## From the affine grid to two progressions

Use the [short-lift construction](grid_sphere_shortlift.md) with
\(Y=110000000,\ U=218000000,\ R=166096403\) and
\(N_a=A+Da\). Every label satisfies
\[
  2^{332192810}<N_a<2^{332192811},\qquad
  N_a=17\bmod24,\qquad v_2(N_a-1)=R+1.
\]
The [base-three certificate](grid_sphere_bandrotate.md#why-the-scalar-test-is-exact)
applies at every address. If a prime p divides both \(N_a\) and
\(1+3^{(N_a-1)/2}\), the order of three forces
\(p=1\bmod2^{R+1}\). The proper divisor exclusion therefore gives
\(p=N_a\). Conversely a prime label passes by quadratic reciprocity.

Work with **every** \(Y<a\le U\) in each of the classes 1 and 5
modulo six. These are two progressions of 18 million terms each.
All the desired addresses occur. A composite address in either class
has a prime factor between five and \(\sqrt U<Y\). That prime divides
A, hence divides its candidate. Including these addresses leaves the
prime count unchanged. If \(\gcd(A,D)>1\), this common factor already
settles the entire grid as empty.

For one progression let
\[
    n_i=B+Ci,\quad 0\le i<m,\qquad
    B=A+Da_0,\quad C=6D,\qquad P=\prod_{i=0}^{m-1}n_i .
\]
Here \(a_0\) is its first address. Some terms can share factors.

## One residue gives every scaled Euler remainder

Compute \(X=3^{(B-1)/2}\) and \(Z=3^{C/2}-1\) modulo P. Put
\[
 u_j=-(B+Cj)Z,\quad v_j=C(j+1),\quad
 M_j=\begin{pmatrix}v_j&u_j\\0&u_j\end{pmatrix}.
\]
Form
\[
 \begin{pmatrix}V&H\\0&U_0\end{pmatrix}
       =M_{m-1}\cdots M_0\bmod P,\qquad
       S=V+X(V+H)\bmod P.
\]
Then **\(S=V(1+3^{(n_i-1)/2})\bmod n_i\)** simultaneously for
every i, including composite labels. The interpolation produces
each individual Euler remainder inside one aggregate residue.
[Related geometric product](grid_sphere_bandgrid.md)

Indeed \(V=C^m m!\), and applying the matrices to the column
\((1,1)\) gives
\[
 V+H=\sum_{k=0}^m
    \left(\prod_{0\le j<k}u_j\right)
    \left(\prod_{k\le j<m}v_j\right).
\]
Modulo \(n_i\) the factor \(-(B+Cj)\) equals \(C(i-j)\).
The kth term thus equals \(C^m m!\binom ik Z^k\) by an integer
identity, with zero for \(k>i\). This proves the formula by the
binomial theorem, with no division in the residue ring.

### Removing the common scaling factor

Let \(G_0=\gcd(P,S)\) and \(h_0=\gcd(G_0,V)\). Iterate
\(h_{j+1}=\gcd(G_0,h_j^2)\) until unchanged. At each prime
the valuation doubles up to its maximum in \(G_0\). Divide
\(G_0\) by the last h. Every remaining prime divides an input
and its own Euler remainder, so is exactly a prime label. Every
prime label exceeds both C and m and thus survives the cleanup.
All labels lie in one dyadic interval and are distinct, so a prime
label occurs once in P. Multiplying the two cleaned answers yields
\[
                  G=\prod_{a:\ N_a\ {\rm prime}}N_a.
\]

One division by \(h_0\) can leave an error. At
\(r=136,Y=73,U=146,\beta=v=1,h=4\), depth 17 and four ternary
digits, the class starting at 77 contains 12 terms. The addresses
77 and 143 both contribute a factor 11. The single division
returns \(11N_{113}\). Iterating returns just \(N_{113}\),
prime. The [viewer](<../../../../../../Explore Prime Grid.html>)
and its reflection check the three small address flags.

## Performing the products without a scan

At full size use \(b=4000\) and \(m=4500b\). Build the polynomial
\(\prod_{j=0}^{b-1}(B+C(x+j))\) over the integers by a balanced
tree. Evaluate it at \(x=0,b,\ldots,4499b\) by successive
remainders modulo products of the monic linear factors for the
evaluation points. Multiply the results to obtain P. This stage
can work before a modulus is available.

Now construct the polynomial matrix
\(M_{x+b-1}\cdots M_x\) modulo P. Its three entries have degree
at most b. Evaluate them at the same starts and multiply the
resulting 4,500 matrices in order. Monic remainder trees work
over the composite ring. With fast polynomial arithmetic both
block calculations use \(\widetilde O(\sqrt m)\) coefficient
operations, in addition to the two powers and the gcds. The
integer coefficient heights and the modulus width enter the
actual cost of each operation. The replay also handles a final
partial block on smaller inputs.

## Reading the result

An empty grid gives \(G=1\). Otherwise put \(b_0=332192811\).
The count k of prime labels is
\[
              k=\left\lceil\operatorname{bits}(G)/b_0\right\rceil.
\]
Indeed \(k(b_0-1)<\log_2 G<k b_0\) and \(k<b_0\).
As \(D\) is invertible modulo A, the least nonnegative residue
\[
                     J=G D^{-k}\bmod A
\]
is exactly the product of all the hit addresses. The bound
\(J\le U^{5715127}<2^{160023556}<A\) suffices.
With one hit this immediately gives its address. With two,
the sum is \((G-A^2-D^2J)/(AD)\), giving both by the quadratic
formula.

For \(T=2^{127}\), the two residues of the prime-only readout are
\[
    (-4^\beta)^k\bmod3^{15},\qquad
    (TD)^k J\bmod47524000000000063.
\]
They give \(\prod_{a:\,N_a\ \mathrm{prime}}(1+TN_a)\) modulo the
80-bit readout modulus. This agrees with the original short root
count whenever its extra-factor event is absent. If an unrelated
prime divisor also has high 2-adic order, the Euler computation
continues to give the exact prime-only answer. It bypasses the
local root count.

## Cost checks

The replay compared 160 complete smaller constructions with direct
Euler tests, FLINT primality and the explicit prime-only readout.
It found 107 empty sets, 44 singletons, eight pairs and one triple.
Four grids were settled by the initial common-factor check.
Every scaled Euler congruence was verified at all 2,240 positions.
The following are medians of three alternating runs, excluding the
common affine setup and supplying the prime address list to the
direct method.

| Candidate bits | Two progression lengths | Prime addresses | Direct Euler | Shared calculation |
|---:|---|---:|---:|---:|
| 257 | 5 and 5 | 7 | 0.067 ms | 0.278 ms |
| 485 | 17 and 16 | 20 | 0.536 ms | 10.617 ms |
| 845 | 37 and 37 | 38 | 4.225 ms | 137.397 ms |

At full size the raw P needs at least 747,433,822,500,000 bytes.
One 4,000-entry array of dense residues needs at least
2,989,735,290,000,000,000 bytes. At 320 GB/s writing a dense
residue after each squaring just for the two intercept powers
takes over **49,174 device-years**. This estimate counts the
off-chip writes of that implementation alone. Partitioning the
same progressions into smaller dense products adds up to the
same minimum number of bytes per squaring if each partition
computes its own intercept power. [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftpower.py
~~~
