# One index pair for a translated Lucas proof

The [translated sphere](grid_sphere_bandtransfer.md) admits a
standalone deterministic proof using **428,998,741 to 442,923,784
modular products** on the explicit nonzero primorial displacements.
The calculation generates its own witness. It saves at least 18.4%
of the earlier product count at every one of those positions.
The original strip still has a lower ceiling of 332,192,945.
[Implementation and replay](grid_sphere_bandproof.py)

## Reordering the trace calculation

Use the actual translated parameters \(e,b,j\), written
\(e,b',j'\) in the displacement calculation. Thus
\[
 n=2^{2e+2b+1}-(1+2^e j)^2,\quad u=|j|,\quad
 A=2^{2b+1}-u^2>0 .
\]
Here \(b\ge1,\ e\ge2b+2,\ j\) is odd and \(3\nmid1+2^e j\).
Write \(D_k(v+v^{-1})=v^k+v^{-k}\), so that \(D_{-k}=D_k\).
Start from 4 and apply \(x\mapsto x^2-2\bmod n\) exactly e times
to obtain \(X=D_{2^e}(4)\). The [Lucas certificate](grid_sphere_lucas.md)
accepts precisely at primes when
\[
          D_A(D_{2^{e-1}}(X))+D_u(X)=0\bmod n .
\]
Composition of the trace polynomials multiplies indices. Therefore
one can first compute **both \(D_A(X)\) and \(D_u(X)\) on the same
input**, then perform \(e-1\) doublings on the first result and
compare it with the negative of the second. This gives the identical
terminal residue even at composites.

## First pass, building the two indices

Put \(L=2^b,\ C=2L\). We want traces of \(C,u,C-u\). Start with
indices \((a,v,a-v)=(2,1,1)\) and traces \((X^2-2,X,X)\).
At a step the new indices are
\[
           (2a,\ a\pm v,\ a\mp v).
\]
Only two products are needed. The first trace is \(D_a^2-2\).
The other two are \(D_a D_v-D_{a-v}\) and the old \(D_{a-v}\),
in the desired order. All traces in these recurrences have input X.

To choose the signs let \(t_i\) be bit i of u with bit zero least
significant, padding with zeroes through bit b. Append a sentinel
\(t_{b+1}=1\). At \(a=2^i,\ i=1,\ldots,b\), choose plus for the new
middle index exactly when \(t_i=t_{i+1}\). Indeed on entering the
step the middle index equals \(u\bmod 2^i\) if \(t_i=1\), and
\(2^i-(u\bmod 2^i)\) otherwise. The assertion holds at \(i=1\)
since u is odd. Substituting either sign gives the same assertion
at \(i+1\). The sentinel ensures the final middle index is u.
This pass costs \(1+2b\) products.

## Second pass, reaching the quadratic index

Write \(u=t_b L+m,\ 0<m<L\). Then
\[
                  A=L(C-t_b u)-m u.
\]
Maintain the traces with indices \((a,u,a-u)\). When \(t_b=1\)
change the first index to \(C-u\) and form the new last trace as
\(D_{C-2u}=D_{C-u}D_u-D_C\) in one product. When \(t_b=0\) the
desired initial state is already available.

Read the b bits of m from high to low. On a bit \(\eta\) update
\(a\leftarrow2a-\eta u\). One product always gives
\(D_{2a-u}=D_aD_{a-u}-D_u\). For a zero bit use \(D_a^2-2\) as
the new first trace and the mixed product as the new last. For
a one bit the mixed product gives the new first, with \(D_{a-u}^2-2\)
as the new last. The final bit is one and only the first trace is
needed, so the last square can be omitted. Signed indices are
harmless by \(D_{-k}=D_k\).

The second pass takes \(2b-1+t_b\) products. Including the initial
and final chains, the total is exactly
\[
 \boxed{2e-1+4b+t_b}
     \quad\text{with}\quad 2(e+b)-1\text{ squares and }2b+t_b
     \text{ mixed products.}
\]
The sign selection and both bit passes are linear in b. They use
the one index u. Preparing a second long expansion of A is unnecessary.

## Product counts and controls

For the original parameters \(R=166096393,\ B=27\), substitute
\(b=R+B-e\). The new count is \(4(R+B)-2e-1+t_b\).
On the explicit primorial family the earlier lower bound is
\(6R-4e+49\).

| Displacement valuation e | Earlier lower bound | New upper bound | Products saved at least |
|---:|---:|---:|---:|
| 110,730,948 | 553,654,615 | 442,923,784 | 110,730,831 |
| 117,693,469 | 525,804,531 | 428,998,742 | 96,805,789 |

The ratio of the new upper bound to the old lower bound increases
over this interval, and both endpoints are below 0.816.
At \(e=R,\ b=B\) the new ceiling is 332,192,894 products. For
individual labels with unusually small u or A, separate ladders
can be cheaper. Their exact quoted count is
\(2e-1+2(\operatorname{bits}(A)+\operatorname{bits}(u)-2)\).

The replay checked 8,184 pairs independently against the two
older ladders, including even and composite moduli. On 496 reduced
band inputs it compared the full terminal residues and checked the
decisions against FLINT primality. All agreed, including 14 primes
and 160 cases with \(u>L\). The new chain saved 19,710 products
across this set.

For timing, take \(b=(e-2)/2\) and move each source index
\(-15,-9,3,9,15,21\) at source width 4 to
\(j=2^{b-4}j_{\rm source}-3(2^{b-10}+17)\). Each time includes
construction and both ends of the proof. These are median CPU
milliseconds per label on four alternating runs.

| e | Earlier | Joint | Ratio |
|---:|---:|---:|---:|
| 96 | 0.1548 | 0.1255 | 1.233 |
| 192 | 1.0557 | 0.8504 | 1.241 |
| 384 | 4.9178 | 3.9345 | 1.250 |
| 768 | 34.7370 | 27.8089 | 1.249 |

The full-size bounds count modular products. Production-size
throughput and discovery time remain unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_bandproof.py
~~~
