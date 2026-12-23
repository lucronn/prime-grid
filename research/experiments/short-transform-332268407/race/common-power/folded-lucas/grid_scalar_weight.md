# Exact weights for the first scalar correction

The [first inverse read](grid_run_locator.md) can be evaluated by
repeating one three-term operation on the [depth-one correction](grid_read_cube.md).
Only 17,325 outputs of the final iteration enter the answer.
Expanding back to individual correction coefficients leaves
\(86625\cdot3^{166096399}>2^{263256580}\) nonzero weights.
The longest contiguous run has length five.

## A scalar recurrence

Write \(c_i=[u^i]C_1(u)\), extending by zero for negative indices,
and \(f(x)=1+x+x^2\). Define
\[
 a_0(n)=c_{\lfloor2n/3\rfloor},\qquad
 a_{i+1}(n)=a_i(4n-1)+a_i(4n)+a_i(4n+1)
\]
over the binary field. With \(h=166096401\) the first answer is
\[
           \bigoplus_{t:\,[x^t]f^{46831}=1} a_h(127931-t).
\]
The high polynomial has degree 93,662. At every earlier stage,
different parent indices lead to disjoint triples. Exploiting relations
among the actual values of \(a_i\) remains open.

## Derivation by a change of coordinate

For odd \(m\ge5\) and \(k=3j+2\), put
\[
 N=2^m k-16,\quad M=N/24,\quad D=2^{m-4}=2\cdot4^h,\quad h=(m-5)/2.
\]
Here \(m=332192807,\ k=191897\) for the actual first read.
With \(z=w^3\), \(x=1+(1+z)^{1/3}\), one has
\(z=x f(x)\) and \(G_1(w)=f(x)^{1/3}\).
The coefficient of \(c_l\) in the corrected answer is
\[
 \begin{aligned}
 V_l&=[w^N]G_1(w)x^{24l}\\
    &=[z^{8M}] f(x)^{1/3}x^{24l}\\
    &=[x^{8M-24l}](1+x)^2 f(x)^{-8M-2/3}.
 \end{aligned}
\]
The last step substitutes \(z=x f(x)\) in a formal residue,
using \(dz=(1+x)^2dx\). Factor
\((1+x)^2 f(x)^2=1+x^6\). What remains is an eighth power, so the
\(x^6\) term drops out and
\[
       V_l=[x^{M-3l}] f(x)^{-M-1/3}
           =[x^{M-3l}] f(x)^{(1-2Dk)/3}.
\]

Put \(J=(2k-1)/3\). Choose a power of two \(Q>J\) and
\(\alpha=-(2k+1)/3\bmod Q\) in \([0,Q)\).
Since \(M=JD+(D-2)/3<DQ\), the required coefficients equal those of
\[
 f(x)^{(D+1)/3+\alpha D}
   =P_h(x)f(x^D)^\alpha,\qquad
 P_h(x)=f(x)\prod_{i=0}^{h-1} f(x^{2\cdot4^i}).
\]
Indeed the exponents agree modulo \(DQ\), so the ratio is a series
in \(x^{DQ}\) with constant one. The first read gives
\(J=127931,\ Q=131072,\ \alpha=46831\).

To sum against \(c_l\), extract \(x^M\) in this product times
\(C_1(x^3)\). Write \(M=2J4^h+2(4^h-1)/3\).
Its first \(h\) low base-four digits are 2. At each step take coefficients
at \(4n+2\) after multiplying by \(f(x)^2\), starting with
\(Y_0(x)=f(x)C_1(x^3)\). The remaining factors at each step depend
only on \(x^4\) and pass through the extraction with their exponents
divided by four. Thus
\[
 [x^n]Y_{i+1}=[x^{4n+2}]Y_i+[x^{4n}]Y_i+[x^{4n-2}]Y_i.
\]
Only the even subsequence \(a_i(n)=[x^{2n}]Y_i\) is needed for
\([x^{2J}]Y_h(x)f(x^2)^\alpha\). This gives the stated recurrence.

## Where the weights occur

For \(h\ge1\), \(\deg P_h=(2D+2)/3<D\). Accordingly the coefficient
at \(M-3l=tD+u\), \(0\le u<D\), is the product of the single high
bit \([x^t]f^\alpha\) and \([x^u]P_h\). For a digit test put
\(H_h(y)=\prod_{i<h} f(y^{4^i})\). Its support is exactly the integers
with at most \(h\) base-four digits, all in \(\{0,1,2\}\).
Writing \(H_h[y^i]\) for its coefficient, one has
\[
 [x^{2i+1}]P_h=H_h[y^i],\qquad
 [x^{2i}]P_h=H_h[y^i]+H_h[y^{i-1}].
\]

At the actual dimensions every one of the 17,325 occupied high blocks
fits below \(M\), since \(2\alpha<J\). Within a block, \(P_h\)
consists of \(3^{h-3}\) disjoint translates of \(P_3=f^{43}\).
Their starting points differ by multiples of 128 and \(P_3\) has
degree 86. This leaves a gap even after selecting every third position.
In each residue class modulo three the 87 coefficients of \(P_3\)
give two runs of length one, two of length four and one of length five.
Taking the reverse order for \(l\) preserves these lengths.

| Quantity | Actual value |
|---|---:|
| Nonzero weights | \(17325\cdot15\cdot3^{h-3}=86625\cdot3^{166096399}\) |
| Runs | \(17325\cdot5\cdot3^{h-3}=86625\cdot3^{166096398}\) |
| First occupied \(l\) | \((102806D+11)/9\) |
| Last occupied \(l\) | \((383794D-5)/9\) |

For the endpoints, \(D=2\bmod9\) gives \(M=1\bmod3\), while the
degree \(d=93662D+(2D+2)/3\) is zero modulo three.
The complete polynomial is reciprocal. Its coefficients at
1, 2 and 5 are 1, 0 and 1, so the extremal degrees used are
1 and \(d-5\). The first 26.78% of the possible \(C_1\) indices
are therefore skipped. For arbitrary coefficient inputs even XORs of
overlapping interval sums need at least the stated run count. Each
interval supplies only two boundaries and a mask with this many
runs needs twice as many boundaries.

## Checks

The [replay](grid_scalar_weight.py) compared 6,305 weights with
independent fractional powers. At the full multiplier it checked the
high polynomial by both Frobenius shifts and FLINT, and all three
low residue patterns directly. The scalar recurrence matched the mask
exactly in four smaller cases. Each corrected bit agreed with
factorization of the original inputs through the triangular transform.
The first row keeps the actual multiplier and reduces the exponent.

| \(m\) | \(k\) | Correction positions | Active | Bit |
|---:|---:|---:|---:|---:|
| 5 | 191,897 | 85,288 | 11,825 | 0 |
| 11 | 113 | 3,215 | 765 | 1 |
| 17 | 11 | 20,025 | 2,025 | 0 |
| 19 | 5 | 36,409 | 3,036 | 0 |

One single-thread replay took 1.06 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scalar_weight.py
~~~
