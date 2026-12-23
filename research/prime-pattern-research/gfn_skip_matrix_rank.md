# Can the eleven quotient rows share one low-bit product?

## Result · December 21, 2026

The [scaled-root carry](gfn_skip_root_lift.md) uses \(a=1,3\) and
\(C=B^4\) with \(B=893218207024\) at shift four or \(851333918498\)
at shift one. Write \(M_j=Q/q_j\) and

\[
 A_{ij}=\operatorname{center}([aM_j/C],q_i),\qquad 0\le i,j<11.
\]

Test whether a single dot with coefficients \(v_j\), scaled by
\(u_i\) in row i, supplies the low bits of every matrix dot. The
twelfth column and short correction are omitted. Failure on these
eleven columns rules out the same construction on the whole matrix.

| Shift | a | Binary rank of row differences | First failed row mod 4, paired | First failed row mod 8, signed | Scales failing mod 8 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1 | 10 | 7 | 7 | 39/39 |
| 4 | 3 | 10 | 7 | 7 | 39/39 |
| 1 | 1 | 10 | 8 | 7 | 39/39 |
| 1 | 3 | 9 | 9 | 8 | 39/39 |

The [parity shift](gfn_skip_parity_shift.md) changes a whole
weight by \(\delta_j\) and the high fractional weight by
\(-2^{30}\delta_j\). The original high weight has magnitude at
most \(2^{29}+1\), so fitting signed 32 bits requires
\(|\delta_j|\le2\). With the original representatives this shift
cancels in every row difference. Binary elimination gives the same
ranks before and after the actual parity change.

## Allowing independent representatives

Grant a separate multiple of each field prime at every entry.
For paired operands use \(L_j=2^{31}-T_{j\mathbin{\rm xor}1}\)
for \(j<10\), where T takes the larger of the two published clean
root bounds in each field. Give the final column all \(2^{31}\).
This tests the symmetric paired range certificate. The signed
case gives all entries \(L_j=2^{31}\), even including the positive
endpoint. Every permitted representative satisfies
\(|A_{ij}+k_{ij}q_i|\le L_j+2\). Only \(k_{ij}\in[-2,2]\) need
checking since \(5\min q_i/2>2^{31}+2\).

Allow unrestricted translations \(x_j\) and test
\(A_{ij}+k_{ij}q_i=x_j+u_i v_j\bmod m\), for \(m=4,8\).
This includes \(x_j=-\delta_j\). Set \(u_0=0\) by translation.
Any common power of two in u can be absorbed into v. For nonzero
u the first odd entry can then be normalized to one by unit scaling.
The zero vector is also allowed. For each successive row slope
intersect a mask of possible \((x_j,v_j)\) separately for each
column, pruning when any column empties. The table numbers rows
from one in the original field order. Each failure excludes every
larger power-of-two modulus in that model.

## Preconditioning

Separately scale each row by \(\lambda_i=C^e2^s\bmod q_i\), using
a common \(e\in\{-1,0,1\}\) and \(s=0,\pm1,\pm2,\pm4,\pm8,\pm16,\pm32\).
Recenter \(\lambda_i(A_{ij}+\delta_j)\), allow every congruent
signed word and intersect masks of \((\delta_j,v_j)\) modulo eight.
Here the first row slope is free because the shift precedes scaling.
All 156 cases fail, even granting the scales and their inverses
for free.

Changing the positional radix itself has a further constraint.
At a prime \(N=C^n+1,\ n=2^{21}\), C has order \(2n\).
The n odd powers give every root of \(X^n=-1\) in the field.
Their positive representatives are the odd powers below \(C^n\)
and their negatives reduced modulo N. Only C lies in \((0,C^2)\).
The [shared-factor radix](gfn_aligned_carry.md) used a different
inventory. The finite rejection here covers the two timing inputs,
the stated representatives and the specified row scales. Other
field sets, multiple shared products and nonlinear encodings remain
open. Retire this single-product shortcut at zero timing credit.

The [audit](gfn_skip_matrix_rank.py) also compared normalized and
unrestricted slope searches on 256 three-row examples per model,
with 82 positive and 174 negative results each. The single-thread
M4 run took 1.76 CPU and 2.06 elapsed seconds, peak 74,252,288 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_matrix_rank.py
~~~
