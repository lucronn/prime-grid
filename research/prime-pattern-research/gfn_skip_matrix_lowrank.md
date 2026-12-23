# Two or three shared dots in the signed carry

## Result · December 21, 2026

The two [scaled-root timing inputs](gfn_skip_root_lift.md) each fail
a necessary test for using three shared dots to produce the eleven
weighted sums. This includes two dots or fewer. The test grants
arbitrary additive shifts in both directions and independent field
representatives in the paired ranges. Retire this shortcut at zero
timing credit.

## Arithmetic incentive

The [audit](gfn_skip_matrix_lowrank.py) traced the direct regular
carry in both integrated workers at both multipliers. On each path,
132 distinct matrix constants occur in 132 IADD3s. Their paired
destination registers feed 66 IMAD.WIDE instructions with matching
partners. This accounts for 198 of 646 / 649 carry instructions at
multipliers one / three. Each row uses six instances of the
[paired dot](gfn_dither.md).

Across 65,536 carry warp visits per internal square, removing all
198 sites would save 7.71–7.72% of the 168,112,544 / 168,309,152
direct warp instructions with all other work fixed. Charge 18
sites per shared paired dot and optimistically one site per dot in
each of eleven output rows. This leaves 140 removable sites with
two dots and 111 with three, or 5.45–5.46% and 4.32–4.33% of the
direct instructions respectively. Wider recombinations, shifts and
corrections could add further work. These are instruction sensitivities.
No GPU timing is inferred.

## Necessary determinant

Use the [one-product audit's matrix and bounds](gfn_skip_matrix_rank.md).
For \(C=B^4\), \(M_j=Q/q_j\) and \(a=1,3\), take the first
eleven columns \(A_{ij}=\operatorname{center}([aM_j/C],q_i)\).
For each entry independently allow

\[
 H_{ij}=A_{ij}+k_{ij}q_i,\qquad |H_{ij}|\le L_j+2.
\]

For \(j<10\) the paired operand gives
\(L_j=2^{31}-T_{j\mathbin{\rm xor}1}\), with \(T\) the larger of
the two scaled-root caps. Grant \(L_{10}=2^{31}\) and omit column
eleven. The extra two cover the whole-weight shift allowed by the
signed fractional split. Its actual value drops out below. Since
\(5\min_i q_i/2>2^{31}+2\), every lift has \(|k_{ij}|\le2\).

Grant arbitrary row and column translations after choosing the
representatives. A proposed decomposition must satisfy

\[
 H_{ij}=x_i+y_j+\sum_{d=1}^3 u_{id}v_{dj}\pmod {2^{32}}.
\]

Select five rows and five columns. Subtract the first selected row
from the others, then the first selected column from the others.
The resulting four-by-four matrix must be a product of a four-by-three
and three-by-four matrix of differences. Its determinant must vanish
by multilinearity, which requires no division even modulo \(2^{32}\).
This also excludes exact integer identities of that form.

Choose the minor with the fewest lift configurations. For each set of
five rows, take the five columns with the fewest combinations within
those rows. Form all possible four-component row differences for each
column. After subtracting an anchor column, reuse the four signed
cofactors of the next three columns across all choices for the last.
The arithmetic uses unsigned 32-bit wrap. All indices below start at
zero.

| Shift | a | Rows | Columns | Configurations | Zero determinants | Fixed binary rank |
| ---: | ---: | --- | --- | ---: | ---: | ---: |
| 4 | 1 | 0,2,5,6,8 | 2,3,8,9,0 | 382,205,952 | 0 | 10 |
| 4 | 3 | 0,1,2,3,8 | 2,5,3,4,0 | 1,289,945,088 | 0 | 9 |
| 1 | 1 | 0,3,4,7,10 | 0,3,4,7,9 | 254,803,968 | 0 | 10 |
| 1 | 3 | 0,1,2,6,8 | 3,0,2,5,9 | 2,902,376,448 | 0 | 9 |

The binary rank refers to the full ten-by-ten double difference
without lifting, identical before and after the implemented parity
shift. The 4,829,331,456 lifted configurations cover just the four
selected minors. A decomposition of any complete matrix would also
work on its minor. Other field sets, preconditioners, wider operands,
different pairing bounds and nonlinear methods lie outside this test.

## Reproduction

An independent Python expansion in all 24 permutations checked 514
small configurations, including copied anchors, deliberate affine
relations and determinants \(2^{28}\) and \(2^{32}\). Both checkers
counted ten zeros in each of eight groups of 64, then zero and one
on the two diagonal cases. The complete single-thread M4 run with
the assembly audit took 2.88 CPU / 3.38 wall seconds and peaked at
137,035,776 bytes. The checker builds in a temporary directory.

Use the two integrated worker directories from the
[scaled-root build](gfn_skip_root_lift.md) under /tmp/lift-workers.
Omit the final option and path to run the determinant test alone.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_matrix_lowrank.py --assembly /tmp/lift-workers
~~~
