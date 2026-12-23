# A predetermined Lucas witness for every ternary-grid prime

Each of the **186,293,400** indices in the [ternary strip](grid_record_ternary_center.md)
admits a Lucas trace selected by at most 14 small residues. For every prime
at that index the selected witness succeeds. A failed trace proves the
number composite. One small integer check handles the possible composites
that pass.

This extends the [fixed norm-13 construction](grid_thirteen_certificate.md)
to the original square-complement grid using a finite cover. The new
calculation supplies that cover, a signed half-index test, a single
discriminant check and a radix-five evaluation. On the 132 prime cases
in the [scaled selection study](grid_record_ternary.md), ordinary base
two was inconclusive 46 times. The Lucas rule gave a decision in every
case. [Replay](grid_record_ternary_witness.py)

## Picking the witness before the long test

Set \(e=332192859,\ R=104795162,\ Q=3^R\) and
\[
 N=2^e-(x+2Qj)^2,\qquad -93146700\le j\le93146699.
\]
Here \(x\) is the [saved center](grid_record_ternary_center.md).
Every \(N\) is 7 modulo 24, is 1 modulo \(Q\) and satisfies \(4N<Q^3\).
Use the first \(\ell\) in this table for which
\(N^{(\ell-1)/3}\bmod\ell\) is neither zero nor one.
The starting trace is \(T=c/\ell\) modulo \(N\).

| \(\ell\) | \(c\) | Indices still awaiting a witness |
|---:|---:|---:|
| 37 | 47 | 45,314,611 |
| 67 | −109 | 11,497,734 |
| 103 | −37 | 3,237,212 |
| 127 | 146 | 943,180 |
| 139 | 251 | 277,864 |
| 97 | 167 | 83,081 |
| 229 | 26 | 24,817 |
| 397 | 362 | 7,424 |
| 541 | −241 | 2,248 |
| 409 | 143 | 713 |
| 487 | −349 | 212 |
| 211 | −253 | 58 |
| 433 | −862 | 14 |
| 757 | −673 | 0 |

The replay checks each auxiliary prime and computes \(N\bmod\ell\) for
each \(j\bmod\ell\) from the small-prime residue of \(x\). It computes
the cubes directly and checks the exponent criterion independently.
For the first three primes, repeating a mask of length \(37\cdot67\cdot103\)
covers the interval, including its partial periods. Subsequent masks
are checked at every remaining index. This check includes known
composites. An index with \(N=0\bmod\ell\) advances to the next
auxiliary prime for the cover calculation.

## Lucas criterion

Use \(V_0=2,\ V_1=T,\ V_{i+2}=T V_{i+1}-V_i\). For an odd \(N>1\)
in the covered range, require
\[
                V_{(N-1)/6}=-\left(\frac{\ell}{N}\right)\pmod N.
\]
The Jacobi sign on the right follows from \(N\bmod4\ell\).
On the [visible prime](grid_record_ternary.md) 336,799, the first
auxiliary prime works because \(25^{12}=26\bmod37\). The witness
at \(T=47/37\) equals 336,798.

To prove necessity, let \(\omega^2+\omega+1=0\) and take a primary
Eisenstein prime \(\pi=a+b\omega\) of norm \(\ell\), with
\(a=2,\ b=0\bmod3\). Set \(\lambda=\pi/\bar\pi\).
Then \(c=(2a-b)^2-2\ell\) gives \(T=\lambda+\lambda^{-1}\)
and \(V_k=\lambda^k+\lambda^{-k}\). For prime \(N=\rho\bar\rho\)
with \(\rho\) primary, cubic reciprocity and conjugation give
\[
  (\lambda/\rho)_3=(\rho/\pi)_3/(\rho/\bar\pi)_3
                   =(\rho\bar\rho/\pi)_3=(N/\pi)_3.
\]
The choice of \(\ell\) makes this nontrivial. Therefore
\(V_{(N-1)/3}=-1\). Writing \(k=(N-1)/6\) gives \(V_k^2=1\).
Since \(\lambda=\pi^2/\ell\), Euler's criterion gives
\(V_{3k}=2(\ell/N)\). Now \(V_{3k}=V_k^3-3V_k=-2V_k\), proving
the signed test.

Conversely, take any prime \(p\mid N\) when the test passes.
The roots of \(X^2-TX+1\) in \(\mathbf F_{p^2}\) are reciprocal.
Frobenius fixes them or interchanges them, so a root has order
dividing \(p-1\) or \(p+1\). Its \((N-1)/3\) power has trace
\(V_k^2-2=-1\) and is a nontrivial cube root since \(p\ne3\).
Thus its order contains the whole power of three dividing \(N-1\).
Every \(p\) is \(1\) or \(-1\bmod Q\).

## One possible pair of factors

For \(Q\ge9\) and \(4N<Q^3\), three factors each at least \(Q-1\)
are too large. A composite passing the trace must satisfy
\[
 N=(Qu+s)(Qv+s),\qquad s\in\{1,-1\}.
\]
Both factors have the same sign modulo \(Q\) because \(N=1\bmod Q\).
The positive integers \(u,v\) are even, and
\(P=uv\le N/(Q-1)^2<Q/3\). Thus \(0<S=u+v\le P/2+2<Q\).

Write \(L=(N-1)/Q,\ t=L\bmod Q\). If \(t\) is even take
\(S=t,\ s=1\). Otherwise take \(S=Q-t,\ s=-1\).
Indeed \(L=QP+sS\), and the required positive even sum selects
one sign since \(Q\) is odd. A zero sum cannot work.
Recover \(P=(L-sS)/Q\). Discard impossible bounds before testing
whether \(S^2-4P\) is a nonnegative square. Such a square with
\(P>0,\ S>0\) supplies two positive integer roots and actual
factors. The pair check can precede the Lucas chain.

At full size \(2^e/Q^2 < 2^{55}-2\) by interval arithmetic,
so \(P<2^{55}\) and a feasible discriminant needs at most 110 bits.
This bound concerns the final square check. Computing \(L\)
still uses the large input.

## Four full products per radix-five step

Take \(A_k=V_k,\ B_k=(\lambda-\lambda^{-1})(\lambda^k-\lambda^{-k})\).
Given \(A=A_k,\ B=B_k\), compute \(z=A^2,\ w=z^2\) and
\[
 A_{5k}=A(w-5z+5),\qquad B_{5k}=B(w-3z+1).
\]
For a digit \(d=1,\ldots,4\), write \(C_d=V_d\) and let
\(U_0=0,\ U_1=1\) with the same trace recurrence as \(V\).
Then
\[
 \binom{A_{5k+d}}{B_{5k+d}}
 =\tfrac12
 \begin{pmatrix}
 C_d&U_d\\ (T^2-4)U_d&C_d
 \end{pmatrix}
 \binom{A_{5k}}{B_{5k}} .
\]
These identities follow by multiplying the two formal powers of
\(\lambda\) and hold over the residue ring even for composite \(N\).
The common denominator \(2\ell^{d+1}\) fits in 49 bits.
The signed numerators have magnitude below \(2^{53}\).
To divide \(v\) by such a denominator \(D\) modulo \(N\),
add \(N(v(-N)^{-1}\bmod D)\) and divide exactly by \(D\).

Start with \((2,0)\) and apply the first digit directly. Read
\(K=(N-1)/(2Q)\) in base five. After the last digit discard \(B\)
and apply \(A\mapsto A(A^2-3)\) exactly \(R-1\) times.
The result is \(V_{(N-1)/6}\).

| Prefix evaluation for \(K\) | Maximum digits | Full products including squares and final triplings |
|---|---:|---:|
| Binary Lucas ladder | 166,096,456 | 541,783,232 |
| Radix-five Lucas pairs | 71,533,850 | 495,725,718 |

These upper bounds use \(K<2^{e-1}/Q\) and exclude small-coefficient
operations, digit conversion and setup. The radix-five bound saves
8.50% of the full products in this comparison. A successful scalar
base-two test has a lower per-chain cost. The Lucas advantage is a
predetermined decision even when two is a cube.

## Independent checks

Across 1,203 scaled cases (810 distinct integers), the decisions
agreed with FLINT. Checking every eligible auxiliary prime gave
11,289 comparisons against a direct binary ladder and 1,273 cubic
symbols verified by explicitly constructing \(\omega\bmod N\) at
primes. Two constructed composites with \(N=7\bmod24\) and
\(N=1\bmod3^r\) passed their signed trace at \(\ell=67\).
The discriminant check found their factors.

| Sign | \(r\) | First prime | Second prime |
|---:|---:|---:|---:|
| +1 | 20 | 10,034,965,506,079 | 120,419,586,072,937 |
| −1 | 17 | 102,020,728,769 | 2,856,580,405,559 |

In six alternating rounds on one low-priority CPU thread, median
binary and radix-five times were 11.233 and 10.747 ms at 1,539 bits,
then 81.132 and 76.088 ms at 3,075 bits. Both ladders used the same
final triplings. The full-size calculation verified the witness
cover and operation bounds only. Running a chain on a prize candidate
remains expensive.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_witness.py
~~~
