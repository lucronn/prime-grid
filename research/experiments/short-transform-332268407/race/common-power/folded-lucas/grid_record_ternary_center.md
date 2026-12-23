# A ternary progression with 186,293,400 distinct candidates

Take prime \(D=332192857,\ e=D+2,\ R=104795162,\ Q=3^R\).
Let \(x\) be the odd integer in \([1,2Q)\) satisfying
\[
 x^2=2^e-1\bmod Q,\qquad x=1\bmod3 .
\]
It exists uniquely by Hensel lifting from one modulo three and
choosing the odd representative. The exact progression is
\[
 \boxed{\quad t=x+2Qj,\quad N_j=2^e-t^2,\qquad
             -93146700\le j\le93146699.\quad}
\]
These are all odd traces in this root class with \(N_j>0\).
The two endpoints are included. Traces giving the same label
would have to agree up to sign, and \(t=1\bmod3\) fixes the sign.
All labels satisfy \(N_j=7\bmod24\) and \(Q\mid N_j-1\).
[Replay](grid_record_ternary_center.py) · [Packed residue](grid_record_ternary_center.bits)

## Exact count and size

The lift gave \(x=3\bmod4,\ x=6\bmod7,\ Q=2\bmod7\). Thus the
trace has residues \(3+2j\bmod4,\ 6+4j\bmod7\).
The stored ratio is specified by
\[
 \lfloor 2^{160}x/Q\rfloor
   =938178547887948897723379113652387847109442168502.
\]
Using 256-bit ball arithmetic, the two ratios are
\[
 \alpha=x/Q\simeq0.64192781172747541134,\qquad
 S=2^{e/2}/Q\simeq186293399.82353241030881 .
\]
The lower open endpoint \(-(S+\alpha)/2\) lies between
\(-93146700.233\) and \(-93146700.232\).
The upper open endpoint \((S-\alpha)/2\) lies between
\(93146699.590\) and \(93146699.591\). Since \(0<\alpha<1\),
the closest trace to zero occurs at \(j=0\), the farthest at
\(j=-93146700\). Using \(N_j/Q^2=S^2-(\alpha+2j)^2\) gives

| Extremum | \(j\) | Bits | Decimal digits |
|---|---:|---:|---:|
| Smallest \(N_j\) | −93,146,700 | 332,192,832 | 100,000,007 |
| Largest \(N_j\) | 0 | 332,192,859 | 100,000,015 |

There are no proper powers. For \(N_j=z^k\) with \(z>1,\ k>1\),
the residue modulo eight forces odd \(k\ge3\), and the residue
modulo three gives \(z=1\bmod3\). By lifting the exponent,
\(\nu_3(z-1)\ge R-\nu_3(k)\ge R-17\), since \(k<e<3^{18}\).
But then \(z^3>3^{3(R-17)}>2^e\).

## Using the saved residue

The file holds \(x\bmod M\) as 48,848 unsigned little-endian bytes.
For every prime \(p\le65535\), including 2 and 3, multiply into
\(M\) the least power of \(p\) strictly greater than \(2^{52}\).
The resulting modulus has 390,779 bits. The reader checks SHA-256
`37995cccc35c4c747bdc768dee141136d8771958328f42041ed1a6b8d96195ce`.

~~~python
from grid_record_ternary_center import E, R, FIRST, LAST, sieve_data

residue, modulus = sieve_data()
def remainder(j, power):
    assert FIRST <= j <= LAST and modulus % power == 0
    t = (residue + 2*j*pow(3, R, power)) % power
    return (pow(2, E, power) - t*t) % power
~~~

## Full lift

Write \(A=2^e-1\). Maintain \(x^2=A,\ xy=1\bmod L\) for \(L=3^k\)
and extend to \(LB\) with \(B=L\) or \(L/3\). Read the next digit
of \(A\) by dividing down the precision ladder. The corrections are
\[
 u=\frac{A-x^2}{L}\frac{y}{2}\bmod B,\qquad
 v=-y\left(\frac{xy-1}{L}+uy\right)\bmod B .
\]
To halve a residue modulo \(B\), first add \(B\) if the residue is
odd. Then \(x'=x+Lu,\ y'=y+Lv\) satisfy the same two congruences
modulo \(LB\), since \(B\mid L\). This simultaneous Newton step
needs just the initial inverse one. At the last step compare the low
digit of \(x^2\) and the high digit \(\lfloor x^2/L\rfloor+2xu\bmod B\)
with the corresponding digits of \(A\). Then add \(Q\) to the final
representative if it is even.

Large divisions use quotient blocks of \(w=8000000\) bits.
For dividend \(a<2^w b\), keep the top \(w+1\) bits of the divisor
\(b\) and shift \(a\) down by the same number of bits. Dividing
these shortened values gives the true quotient or one greater.
Indeed, with both discarded fractions in \([0,1)\) and the
shortened divisor at least \(2^w\), truncation can raise the real
ratio by less than one. Dropping the divisor fraction cannot
decrease the integer quotient because the retained part of
the dividend is at least the true quotient times the retained
divisor. One remainder comparison corrects the result.

The full calculation used 11.50 CPU seconds and peaked at
410.6 MiB on one low-priority thread. Only the reduced residue
and ratio were saved. The default replay checks the saved data,
small lifts, count and size. Append `--lift` to recompute the root.

~~~sh
rtk proxy nice -n 19 env MallocLargeCache=0 MallocSpaceEfficient=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_center.py
~~~
