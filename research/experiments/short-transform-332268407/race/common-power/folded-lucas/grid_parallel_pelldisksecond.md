# Mirror check at the second reverse step

The [first reverse step](grid_parallel_pelldisklead.md) left 10,697,251
terms on 8,334,407 trial survivors. At the next step the upper half
admits an exact reflection. Its 6,697,830 new corrections combine into
4,167,927 individual parity queries. A small-prime screen certifies
3,346,637 of these queries as zero. The lower half adds 1,204,093
unresolved corrections. The result is **12,722,634 outstanding requests**,
up 18.93% from the previous step. Every survivor still has its primary
term. A request can be a coefficient or a reflected parity, and their
costs can differ. The calculation establishes no saving in primality tests.

[Replay](grid_parallel_pelldisksecond.py) · [Binary transform](grid_parallel_pelldiskmix.md) · [Selection assumptions](grid_parallel_pelldiskfull.md)

## Two reverse steps

Use \(B=2^m,\ H=2^{30},\ R=B/4,\ P=HR,\ L=2P\) and
\(k=(N-1)/4=R(\ell+\alpha)\), where \(\ell=1+15t\) and
\(\alpha=Z/2^{m-q}<2^{-64}\). Write \(p(n)\) for the parity of
positive representations \(n=x^2+8y^2\). Retain all the scales
from the first-step calculation.

A surviving first offset d has row \(k+d\) in Gray coordinates and
order numerator \(b_d=k-d(2P-1-2k-d)\). At the next step set
\(j=\min(k+d,P-1-k-d)\). This reflection drops the high bit of the
Gray word. A predecessor at \(i=j+e<P/2\) has to satisfy
\[
 b''=b_d-e(P-1-2j-e)>0,\qquad
 (g(i)\mathbin{\rm XOR}g(j))\mathbin{\rm AND}(\mathbin{\rm NOT}i)=0.
\]
The order formula follows by substituting the new weight \(2A'-i\)
into the [row bound](grid_parallel_pelldisklowrank.md#isolating-a-coefficient).
It decreases strictly with e.

* For \(d>0\), we have \(k> P/2\). At \(e=1\) the numerator is
  \(-(2d-1)(P-k)+d(d-1)<0\), since \(d<2^{29}\) and \(P-k>R\).
  Only \(e=0\) remains.
* At \(d=0,\ \ell<H/2\) the extra offsets are \(e=2^v-1,\ v\ge1\)
  with \((2e+1)\ell\ge eH\). This repeats the first calculation
  with width \(H/2\).
* At \(d=0,\ \ell>H/2\) they are \(e=2^v,\ v\ge0\) with
  \((2e-1)\ell< eH\). Here \(b''=(1-2e)k+eP+e(e-1)\).
  Equality of the leading integer terms gives a negative correction
  because \((2e-1)R\alpha>e(e-1)\).

Indeed no label has \(\ell=H/2\). For \(d=0\), positivity implies
\(e<k/(P/2-j)<2^{31}\). The low \(s=q-2\) bits of k vanish.
Below the fold the Gray agreement condition forces e to have only
trailing ones below its top one. Above it, \(i=P-k+e-1\) for \(e>0\).
The low s bits of i are \(e-1\), which must likewise be all low ones
or zero. These observations give the listed powers.

The unscreened coefficient requests at this depth are distinct. For
fixed final row i the weight is \(2k(P-k)/P-2d-i\). Different d at the
same k give different weights. For different k and \(k'\), the absolute
difference in the first term is \(2|k-k'||P-k-k'|/P\).
Here \(|k-k'|\ge15R\), and \(|P-k-k'|>R\) by the residues of H
and \(\ell+\ell'\) modulo 15. This difference exceeds any offset
correction.

## Reflection of the upper corrections

For the upper primary term put \(j=P-1-k\). The complete XOR over
positive e equals
\[
 \boxed{p(1+4(P-k))=p(HB+2-N).}
\]
To see this, the two Gray words of j and \(j+1=P-k\) differ only at
bit s. Every possible \(i=j+e\) with \(e>0\) has bit s set. Thus on
these columns the Gray agreement conditions for the two rows coincide.
At \(e=1\) the order numerator equals \(P-k=j+1<P/2\). It is
congruent to \((j+1)(j+2)\) modulo P because \(P\mid k^2\).
For all larger e the numerator is smaller than \(j+e\).
The [triangular reading](grid_parallel_pelldisklead.md#an-explicit-inverse-for-the-whole-block)
therefore applies from row \(j+1\) onwards. Its first equation
identifies exactly the positive-e sum with the displayed mark.
The \(e=0\) contribution remains separate.

The reflected integer \(1-2^q Z+B(H-\ell)\) is 4 modulo 15, one
modulo \(2^q\), and greater than one. A square root would be
\(\pm1\bmod 2^{q-1}\), too large unless it equals one. For the lower
side the correction norms reduce to \(c^2-c+2\bmod15\) with
\(c=2e+1\), always coprime to 15. Their nonsquare proof follows the
first-step argument. The same [zero certificates](grid_parallel_pelldisklead.md#full-size-zero-certificates)
apply through 65,536 with all prime-square exceptions restored.

## Counts and checks

| Stage | All labels | Trial survivors |
|---|---:|---:|
| First step after screening | 91,811,351 | 10,697,251 |
| Second step before reflection and new screening | 171,031,683 | 19,925,509 |
| After reflection | 149,317,227 | 17,395,606 |
| Lower grouped zeros | 11,423,765 | 1,326,335 |
| Reflected zeros | 28,330,480 | 3,346,637 |
| Remaining requests | 109,562,982 | 12,722,634 |

The replay compared 22,108 predecessor paths on 8,164 small labels
with direct interval expansion. It checked 2,042 two-step readings
against direct representation parities, including 660 marks, checked
1,054 inversions and verified 52 upper reflections directly.
An independent count starting from the last label and lifting each
strike modulo p to a strike modulo its square reproduced all
28,330,480 reflected zeros across the unscreened list.
The first full replay including the original trial sieve took about
14 CPU seconds on one low-priority thread. This timed the screening
and counting only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisksecond.py
~~~
