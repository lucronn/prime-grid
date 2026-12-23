# Jump directly to the common section of the grid

The last 32 steps of the [binary calculation](grid_parallel_pelldiskmix.md)
can be replaced by one formula shared by the whole shifted progression.
Before evaluating the series, many of the coefficient windows can be
added together by XOR. For the contiguous prefix through \(2^{30}-1\),
grouping reduces the number of binary coefficient positions passed to
the final calculation by a factor of about **181,687**. Constructing
those sums is still expensive. Storing even the grouped positions one
bit apiece would take 153.1 decimal petabytes.

On 620 reduced labels the jump returned every direct parity and,
after the square-divisor check, all 89 primes. Omitting the distant
row contributions missed 20 of those primes. With table construction
included, ordinary sieving was faster on all 15 controls.

[Replay](grid_parallel_pelldiskstride.py) ·
[Propagation of the grouped sums](grid_parallel_pelldiskstridefold.md) ·
[Reverse support theorem](grid_parallel_pelldiskreversebound.md) ·
[Trace formula in the other direction](grid_parallel_pelldiskdual.md)

## A common place for every label

Use \(h=m-3=332192805,\ L=2^h,\ s=q-2,\ J=2^s Z\), and
\[
 N=1+4J+8L\ell,\qquad k=(N-1)/4=J+2L\ell .
\]
Here \(Z\equiv1\bmod4\), \(2L\mid J^2\), and \(J/(2L)=\alpha\)
is between \(2^{-617736}\) and \(2^{-617735}\). Set \(H=2^{30}\)
and compute modulo \(z^H\). The selected grid uses
\(\ell=1+15t'\). We first allow every \(0\le\ell<H\).

Take \(t=\Delta(z)=z\psi(z)^8\), the tower \(B_i\) and the coefficient
polynomials \(C_s^{(h)}(t)\) from the [scalar construction](grid_parallel_pelldisklowlog.md).
Use enough scales to cover the full interval. Scales whose initial
power is still delayed at h only affect row zero, excluded below.
Write \(g(i)=i\mathbin{\rm XOR}(i\gg1)\), \(\nu(i)\) for its bit
count, \(\mathcal B_d\) for the product of \(B_i\) over the set bits
of d and \(U_d=t^{-d}\mathcal B_d\), a unit at the ordinary place.
Put
\[
 c=(J-\nu(J)-J^2/L)/2,\qquad
 W_{I,r}(t)=\sum_{w=0}^{H-1}
       [t^{c-g(r)+w}]C_{g(I)}^{(h)}(t)\ t^w .
\]
Negative powers in a coefficient request give zero.

All labels use the same conjugate J, since their exponents equal
\((2J+1)^2\bmod 8L\). After taking the \(8L\)-th root in the
projection formula the desired series is
\[
 \sum_{\ell<H}p(1+4J+8L\ell)z^\ell
       \equiv z^{J^2/(2L)}\,\sigma_J R_h .
\]
The theta denominator in the projection contributes only its leading
term through this precision. The next exponent in the normalized
unit is \(2L-2J-1\). The [order bound](grid_parallel_pelldiskreversebound.md#exact-row-test)
restricts \(I\ge J\) to \(I-J<k/(L-J)\), and \(I<J\) to
\(J-I<k/(J+1)\). These distances are less than \(2^{s-1}\).

## Three series suffice

For each eligible index use the following terms, with \(r\ge0\).
All right sides are evaluated at \(t=\Delta(z)\).

| Index I | Condition | Term |
|---|---|---|
| \(J+r\) | All | \(W_{I,r}U_{g(r)}/(1+z)\) |
| \(J-1-r\) | \(r<H/2\) | \(W_{I,r}U_{g(r)}/((1+z)\psi^4)\) |
| \(J-2^v+u\) | \(r=2^v-1-u,\ 0\le u<2^{v-1},\ 2^v\ge H\) | \(W_{I,r}U_{g(u)}\) |

The last line permits a single XOR of the \(W_{I,r}\) for each u,
before any multiplication or substitution. The implementation gathers
all windows by family and mask, multiplies by the corresponding units in t,
then substitutes \(\Delta\) only three times.

To verify the first two lines, use the [conjugate theta units](grid_parallel_pelldiskdual.md#a-formula-valid-at-all-powers)
at J. After removing the leading z power, each \(B_i\) for \(i\ge s\)
is \(\psi^4\) to the required precision. Indeed the two distances
to the adjacent root classes are both at least \(2^{s+1}-1\).
For \(i=s-1\) the denominator has the extra term z and the unit is
\(\psi^4/(1+z)\). The lower bits \(i<s-1\) see the ordinary place.
The mask for \(J+r\) adds \(g(r)\) to \(g(J)\) on disjoint bits.
For \(J-1-r\) it also clears bit s, whose multiplier has order
zero because \(Z\equiv1\bmod4\). The power c cancels the common
z order, and \(\psi^{8c+4\nu(J)}=1\bmod z^H\) by divisibility of
\(4(J-J^2/L)\) by H. This leaves exactly the first two multipliers.

For the third line \(g(r)=2^{v-1}+g(u)\). The ordinary unit
\(t^{-2^{v-1}}B_{v-1}\) equals \((1+z)\psi^4\bmod z^H\).
The sibling theta series starts with \(1+z\), the denominator has
first correction at \(2^{v+1}-1\), and the power
\(\psi^{-8\cdot2^{v-1}}\) is one to this precision. Thus the high
bit removes the common denominator of the second line.

## Counting windows without generating them

Let \(P(u)=g(u)+(u-\nu(u))/2\). The positive-order test for a
window coefficient is \(b>0\), where
\[
 b=L(2(c-g(r)+w)+\nu(I))-I(L-1-I).
\]
For \(I=J+r\), this becomes
\(2L(w-P(r))+(2r+1)J+r(r+1)>0\), so the first w is \(P(r)\).
Here \(r<2^{32}\), so the two positive corrections sum to less
than \(2L\). At \(I=J-1\) the first w is one. For every other
negative offset use \(r=2^v-1-u,\ 0\le u<2^{v-1}\). Then
\[
 b=2L(w-P(u))-(2r+1)J+r(r+1).
\]
The first w is \(P(u)+1+\delta_v\), with
\(\delta_v=\lfloor 2^{v+1}\alpha\rfloor\).
Indeed \(P(u)\ge u\), so only \(u<H\) can occur. The correction to
\(2^{v+1}\alpha\) inside the floor is a subtraction of
\((2u+1)\alpha+r(r+1)/(2L)\), less than \(2^{-64}\).
For \(v<617735\) the corrected quantity is positive and below one.
For larger v the replay checks the leading 64 fractional bits through
the first excluded band. The expression grows with r throughout the
possible range, so later bands are also excluded.

For a prefix of length n count indices with \(P(u)<n\) and sum
\((n-P(u))_+\) for the window widths. Each width counts distinct
coefficient positions. The coefficient at w has leading output w,
so it is used somewhere in this contiguous prefix. Taking
\(b=2^j,\ 0\le x<b,\ j\ge1\) gives
\[
 P(b+x)=b+P(x)+[x<b/2](b-1).
\]
This yields the two counts recursively, using complete blocks when
the threshold reaches twice their size. For \(b\ge4\),
\(\sum_{x<b}P(x)=b(3b-j-3)/4\). To see this, write
\(P(x)=x+2d-\operatorname{popcount}(d)\) with
\(d=(x\gg1)\mathbin{\rm AND}(\mathbin{\rm NOT}x)\).
Each of the low \(j-1\) bits of d is set in exactly \(b/4\) cases.
An independent split at bit 15 with sorted low halves and prefix
sums agreed on 92 counts and width sums at prize size.

| Contiguous prefix | Rows | Grouped rows | Input bits | Grouped bits |
|---|---:|---:|---:|---:|
| Through the first survivor, \(\ell=61\) | 19,767,548 | 96 | 770,933,490 | 4,272 |
| Through the last survivor, \(\ell=1073741701\) | 331,644,489,695,232 | 1,610,612,736 | 222,562,472,509,914,166,067,200 | 1,224,978,913,692,745,728 |
| Through \(H-1\) | 331,644,489,695,262 | 1,610,612,766 | 222,562,512,970,541,908,885,534 | 1,224,979,110,187,499,550 |

These are counts for contiguous prefixes. For the 8,334,407 trial
survivors alone, the [group recurrence](grid_parallel_pelldiskstridefold.md)
also proves a lower bound for explicit enumeration. After 157 reverse
steps, even one nonempty XOR of survivors needs at least \(2^{130}\)
different grouped windows under that approach. The next calculation
would have to reach a selected sum without listing these windows.

## Reduced checks

The jump reproduced every one of 56,790 net incidences found by
walking the original reverse rule and canceling duplicates.
The full forward tables supplied the input coefficients in the
following reduced measurements. Times are median CPU milliseconds
over three runs, with each column timed independently.

| Depth | J | Labels | Table | Jump | Combined | Direct products | Sieve |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 256 | 8 | 1.490 | 0.065 | 1.551 | 0.033 | 0.033 |
| 12 | 1,024 | 32 | 9.205 | 0.289 | 9.494 | 0.173 | 0.106 |
| 13 | 2,048 | 64 | 26.910 | 0.885 | 27.795 | 0.916 | 0.206 |
| 14 | 4,096 | 128 | 109.652 | 3.206 | 112.858 | 7.605 | 0.422 |
| 14 | 10,240 | 128 | 109.037 | 3.705 | 112.714 | 7.583 | 0.419 |

Across all 15 controls the 118 marks agreed with direct products and
independent circle counts. Removing labels with square divisors gave
the 89 prime flags found by FLINT and the ordinary sieve. Removing
the distant family instead changed 124 parities and missed 20 primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskstride.py
~~~
