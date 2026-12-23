# Exact paired counts for every subset of the 27-bit grid

One pair of periods and a parity bit suffice for every
[normalized circle count](grid_inspector_cube_circle.md) in any
selected batch. The formula gives **exact weighted sums** over
arbitrary fields. In smaller examples it reproduced 243 signed
sums and all prime decisions on 512 labels. The largest shared
calculation took 234 ms against 40 ms for separate square counts.

Each of the two tables in this calculation has rank exceeding
\(2^{152400376}\) at prize size. This holds even after combining any
nonzero weights over any chosen addresses in the second table.
A method that sums their entrywise products without representing
either table could bypass the rank bound.

[Replay](grid_inspector_cube_joint.py) ·
[Separate periods and a false positive](grid_inspector_cube_periods.md) ·
[Exact test at small moduli](grid_inspector_cube_precision.md)

## Keeping the residues together

For \(n_A=16B^2V_A^2\) let \(C_A\) count the normalized points
on \(1+16n_A^2\). Choose R to be the largest selected radius or
the full grid maximum. Put
\[
          m=R-1,\quad h=R+1,\quad L=mh,\quad g(u)=u+4u^2.
\]
The periods are odd and coprime. Store a value z in cell
\((z\bmod m,z\bmod h)\). For each parity b use the following
two tables, adding entries in a cell.

* \(G_b\) puts one at \(g(u)\) for \(-R/2\le u<R/2,\ u=b\bmod2\).
* \(T_b\) puts weight \(w_A\) at \(n_A^2-v^2\) for every selected A
  and every \(1\le v\le R,\ v=b\bmod2\).

Then
\[
             \sum_{b,i,j}G_b(i,j)T_b(i,j)=\sum_A w_A C_A .
\]
Indeed a match makes \(g(u)+v^2-n_A^2\) divisible by L. Matching
parity makes it even, so it is divisible by \(2L\). Its range is
from at least \(1-R^2\) to at most \(2R^2-R/2-n_A^2<2L\).
It vanishes. Every solution lies in the correct smaller box for
its n since the first excluded u on either side has \(g(u)>n^2\).
This also explains why a product of separate histograms loses
information. A weighted sum of the counts still needs a way to
recognize which individual counts equal one.

## How much of a table can cancel?

The archived factors and the 61,025-bit variable product give
\(2^{166096407}<R<2^{166218458}\). The following bound will be
used both for L and for differences of target squares:
\[
             0<z<2^{332436925}\quad\Rightarrow\quad
             \tau(z)<2^{13696000}.
\]
Charge \(e\log_2(p)/26\) against \(\log_2(e+1)\) at each
\(p^e\parallel z\). The first increment has positive excess only
for \(p<X=2^{26}\). By counting 5,760 residues coprime to 30,030
per period and adding back the six small primes, its total excess
is at most
\[
         6+\frac{5760}{26\log 2}(X/30030+\log X)<720013.
\]
This integrates the prime-count bound against \(1/(26t\log2)\).
Later increments have positive excess only at \(p<(3/2)^{26}<37877\)
and exponent below 38, since \((39/38)^{26}<2\). Their sum at
one prime is below five bits by telescoping the ratios
\((j+1)/j\) from the second through the 37th increment.
The resulting bound is less than 13,695,434 bits.

Let a be the number of nonzero weights. Each contributes \(R/2\)
distinct entries to a given parity table before combining addresses.
Two equal cells from different addresses would imply
\[
                  v^2-w^2=n_A^2-n_D^2\pmod{L}.
\]
Both differences are even, each of magnitude less than L.
The only possible wrap is zero. For each ordered pair of different
addresses there are at most \(\tau(|n_A^2-n_D^2|)\) such pairs
of positive integers by the difference of squares. Consequently
the support e after any cancellations satisfies
\[
              e\ge aR/2-a(a-1)2^{13696000}>2aR/5
\]
since \(a\le2^{27}\). For the first table the same support bound
holds with \(a=1\) by injectivity and range of g.

## Rank from rows and columns

Let \(E_m,E_h\) be the sums of squared support sizes of the rows
and columns, respectively. In each parity class the inputs are
distinct modulo \(q=m,h\). For the unshifted square side the
number of residue pairs solving \(v^2-w^2=c\bmod q\) is at most
\[
      \sum_{x\bmod q}\gcd(x,q)=\sum_{d\mid q}d\varphi(q/d)\le q\tau(q)
\]
since \((v-w,v+w)\) is an invertible change of variables.
The same holds for g by using \((u-w,4u+4w+1)\).
Any prescribed shifts are allowed. Summing over all ordered
pairs of addresses bounds \(E_q\le a^2 q\tau(q)\).
The first table again takes \(a=1\).

For any matrix with e nonzero entries and rank r over a field,
\[
                           e^3\le r E_m E_h.
\]
To see this, scan the nonzero rows in order of increasing support
size and retain a row if it increases rank. For column j of size
\(b_j>0\) let \(\alpha_j\) be the size of the first retained row
touching it. A skipped row is in the span of earlier retained
ones, so every incident row has size at least \(\alpha_j\).
Thus \(\sum b_j\alpha_j\le E_m\). Each retained row of size d
first touches at most d columns, giving \(\sum1/\alpha_j\le r\).
Apply Hölder to the cube roots of \(1/\alpha_j,b_j\alpha_j,b_j^2\)
and sum. Since \(\tau(m)\tau(h)=\tau(L)\), the table ranks satisfy
\[
               r>\frac{R}{16a\tau(L)}>2^{152400376}.
\]
This excludes a short sum of products of separate row and column
functions representing the whole table, even if the functions are
tailored to the grid. It says nothing about a direct scalar formula.

## Reduced checks

All \(3^5=243\) choices of weights in \(\{-1,0,1\}\) at
\(n=4,8,12,16,20\) agreed with separate counts. A second
implementation checked 1,050 weighted tables by sparse elimination
at \(R=16,32,64\) in characteristics 2, 3 and 17, with four
addresses per table and both parities. All passed both the support
inequality and the energy tests. The replay includes dense field
checks of both tables and weighted examples.

One low-priority CPU run gave the following times. The comparison
uses every even radius from 2 to R. At each radius FLINT independently
checked the prime decision from the exact count.

| R | Labels | Signed sum | Paired ms | Separate counts ms |
|---:|---:|---:|---:|---:|
| 64 | 32 | 15 | 0.451 | 0.109 |
| 256 | 128 | 72 | 8.611 | 1.451 |
| 1,024 | 512 | 16 | 233.842 | 40.473 |

The implementation visits R square entries per address and does
additional dictionary work. This cost rules out extending it by
direct enumeration.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_joint.py
~~~
