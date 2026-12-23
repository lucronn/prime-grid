# Sharing the first squares of the fourth-power grid

The [replay](grid_heritage_shared.py) shares \(X_t=3^{2^t}\) over an
entire panel before applying the different \(v^3\) exponents. At
\(s=521,\ h=38\) it reached all 365 screened residues at \(t=11\) in
**0.111 ms**, versus **3.529 ms** separately. Including the \(v^3\)
startup reduced the gain to **1.28×**. Continuing the search recovered
the same three certified primes as the [original search](grid_heritage_supply.md).

The ordinary representation of the shared power doubles in length
each step. At prize size it reaches **6.97 TB at step 45**, out of
332,192,811 steps. A bound below rules out halving this common
representative at steps 28 through 45 even with independent short
fractional corrections at all 7,189,692 surviving labels. The prefix
saves a few operations per label and leaves the long individual chains.

## One wide power with short local divisions

Write \(A=(2^h(2^s-1))^4,\ k=v^4,\ n=1+Ak\). Convert the shared
integer X to digits in base A once. At each label start at the top
digit. If the current value is x in \([0,n)\) and the next digit is c,
take \(x=qk+r,\ 0\le r<k\). Replace x by
\[
                 c-q+Ar \equiv c+Ax\pmod n
\]
and add n once if negative. This works because \(0\le q\le A\)
and \(0\le c+Ar<Ak\). Each digit uses a division and multiplication
by at most 108-bit quantities, with no division by n. The initial
base conversion operates on the common integer. The result raised to
\(v^3\) equals the usual search state after t squares.

The table reports median CPU milliseconds over six alternating
trials for the full 365-label panel. The first three timings compute
\(X_t\bmod n\). The last two include \(v^3\). Ordinary starts with
\(3^{v^3}\bmod n\) and takes t squares. Folded starts with the
shared evaluation above and then raises the resulting residues to
\(v^3\). All creation, conversion and extraction costs are included.
Both sets of residues were compared at every label.

| t | Digits in base A | Separate powers | Shared X, direct remainders | Shared X, digit fold | Ordinary startup | Folded startup |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 1 | 3.270 | 0.020 | 0.043 | 14.761 | 11.565 |
| 11 | 2 | 3.529 | 0.149 | 0.111 | 15.065 | 11.757 |
| 12 | 3 | 3.760 | 0.529 | 0.205 | 15.380 | 11.751 |
| 13 | 6 | 4.061 | 1.296 | 0.439 | 15.621 | 12.087 |
| 14 | 12 | 4.352 | 2.824 | 0.901 | 15.725 | 12.371 |
| 15 | 24 | 6.601 | 7.834 | 2.699 | 20.878 | 15.730 |
| 16 | 47 | 4.859 | 12.214 | 4.194 | 16.324 | 15.656 |

The complete run used \(t=11\), then saved all nine checkpoints.
The Euler decisions agreed with direct powers. The second proof
passed at \(v=373,845,2509\), and the short proof passed at 373
and 2509. At the large parameters, even free computation of all
45 initial steps would remove only 0.0000136% of the square count.
The replay used reduced inputs for every actual power and only
192-bit interval arithmetic for the large sizes.

## Can all labels share a much smaller integer plus local corrections?

Take \(s=82589933,\ h=458270,\ M=4(s+h)=332192812\), \(V=2^{27}\).
Use any 7,189,692 distinct positive odd \(v<V\). Write \(X=3^{2^t}\).
For every \(28\le t\le45\), there is no shared fraction \(Y/D\) and
set of local fractions \(a_v/d_v\) satisfying
\[
 d_v(DX-Y)=D a_v\bmod(1+Av^4),\qquad
 |Y|\le DX/2,\quad 1\le D\le2^{4000000},\quad
 1\le d_v\le2^{128},\quad |a_v|\le 2^{128}.
\]
This even allows the denominators to be chosen after seeing X.
It concerns a single common rational representative with additive
corrections. It leaves open other encodings or computing a final
decision without reconstructing the residues.

### Finding a short interpolation interval

Define \(j=\lfloor\log_2 X/M\rfloor,\ c=\lfloor\log_2 X-jM\rfloor\),
\(m=4j+1\). Partition the \(V/2\) odd slots into
\(B=\lfloor7189692/m\rfloor\) consecutive blocks of nearly equal
length. One block contains at least m of the given labels.
Select m of them in increasing order \(v_i\). All differences divided
by two have absolute value at most
\(H=\lfloor(V/2-1)/B\rfloor\).

For \(W=2^{m-1}H!\) take the integer interpolation weights
\[
 w_i=W\prod_{\ell\ne i}\frac{-v_\ell}{v_i-v_\ell}.
\]
The positive and negative differences from any fixed node, divided
by two, are distinct on each side. If the distances to the block ends
are a and b slots, the denominator after removing \(2^{m-1}\)
divides \(a!b!\), hence divides \(H!\). Thus for every polynomial of
degree at most \(4j\), \(\sum_i w_i f(v_i)=W f(0)\).
The sorted node gaps also give
\[
 \sum_i |w_i|/W \le
 \frac{V^{m-1}}{2^{m-1}}\sum_{i=1}^m\frac1{(i-1)!(m-i)!}
 \le V^{4j}.
\]

### A top digit that cannot be canceled

Set \(T=D\prod_i d_i\) and \(U=(DX-Y)\prod_i d_i\). Then
\(TX/2\le U\le 3TX/2\) and
\(U=e_i\bmod n_i\), where \(e_i=T a_i/d_i\).
The replay uses \(L=m-1+H\cdot\mathrm{bits}(H)\) so \(W\le2^L\).
It verifies at each t that
\[
 L+c+4+4000000+128m<M-1,\qquad r=c-216j-6\ge128 .
\]
In fact the proof permits \(|a_i|\le2^r\).
Because \(4j<2^{20}\), Bernoulli's inequality gives
\(2^{Mj-1}<A^j<2^{Mj}\). Therefore
\[
 T2^{c-2}\le u_j=\lfloor U/A^j\rfloor<T2^{c+3},
 \qquad 2W u_j<A,\qquad |e_i|<A.
\]
Expand \(U=\sum_{l=0}^j u_l A^l\) with digits in \([0,A)\).
Since \(Ak_i=-1\bmod n_i\) for \(k_i=v_i^4\), the polynomial
\(Q(k)=\sum_{l=0}^j (-1)^l u_l k^{j-l}\) obeys
\[
 Q(k_i)=b_i n_i+k_i^j e_i,\qquad |b_i|\le(j+2)k_i^{j-1}\le V^{4j}.
\]
Interpolate \(Q(v^4)\) at zero and reduce modulo A. The left side
is \((-1)^j W u_j\) of magnitude below \(A/2\).
Consequently
\[
 u_j\le \sum_i |w_i|\,|b_i+k_i^j e_i|/W
      \le V^{8j}(1+T2^r)\le T2^{c-5},
\]
contradicting the lower bound. Direct small checks reconstructed the
integer weights at 5, 9, 21 and 45 nodes, verified every moment and
compared these congruences with exact integer powers, including
variable denominators.

| t | j | c | Required nodes | Allowed numerator bits r | Dense X |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 93,267,319 | 5 | 93,267,097 | 53.2 MB |
| 33 | 40 | 327,011,731 | 161 | 327,003,085 | 1.70 GB |
| 39 | 2,623 | 603,689 | 10,493 | 37,115 | 108.9 GB |
| 45 | 167,872 | 38,636,154 | 671,489 | 2,375,796 | 6.97 TB |

## Exact shared residues without local corrections

On the screened set every common prime of distinct labels exceeds V
and divides \(v^4-w^4\). It cannot divide \(v-w\) or \(v+w\), since
the sum is even and below \(2V\). The gcd is odd and therefore divides
\((v^2+w^2)/2<V^2\). For \(b=7189692\), multiplying the labels and
dividing by all pairwise gcds gives a lower bound on their lcm.
Its binary logarithm exceeds
\[
 b(M-1)-27b(b-1)=992689071344568.
\]
This requires over 124 decimal TB for a general dense lcm residue.
If \(DX-Y\) itself vanishes at every label and \(D,Y\) satisfy the
bounds above, then \(0<DX-Y\le3DX/2\). At \(t=49\) X has
892,254,565,955,502 bits, so this difference is still too small to
be a multiple of the lcm. This exact obstruction extends through
step 49.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_shared.py
~~~
