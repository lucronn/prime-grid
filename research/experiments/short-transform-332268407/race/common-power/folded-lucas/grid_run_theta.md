# Opposite bands and a shared prime filter

Moving 232 columns left shifts the multiples of 25 one diagonal step
forward and the multiples of 49 one step back. On 32 fresh lines the
two bands caught **1,342 of 2,124 composite hits**. Extending the check
to all square divisors returned exactly the **15,603 primes** among
95,563 eligible pixels. The underlying two-square sieve is a variant
of the classical quadratic-form sieve.

[Picture](<../../../../../figures/Square bands in Prime Grid.png>) · [Viewer](<../../../../../../Explore Prime Grid.html>) · [Replay](grid_run_theta.py) · [Native sieve](grid_run_theta.cpp) · [Plot](grid_run_picture.py)

## Where to look

Use the upper half only. Its reflection repeats the values. Start line
\(s\) at column \(16383-232s\) on the center row and take \(k\) steps
up and left. The number at that pixel is
\[
 n=1+232s+32768k .
\]
The center line \(s=0\) gave the two residue classes \(k=18\bmod25\)
and \(k=34\bmod49\). Choose the shift by requiring \(32768+232=33000\)
to be divisible by 25 and \(32768-232=32536\) by 49. Both slopes
then follow by substitution, since the step is invertible modulo each
square. The choice also preserves the starting residue modulo eight.
The slopes were fixed before the new scan.

| Divisor | Predicted steps on line \(s\) | Multiples in the full scan | Composite hits in the filter |
|---|---|---:|---:|
| 25 | \(18+s\bmod25\) | 11,465 | 906 |
| 49 | \(34-s\bmod49\) | 5,856 | 464 |

The viewer read all \(32\cdot8959=286688\) distinct pixels with
\(1\le s\le32\) and \(1\le k\le8959\), ending at the left edge on
line 32. Both predictions agreed with direct divisibility at every
pixel. Use \(n=17\bmod24\) for the filter. A hit means there are an
odd number of positive solutions to \(n=x^2+y^2\) with \(x\) odd
and \(y\) even. Of 17,727 hits, 28 appeared in both square bands.
The two bands therefore catch \(906+464-28=1342\), or 63.18% of
the extra hits. In the picture each row is one line and each column
a remainder of \(k\). We colored a cell green when it contained hits
and all of them were composite. In both plots this rule picked exactly
the predicted cell in every row.

## Why the square filter is exact

For a nonsquare \(u\) write \(b(u)=\tau(u)/2\bmod2\), where \(\tau\)
counts positive divisors. For \(n=17\bmod24\) the positive two-square
count above has parity \(b(n)\). Indeed \(n\) is a nonsquare modulo
three and \(1\bmod4\). If any prime \(3\bmod4\) has odd exponent,
at least two such primes do. Both the representation count and
\(b(n)\) vanish. Otherwise the sum-of-two-squares theorem gives
\(\prod_{p\equiv1\bmod4}(v_p(n)+1)/2\) positive pairs with the odd
coordinate first. The omitted factors in the divisor count are odd.

The divisor count is twice an odd number exactly for
\(n=p^{4v+1}a^2\), with \(p\) prime, \(p\nmid a\) and \(v\ge0\).
Thus every prime passes, and each composite pass has a square divisor
larger than one. Any \(d^2\mid n\) leaves a cofactor \(17\bmod24\),
because \(d\) is prime to six. It suffices to strike
\(1<d\le\sqrt{n_{\max}/17}\). For a line starting at \(u\), all the
corresponding steps satisfy \(k=-u\,32768^{-1}\bmod d^2\).
This filters a whole progression at once.

To compute the parities write \(B=32768\). Since \(n=1\bmod8\),
\(4\mid y\). Both coordinates are units modulo three. For each
positive \(y<B\) divisible by four and prime to three, look up one
odd solution to \(x^2=u-y^2\bmod B\). The four roots in \([0,B)\)
are \(r,B/2-r,B/2+r,B-r\) for the unique \(0<r<B/4\). Toggle one
bit for each in-range sum at its step. The viewer's progression sieve
and FLINT primality tests independently confirmed the answer.

### Center controls and timings

On the original center line and its numerical continuation restrict to
\(n=1+32768k=1+2^m h\) with odd \(m\) and odd \(h=5\bmod6\).
The continuation uses the same viewer function beyond the visible edge.

| Segment | Eligible | Odd parity | Removed by squares | Verified primes |
|---|---:|---:|---:|---:|
| Steps 1 through 16,383 | 3,636 | 627 | 69 | 558 |
| Steps 16,384 through 32,767 | 3,643 | 587 | 62 | 525 |

One single-threaded run took a median **0.034 ms** for parity and
square removal versus **0.069 ms** for a complete progression sieve.
Both build their own tables. The next calculation below applied to
\(5n\) needs \(5\nmid n\). Of 5,824 eligible steps it passed 1,166,
including 1,083 primes. Of its 83 extra hits, even trial division
through 251 leaves \(409^2\cdot5009\) and \(733^2\cdot1913\).
With individual Proth confirmation this version took 0.179 ms,
versus 0.209 ms for trial division through 251 followed by Proth
and 0.514 ms for Proth alone. These are 55 rotated CPU timings on
small numbers, excluding compilation, the viewer and reference checks.
Sub-millisecond timings vary between runs.

## Applying parity across the fourfold layers

Use the [candidate construction](proth_binary_interval.md) with
\(N=50331647\), \(L\) the lcm of the numbers through \(N\) coprime to six,
\(H=L^2,\ m=186964201,\ Y=2^m H\). The [fourfold layers](grid_divisor_runs.md)
use \(A=6j+5,\ n=1+4^tY/A\). Since \(A\mid L\), every \(n\) is 1
modulo \(L\), including modulo 25 and 49. Thus the two particular bands
above are already excluded. A separate [shared-divisor test](grid_run_late.md)
proved **8,994 additional composites** across layers 1–31, leaving
255,788,750 positions after these screens. Each rejection has an explicit
divisor.

Take \(t=1,\ldots,9\) and even labels \(j=2i,\ 0\le i<K=2^{22}\).
Then \(A=12i+5,\ n=17\bmod24,\ (A,n)=1\). Both factors are
nonsquares and \(D=An=4^tY+A\) is \(1\bmod12\). The parity of the
number of positive solutions
\[
 D=x^2+y^2,\qquad x=3\bmod6,\quad y\ {\rm even},\quad 3\nmid y
\]
is **\(b(A)b(n)\)**.

* If a prime \(3\bmod4\) occurs to an odd power, its operand has at least
  two such primes to odd powers. Coprimality keeps their exponents odd in
  \(D\). Both sides vanish.
* Otherwise the signed representations with odd first coordinate number
  \(2\prod_{p\equiv1\bmod4}(v_p(D)+1)\). Since \(A=2\bmod3\), a split
  prime \(p=5\bmod12\) occurs to an odd exponent \(e\) in \(A\). Fix
  \(p=\pi\bar\pi\) in the Gaussian integers. Complement the exponent
  \(r\) of \(\pi\) to \(e-r\) and vice versa. The ratio is
  \((\pi/\bar\pi)^{e-2r}\), which is 1 modulo two and purely imaginary
  modulo three. Indeed both coordinates of \(\pi\) are nonzero modulo
  three and their squares agree. This pairs the representations with
  \(3\mid x\) and those with \(3\mid y\), preserving the odd coordinate.
* Halve the count and divide by four sign choices. Axes are absent.
  The result modulo two equals \(\tau(D)/4\bmod2=b(A)b(n)\), since the
  remaining factors of the divisor count are odd.

For \(b(A)=1\), an even count proves compositeness. An odd count calls
for a final check. Every prime in this family satisfies
\(3^{(n-1)/2}=-1\bmod n\) by quadratic reciprocity. Conversely this
congruence proves primality by Proth's theorem because \(H/A<2^{m+2t}\).
Positions with \(b(A)=0\) carry no information about \(n\).

### One pair of field elements

Write \(x=6r+3,\ y=2|3v+1|\), with \(r\ge0,\ v\in\mathbf Z\). Then
\((D-13)/12=3r(r+1)+3v^2+2v\). In \(\mathbf F_2[[z]]\) put
\(E_d=\prod_{j\ge1}(1-z^{dj})\) and
\(\Psi(z)=\sum_{r\ge0}z^{r(r+1)/2}\). The generating function is
\[
 F(z)=\Psi(z^6)\sum_v z^{3v^2+2v}=\frac{E_3^9}{E_1}.
\]
The two factors reduce to \(E_6^3=E_3^6\) and
\(E_6^2 E_1/(E_2 E_3)=E_3^3/E_1\) by the Jacobi product and squaring.
Independent expansion checked 25,000 coefficients and 5,713 coprime pairs.

Set \(c_t=(4^tY-8)/12\). The answer at \((t,i)\) is \([z^{c_t+i}]F\).
With the [existing decoder](proth_eta.py) use a primitive element
\(\alpha\) of \(\mathbf F_{2^{26}}\). For \(\beta=\alpha,\alpha^3\) seek
\[
 M_\beta=\sum_{t=1}^9\beta^{1+(t-1)K}
       [z^{c_t}]F(z)(1+\beta/z)^{K-1}.
\]
The last factor supplies exactly the \(K\) geometric weights because
\(K\) is a power of two. For a common coefficient at \(c_9\), substitute
\(z^{R}\) for \(z\) inside each term and multiply it by
\(z^{2(R-1)/3}\), where \(R=4^{9-t}\), keeping \(\beta\) fixed.
This uses \(c_{t+1}=4c_t+2\).

Each hit contributes \(x=\alpha^{1+(t-1)K+i}\) and \(x^3\).
The labels are distinct since \(9K<2^{26}-1\). For two hits their sum
\(s\) is nonzero and their product is \((M_{\alpha^3}+s^3)/s\).
A quadratic gives the two roots, whose exponents recover the labels.
A singleton gives zero product and the empty set gives two zero sums.
More hits may alias or fail to decode. Each output needs confirmation.

All 300 supplied zero-, one- and two-hit cases decoded correctly. Six
scaled nine-layer scans computed the field sums by counting the actual
lattice points. With \(L=125,m=17,A=5\), the two hits were the prime
\(1677721600001\) and \(26843545600001=13^2\cdot158837547929\). The
Proth check rejected the latter. With \(L=85,m=17,A=5,17\), obtaining
the two sums for 18 candidates took 47.223 ms against 0.040 ms for
direct modular powers in Python. This comparison measures those
implementations only. The full layer-nine loop alone would scan
over \(2^{166096426}\) possible first coordinates. Obtaining these
52 bits cheaply remains open.

## Testing a shorter coefficient calculation

[Inverse replay](grid_run_inverse.py) · [Groups of eight](grid_run_octets.md) · [Separate one-pass bound](grid_run_parity.md) · [Curve witness bounds](grid_run_witness.md)

Over \(\mathbf F_2\), let \(W(q)=\sum_{s>0,3\nmid s}q^{s^2}\),
\(U=W+W^4=qW'\). The [theta identity](proth_eta_field.md) gives
\(\Delta(q^9)=UW^8\) for the odd-square series \(\Delta\). Thus
\(P(q)=q^{13}F(q^{12})=W^4\Delta(q^9)=W^{13}+W^{16}\).
Put \(v=W^{-1}\) for compositional inversion and write
\(v(w)^{-A}=\sum_i b_iw^i\) with \(i\ge-A,\ i=1\bmod3\).

Taking the even coefficients and halving their indices sends \(W^j\)
to \(W^{u(j)}\), with \(u(j)=j/2\) for even \(j\) and \((j+3)/2\)
otherwise. For odd \(j\), adding \(q(W^j)'\) removes odd exponents
and leaves \(W^{j+3}\), also for Laurent series. After \(m+2t\)
steps put \(B=2^{m+2t}\). The resulting index is the least integer
\(k\ge j/B\) satisfying \(Bk=j\bmod3\), by repeated rounding.
The two powers at \(i+13,i+16\) cancel unless \(i+13=Bk\).
As \(A<B\), this gives the exact answer
\[
 [q^{BH+A}]P(q)=\sum_{\substack{1\le k\le H\\ k=1\bmod3}}
 b_{Bk-13}d_k,\qquad d_k=[q^H]W^k(1+W^3).
\]
The nonpositive part of the inverse power contributes zero. The last
weight \(d_H=1\). The weights \(d_k\) repeat in groups of eight after
the first singleton. The first and last groups are active for the real
\(H\) by the [Hecke calculation](grid_run_octets.md).

Formal change of variable in a residue using \(qW'/W=1+W^3\) gives
\[
 b_{Bk-13}=[q^A]P(q)W(q)^{-Bk}
 =\sum_{d=1}^k [q^{-d}]W(q)^{-k}\,[q^{Bd+A}]P(q).
\]
The constant term of \(W^{-k}\) pairs with a zero since \(A=5\bmod12\).
Positive powers cannot contribute since \(A<B\). The term at \(d=k\)
has coefficient one. This route back to ordinary powers therefore
requires the original target at \(k=H\). Direct inversion agreed with
all 116 scaled outputs, of which 41 were one. Keeping only the
nonpositive part missed all 41. The replay checked 1,780 individual
coefficients of the change of variable.

## What a fast evaluation would buy under a model

The [population replay](grid_run_population.py) enumerates 859,501
offsets with \(b(A)=1\) per layer, including 754,986 primes. For
7,735,509 eligible positions, 128,076 divisor records establish
127,024 distinct zero parities. Direct reduction of the full \(Y\)
modulo each \(q^2\) verifies valuation one. If \(n/q\) were square,
\(q\) would be \(17\bmod24\) and a quadratic residue at every prime
from 5 through 59, since \(n=1\bmod L\). Every observed divisor fails
one of these conditions. This rechecks the known exclusions in this
subset, leaving **7,608,485 unresolved**.

For a sensitivity calculation use the [shared-residue model and GRH
bounds](proth_interval_budget.md) with finite \(T\ge2^{85}\),
\(\lambda=1.20\cdot10^{-7}\) and independent final thinning. At each
prime \(q\) the forbidden relation on layer \(t\) is
\(2\cdot4^t V_q^2=-A\bmod q\) with the same uniform nonzero \(V_q\)
across labels. Condition on the primes through \(Z=67108861\), the
[403,216 primes above \(2^{30}\)](grid_proth_windows.md) and
[2,400 more above \(Z\)](grid_run_late.md). Other archive data are
outside this calculation. The layer multiplier is square. Thus the
same marginal bounds apply with an extra log correction at most
\(2\cdot2400/(Z-3)+2\cdot403216/(2^{30}-3)\). The resulting interval
is approximately \([\ell,h]=[1.21150,1.22847]\cdot10^{-7}\).

For \(r\le13\) distinct positions the joint probability divided by
the product of the marginals differs from one by at most
\(8\binom r2/(Z-1)\). The lower comparison follows by the union and
product bound in the linked model. For the upper comparison a pair
can share an excluded residue only at \(q\mid4^dA-A'\), where
\(d\) is the layer distance. This difference is nonzero and below
\(4^8N<Z^2\) in absolute value. Each pair can collide at most once
above \(Z\). Removing a duplicate exclusion costs at most
\(\exp(2/(Z-2))\) in the ratio, giving the stated error.

For \(C=7608485\), an independent lower comparison for exactly one
or two primes is
\[
 (1-h)^C\left(C\frac{\ell}{1-\ell}+
       \binom C2\left(\frac{\ell}{1-\ell}\right)^2\right).
\]
For exactly \(j=1,2\), apply inclusion-exclusion to the absence of
any further hit after fixing \(j\) hits. Truncation after 11 extra
terms is a lower bound. Sum the relative errors above with weights
\((Ch)^{j+k}/(j!k!)\), \(0\le k\le11\), and bound the independent
remainder by the same weight at \(k=12\). Together the errors are
below \(8.29\cdot10^{-7}\).

Separately assume conditional square-divisibility probability at most
\(2/(q(q-1))\) per unresolved label at every unqueried prime,
including beyond \(T\). Partial summation using
\(\pi(x)<1.256x/\log x\) and \(\pi(Z)=3957809\) bounds the total
square risk by
\[
 \frac{2C}{Z-1}\left(\frac{2.512}{\log Z}-\frac{\pi(Z)}{Z}\right).
\]
The comparison 0.52882336 less both errors and 0.01823315 square
risk gives a **conditional modeled lower bound of 0.51058** for
finding one or two primes without an extra raw hit if both field
sums are available. This depends on the assumptions and the missing
computation. The earlier T4 extrapolation reserves 1,000 seconds for
setup, twice 2,256,001 seconds for Proth tests and 564,000 seconds
for independent checking. It leaves 26,458,998 seconds in a 365-day
year for both sums and decoding. The tested algorithms exceed that
budget at prize size.

## Replay

Run in this directory with the existing local viewer, saved residue
tables, offline Python environment and Apple Clang.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_theta.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_picture.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_population.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_inverse.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_octets.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_late.py
~~~
