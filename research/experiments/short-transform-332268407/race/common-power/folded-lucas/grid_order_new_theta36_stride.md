# Fixed-stride parity with a reusable denominator

The [affine binary locator](grid_order_new_theta36_line.md) can use
\(B=1\) throughout. Independent random starts replace independent
strides. The 23-query schedule has a **50.736%** lower probability
of returning a certified prime, assuming exact answers for every
requested query on every draw. One query can combine up to 64
intervals. Charging separately for each coefficient of **one fixed
series** gives a different budget. The simplest schedule needs at most
**124 coefficients** and has a **50.1709%** lower bound.

These are bounds on the number of reads. Their indices still exceed
\(2^{332192805}\) at prize size. The [replay](grid_order_new_theta36_stride.py)
tests the denominator and search on reduced inputs. Fast extraction of
the full-size coefficients remains open.

On a [full-size group](grid_order_new_theta36_mask.md) of 20,480,000
positions a faster square test selected a verified composite. The
[repeated-prime step](grid_order_new_theta36_reuse.md) also works
with the exact queries in each schedule below.

| Width per window | Windows in successive groups | Rank screen | Bits | Single series | Two series | Success above |
|---:|---|---:|---:|---:|---:|---:|
| 320,000 | 64, 32, 16, 8, 4 | \(2^{24}\) | 23 | 266 | 160 | 50.7360% |
| \(2^{20}\) | 32, 16, 8, 4, 2 | \(2^{24}\) | 24 | 143 | 100 | 50.2428% |
| \(2^{20}\) | 32, 16, 8, 4, 2 | none | 26 | 145 | 83 | 50.2461% |
| \(2^{20}\) | 52 groups of one | none | 72 | 124 | 73 | 50.1709% |

Every row also uses one final proof if it produces a proposal.
The rows cover respectively 39,680,000, 65,011,712, 65,011,712 and
54,525,952 raw positions including possible repeated values.

## Two fixed series suffice

Keep \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+2Wq\),
\(K=\lceil X/S\rceil\) and the same
[fresh certified product q](grid_radial_seed.md#distribution-of-the-product).
Fix one power of two B, including 1, satisfying
\(B\le K/(2^{18}\ell)\) for width \(\ell\).
Each window starts at an independent uniform A in \([K,2K)\),
given q. Its labels are \(n_i=r+S(A+iB)\), \(0\le i<\ell\).
Write \(k_i=(n_i-13)/24\), \(d=SB/24\). For
\(E(t)=\prod_{j\ge1}(1-t^j)\) define in characteristic two
\[
 D(t)=\frac{E(t)^{13}}{1+t^d},\qquad
 H(t)=(1+t^{d\ell})D(t).
\]
The denominator is identical throughout the search.
For \(0\le u\le v<\ell\), interval parity is
\(D_{k_v}+D_{k_u-d}\), where subscripts denote coefficients. For a
whole window it is \(H_{k_{\ell-1}}\). In particular any union of
window intervals is a single coefficient of D times a sparse
polynomial. Align at the greatest right endpoint T and for each
interval add \(t^{T-k_v}+t^{T-k_u+d}\) to this polynomial. The largest
numerator in the first row has at most 128 terms. Overlapping
positions retain their multiplicities modulo two.

In each group concatenate all windows in draw order. In the first
two rows screen through \(2^{24}\) and use a **pooled** survivor
capacity of \(2^{16}\) or \(2^{18}\) times the number of windows,
respectively. Skip a group with zero survivors or more than its
capacity. Elsewhere take every position as a survivor. Read each
retained group's raw parity until the first odd result. With s
survivors in the current interval split immediately before survivor
\(\lfloor s/2\rfloor+1\) counting from one, read the left raw parity
and retain the odd half. Stop at one survivor and attempt one
[order and discriminant proof](grid_radial_order_tree.md#certificate)
with a fresh uniform base. Return no answer if the proof fails or all
groups are exhausted. In the absence of composite marks the odd
interval always contains a prime survivor.

For group i, counted from one, let m be its window count, R the
cumulative window count and \(2^j\) its capacity. Maximize each
of the following bounds over the possible first odd groups.

* With one sparse numerator per query, charge \(i+j\) bits.
* With D only, use \(2R+j\) coefficients. Every original window costs
  two endpoints. Each new cut is either at a cached boundary or adds
  a single endpoint inside one window.
* With D and H, obtain all R window parities from H. The first cut
  inside a window costs at most two D reads, one boundary and the
  cut. The opposite boundary follows from the cached H value. Thus
  \(R+2j\) suffices. With unscreened dyadic windows the initial cuts
  isolate one whole window before making any internal cut. In those
  rows \(R+1+\log_2\ell\) suffices.

## A prime-pair bound for fixed stride

The [single-position and composite estimates](grid_order_new_theta36_line.md#numerical-bounds)
hold at each fixed B. Given good q write
\(a=(W/\varphi(W))/\log X,\ a_-=a(1-2^{-26}),\ a_+=a(1+2^{-58})\).
A position has prime probability between \(a_-\) and \(a_+\), and
composite-mark probability at most \(f<2.635\cdot10^{-10}\).
Use a new factorial-moment bound since B is fixed.

At gap g, each \(p\nmid S\) forbids \(\nu(p)=1\) class of A for the
product of the labels when \(p\mid g\) and two otherwise. B has no
prime factors outside S. With \(z=2^{110620000}\) the
[window Selberg bound](grid_circle_windows.md#probability-that-a-window-works)
on the K starting positions gives a pair probability at most
\[
 \frac{2(S/\varphi(S))^2 C_*(g)}{(\log z)^2}
 +\frac{z^2(1+\log z)^2}{K},\qquad
 C_*(g)=\prod_{p\mid g,\ p\nmid S}\frac{p}{p-1}.
\]
Indeed the squarefree Selberg sum with factors \(\nu(p)/(p-\nu(p))\)
dominates the sum of \(1/(uv)\) over \(uv\le z\) with
\((uv,S)=(u,g)=1\), grouping by the radical. Removing the
coprimality constraints costs at most
\((S/\varphi(S))^2 C_*(g)\). The unrestricted harmonic sum is at
least \((\log z)^2/2\) by integration. In the upper square each
pair of sieve indices e,h costs at most \(\tau(e)\tau(h)\) residue
errors, yielding the displayed remainder.

Expanding \(C_*\) over squarefree divisors gives the mean gap upper
bound \(G<1.01064\) from the
[affine calculation](grid_affine_depth.md#prime-count-on-one-attempt).
Use \(K>2^{221243920}\) and \(q/\varphi(q)<1+2^{-492}\). For prime
count P in a window,
\[
 E[P(P-1)]\le \ell^2 U,\qquad
 U=2(1+2^{-492})^2(1.01064)
       \left(\frac{N}{110620000}\right)^2 a_+^2
  +(1+\log z)^2 2^{221240000-221243920}<18.229a_-^2.
\]
Thus the odd prime count probability lies between
\(h=\ell a_- -\ell^2 U>0\) and \(\ell a_+<1/2\) since
\([P\text{ odd}]\ge P-P(P-1)\).

## Pool first, then cap and split

Conditional on q the windows are independent. For m windows, odd
prime count before screening has probability at least
\((1-(1-2h)^m)/2\). The exact formula uses a product of the individual
even-minus-odd probabilities, each in \([0,1-2h]\).

In the screened rows take \(V=\prod_{19<p\le2^{24}}(1-1/p)\).
The [fixed-B variance calculation](grid_affine_sanity.md#survivor-count-at-fixed-b)
has \(C_Y=1\) here. On complete periods one window has mean \(\ell V\)
and variance at most \(\ell V\). Independence gives mean
\(\lambda=m\ell V\) and variance at most \(\lambda\) for all windows
combined. Changing the m uniform periods back to the actual starts
costs at most \(m\,2^{-1000}\) by the period bound in the
[rank calculation](grid_order_new_theta36_line.md#cost-of-discarding-an-oversized-line).
Thus subtract \(\lambda/(2^j-\lambda)^2+m\,2^{-1000}\) by Chebyshev
to get the retained group's odd prime lower bound \(g_i\).
This charges a single overflow event per group. Zero survivors
cannot hide a prime.

For the first three rows use \(1-\prod_i(1-g_i)\), subtract f times
all raw positions, and charge the global q and proof losses of the
affine locator. For the last row use the
[first-return estimate](grid_circle_stride.md#one-output). Per window
the probability p of proposing a prime is at least \(h-\ell f\)
and the probability c of proposing a composite is at most \(\ell f\).
The chance the first proposal is prime is
\(p\sum_{j=0}^{51}(1-p-c)^j\), increasing in p and decreasing in c.
This gives \((h-\ell f)(1-(1-h)^{52})/h\) before global losses.

## Independent controls

The replay checks 3,441 residue counts, including primes dividing
the wheel, step and gap, and verifies the harmonic comparison for 31
gaps. With \(q=127,\ W=6,\ X=2^{18},\ \ell=8\) and each of
\(B=1,2,4,8\), it constructs D by polynomial inversion and H by
multiplication. On 1,024 groups it checks 3,840 window values and
2,574 pooled or midpoint parities against independent
prime-times-square enumeration. Of 435 proposals, 326 passed the
base-two proof and 109 were composite. These small labels permit
many composite marks and test the need for the proof.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_stride.py
~~~
