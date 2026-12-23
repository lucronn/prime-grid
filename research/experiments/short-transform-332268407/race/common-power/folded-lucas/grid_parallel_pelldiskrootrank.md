# A common two-bit test on the disk coordinates

For the [shifted disk](grid_parallel_pelldisk.md), every solution of
\(x^2+8y^2=N_t\) must pass the same high-bit test on y. It uses one
2-adic square root and compares just two adjacent bits. The test already
has large matrix rank when the bits of y are divided into a low group
and a high group.

| Domain of y | Exact rank over any field | Real rank for RMS error at most \(1/4\) |
|---|---:|---:|
| Odd, \(0<y<2^{166096402}\) | \(>2^{55365443}\) | \(>2^{83048136}\) |
| Same interval, coprime to 30 | \(>2^{55365438}\) | \(>2^{83048128}\) |

The columns use different cuts. An exact rank bound applies to any
sum of products of a low-only feature and a high-only feature, including
a linear digit scan with that many states at the cut. The second row
allows arbitrary outputs on excluded inputs. Error is uniform over
the specified domain. These bounds apply to representing this
particular filter. A direct calculation of the final parity, or
a nonlinear arithmetic test at one input, could bypass the filter.

[Replay](grid_parallel_pelldiskrootrank.py) ·
[Reason for the representation parity](grid_parallel_pelldisklog.md#compressing-the-marks)

## One root shared by every label

Let \(R=166096419,\ m=332192808,\ q=330095656\). Each candidate
satisfies \(2^m<N_t<2^{2R}\) and \(N_t=1\bmod 2^q\).
Choose the sign of x so \(x=1\bmod4\). The unique 2-adic root
\(f(y)=\sqrt{1-8y^2}\) congruent to 1 modulo four satisfies
\(x=f(y)\bmod 2^{R+2}\). Indeed \(x+f(y)\) has valuation one and
\(q\ge R+3\). Because \(|x|<2^R\), the zero-based bits R and
\(R+1\) of \(f(y)\) agree. Write A for the binary indicator of
this equality. In the selected interval \(8y^2<2^{m-1}\), so
the real-size test permits every one of these y at every label.
The restriction to odd y examines scale zero. Since \(N_t=2\bmod15\),
neither three nor five can divide y at an actual solution.

For a cut b, put
\[
 s=R-b-1,\quad D=2^s,\quad W=2^{b-s},\quad
 y=u+2^b j,\quad 0<u<2^b\text{ odd},\quad 0\le j<D/2^{16}.
\]
Assume \(b\ge s+1,\ s>16\). The top s bits of the root modulo
\(2^{R+2}\) are
\[
 c(u)+p(u)j\bmod D,\qquad
 c(u)=\left\lfloor\frac{f(u)\bmod 2^{R+2}}{2^{b+3}}\right\rfloor,\qquad
 p(u)=-u/f(u)\bmod D.                                        \tag{1}
\]
In fact \(f'(u)=-8u/f(u)\) and all terms beyond the linear one have
valuation at least \(2b+2\ge R+2\). This follows from the convergent
expansion \(f(y)=1-\sum_{n\ge1}2^{n+1}C_{n-1}y^{2n}\), with
\(C_i=\binom{2i}{i}/(i+1)\) the Catalan numbers. Also \(p(u)\)
permutes the odd residues modulo D. The valuation of
\(f(u)-f(v)\) is at least \(2+\nu_2(u-v)\), so the valuation of
\(u/f(u)-v/f(v)\) equals that of \(u-v\).
The test A equals one when (1) lies in the first or last quarter.

## An exact minor from one slope

Use \(s=55365462,\ b=110730956,\ w=b-s=s+32\).
Fix an odd a modulo D and take all \(u_i=a+Di,\ 0\le i<W\).
The slope is fixed. Write \(F(i)=f(u_i)\) and
\(\Delta_tF(i)=F(i+t)-F(i)\).
For \(0<t<W\) and distinct i and j,
\[
 \nu_2(\Delta_tF(i)-\Delta_tF(j))
       = 2s+3+\nu_2(t)+\nu_2(i-j).                            \tag{2}
\]
After dividing the mixed difference by \(D^2t(i-j)\), the quadratic
term gives \(-8\). Every higher term gives a multiple of 16, since
its coefficient is divisible by eight and its mixed difference
quotient modulo two is its second derivative, which is even.
This proves (2).

Modulo \(2^{R+2}=2^{2s+3}W\) the W values of \(\Delta_t F(i)\)
are therefore a single equally spaced class, spacing
\(2^{2s+3+\nu_2(t)}\), each value occurring \(2^{\nu_2(t)}\) times.
Indeed (2) makes equality equivalent to equality of i modulo
\(W/2^{\nu_2(t)}\). If \(c(u_i)=c(u_{i+t})\), their difference has
a representative of magnitude below \(2^{b+3}\). There are at most
\(2W/D+2^{\nu_2(t)}\) such i, even allowing i+t beyond the interval
when counting differences. Including both orders and the diagonal,
the total number of equal-phase pairs is at most
\[
 4W(W-1)/D+(w+1)W < (17/4)W^2/D
\]
because \(\sum_{t=1}^{W-1}2^{\nu_2(t)}=wW/2\).
By Cauchy–Schwarz there are more than \(D/5\) distinct phases.
Restricting to rows with \(\gcd(u_i,15)=1\) retains more than half
the rows, hence more than \(D/17\) distinct phases.

Choose \(d=1\) or 15 respectively, \(P=d2^{15}+1\), and choose a by
\(d p(a)=P\bmod D\). Use columns \(j=d k\) for
\(0\le k\le\lfloor(D/2-1)/P\rfloor\). These fit the domain and
preserve the optional condition modulo 15. As k increases, the
phase moves by P at each step through less than one half period.
A given row changes value only when it crosses
\((D/4-c(u_i))\bmod(D/2)\). Each consecutive column difference
therefore has its own set of rows disjoint from every other difference.
Each interval of P thresholds accounts for at most \(2P\) distinct
phases. The unobserved last gap, including threshold zero, also
accounts for at most \(2P\) phases. The nonzero differences give
independent vectors over every field, at least the number of distinct
phases divided by \(2P\) minus one. This gives the two exact bounds.

## An approximation bound using every slope

Here \(s=83048208,\ b=83048210\). Consider the signs \(2A-1\)
first with all D columns permitted. The sign function of one phase is
a square wave h of period D with \(h(x+D/2)=-h(x)\).
Use Fourier coefficients divided by D. They vanish at even indices,
and at odd index k have absolute value
\(2/(D|\sin(\pi k/D)|)\le1/\min(k,D-k)\) by a geometric sum.
Thus their absolute sum satisfies
\(T\le2(1+\log D)<2^{27}\).

In the normalized Fourier coefficient matrix of the rows, each
absolute row sum is T by (1). Each odd column has absolute sum WT
because every odd slope occurs W times and permutes the frequencies.
The even columns vanish. The squared operator norm is at most
\(WT^2\) by the row and column norm inequality. Inverting the
normalized Fourier transform multiplies this bound by D. Any
submatrix of the original signs therefore has squared operator
norm at most \(DWT^2\).

The actual rectangle has \(DW/2\) rows and \(n=D/2^{16}\) columns.
An approximation of A of real rank r and RMS error at most \(1/4\)
gives a sign approximation of rank at most \(r+1\) and RMS error
at most \(1/2\). The best approximation must retain at least
three quarters of the squared Frobenius norm. Thus
\(r+1\ge3n/(8T^2)\). With the restriction modulo 15, split rows
and columns by their residues modulo 15. The supported rectangles
are disjoint and at least one has RMS error at most \(1/4\).
It contains at least a sixteenth of each dimension, since the
odd row indices cycle through all 15 residues. This divides the
rank bound by at most 256 and gives the second approximation bound.

## Controls

On reduced grids the replay checked 43,648 entries of (1) against
individual square-root lifts. With 4, 8, 16, 32 and 64 columns,
the real sign ranks needed for RMS error \(1/2\) were 3, 6, 11, 21
and 42. The check of (2) counted all 347,200 differences in four
reduced cases, including their exact multiplicities. A separate
calculation verified 490 column changes giving independent pivots
on six reduced tables, half with the coprimality restriction.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskrootrank.py
~~~
