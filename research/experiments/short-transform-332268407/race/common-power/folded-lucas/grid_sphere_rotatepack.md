# One modular square root for many rows of the rotated grid

The [base-three family](grid_sphere_bandrotate.md) allows its free
coefficient to vary quadratically with the position j. I chose those
coefficients so that **one modular square root per trial prime** gives
all strike positions in \(2^{102986}\) different rows. Advancing a row
takes at most two modular additions per prime. Each row has 12,266,645
different candidates from the [original screen](grid_sphere_orbitsigns.md).
All retain the trial screen through **57,500,000**, with the same
base-three primality certificate. [Replay](grid_sphere_rotatepack.py)

On a Prime Grid diagonal this cut the time for generating strike
addresses in 16 rows from 15.38 to 3.34 CPU milliseconds. The
**4.60×** measurement covers address generation after projecting the
large coefficients. It excludes candidate lookup and primality testing.
The [single translated band](grid_sphere_bandrotate.md) has the higher
guaranteed initial cutoff of 110,000,000.

## A real pair of pixels and a new exclusion

Start at **57,500,017** at upper pixel **(22452, 14628)**. This is the
first prime above the initial cutoff. Move eight steps up and left
to prime **57,762,161**. Continuing to row zero gives 14,629 pixels
and 1,510 primes. The replay checks the viewer coordinates on both
halves and its small-factor flags against FLINT.
[Viewer](<../../../../../../Explore Prime Grid.html>)

Across 16 rows at prize height this one diagonal struck **1,388**
new candidates. All 1,388 indices j were different, so there is
a surviving row for every original index on this diagonal. The
first hit is on row zero at \(j=-11828431\). An independent
calculation with the expanded coefficient found
\[
       N'\bmod 57500017^2 = 57500017\cdot11604066.
\]
The original candidate passed that prime.

The table uses the same 1,510 primes and the same initial screen
in both runs. The separate calculation uses 16 constant coefficients
spaced by a fixed multiple of the primorial. That changes the
discriminant each time. The shared rows have the form below.

| Address generation | Residue classes emitted | Median of nine runs |
|---|---:|---:|
| Separate constant shifts | 24,254 | 15.383 ms |
| Shared square complement | 23,840 | 3.343 ms |

One low-priority thread took 1.67 CPU seconds to construct the
coefficients and another 0.58 to project them to the diagonal and
prepare both sets of residues. Including the smaller controls the
replay took 3.75 CPU seconds excluding Node. It uses Python's seeded
Random(57500017) and two successive 512-bit draws for the starting
point and step. The controls at \(r=101,171,241\) checked 243,136
sieve pairs by direct divisibility and 2,880 primality decisions by
FLINT, including both extreme row numbers. There were 33 primes.

## Constructing the rows

Use \(r=166096393,\ b=27,\ s=2b+6,\ T=2^r\), and
\(E=2r+2b+1\). The [rotation](grid_sphere_bandrotate.md) gives
\[
    N'_j(C)=2^E+1-2Tj-T^2j^2+2^{r+s}C.
\]
Take \(Y=57500000,\ L=\prod_{p\le Y}p,\ P=L/2\).
The first positive coefficient \(C_0<L\) is odd, with
\(2^{r+s}C_0=-1\bmod3\) and \(-2\bmod L/6\). All positive
\(C=C_0\bmod L\) below \(2^{r-s-1}\) inherit the screen and
the same exact scalar test.

Let \(\ell\) be the bit length of P, measured as 82,945,089. Take
\[
 \begin{aligned}
 e&=(r+s+1)/2=83048227,\quad m=r-e=83048166,\\
 M&=2^m,\qquad u=M-P,\qquad
 v=u^{-1}\bmod 2^sP,\quad 0<v<2^sP,\\
 a&=2^e u,\qquad B_0=Mv,\qquad H=2^{e+s}P,\qquad B_t=B_0+Ht,\\
 C_*&=C_0+L2^{r-s-2-(\ell+1)},\qquad
 W=2^E+1+2^{r+s}C_*+B_0^2 .
 \end{aligned}
\]
The inverse exists since u is odd and coprime to P. The large
component modulo P is just \(2^{-m}\), computed by the same
Newton quotient as the rotation. Solve the remaining s-bit
congruence modulo \(2^s\) separately.

**Use \(N_{j,t}=W-(a j+B_t)^2\)** for
\(-2^g\le t<2^g,\ g=m-s-\ell-b-5=102985\). To see the exact
coefficient let \(v_t=v+2^{2s+1}Pt\), so \(B_t=Mv_t\). Then
\[
 C(j,t)=C_*+2(M^2-u^2)j^2+
       \frac{1-uv_t}{2^{s-1}}j+\frac{v^2-v_t^2}{2^{2s+1}} .
\]
Every change is divisible by \(2P=L\), using \(u=M-P\),
\(u v_t=1\bmod 2^sP\), and the factors of \(v^2-v_t^2\).

For the height, the center satisfies
\(1/8<C_*2^{s-r}<3/8\).
We have \(0<B_0<H\), \(|B_t|/T<2^{-b-5}\), and
\(0<1-a/T=P/M<2^{-s-b-5}\). With \(J<3\cdot 2^{b-1}\),
the absolute change in N divided by \(T^2\) is below
\[
   2^{-b-8} + 2^{b+2-r}+3/32+2^{-2b-10}<1/8.
\]
These bounds follow by expanding the quadratic, linear and constant
changes in that order. Thus \(0<C(j,t)<2^{r-s-1}\).
The low bits of \((N_{j,t}-1)/2^{r+1}\) recover \(-j\bmod2^{s-1}\)
and hence j itself. At fixed j, \(a j+B_t\) has the sign of j
and changes strictly with t. All candidates are distinct.

## The two strike lines

At a trial prime \(p>Y\) reduce W once. A nonsquare gives no
strikes anywhere. Otherwise, if \(p\nmid a\) and \(x^2=W\bmod p\),
the positions on row \(t=t_0+i d\) are
\[
        j=(\pm x-B_{t_0})/a-iHd/a\bmod p .
\]
A zero root contributes only one class. If \(p\mid a\), test
\(B_t=\pm x\bmod p\) and strike the whole row on equality.
In either case p never divides H. The two progressions are
also available in reverse, giving forbidden rows at a specified j.

### How many rows cover the full trial interval?

For any endpoint Z below, the goal is a surviving row for **every**
original j after screening through Z. Take \(k\) rows, set
\(w=\lceil\log_2 Z\rceil\), and choose independent uniform integers
\(t_0,d\) in \([0,2^{wk+32})\). All row numbers fit the allowed
range. Call the step good when \(p\nmid d\) for every \(Y<p\le Z\).
The check is available while computing the increments.

| Trial endpoint Z | Rows k | Bits per draw | Upper bound on failure given a good step |
|---:|---:|---:|---:|
| 759,250,124 | 16 | 512 | 0.01276 |
| 759,250,124 | 32 | 992 | \(1.15\cdot10^{-11}\) |
| \(2^{32}\) | 32 | 1,056 | \(4.11\cdot10^{-5}\) |
| \(2^{35}\) | 64 | 2,272 | \(4.74\cdot10^{-7}\) |
| \(2^{40}\) | 256 | 10,272 | \(1.59\cdot10^{-7}\) |

These are probability bounds for the random progression, using
fixed integers and no model of primality. The full intervals were
bounded analytically. The measured scan was the single diagonal.
Even with shared roots, scanning much farther needs every trial
prime in the interval and the address updates for the chosen rows.

For a fixed j, the quadratic in t has at most two roots modulo p.
With a good step, p can strike at most two of the k rows since
\(k<p\). If every row is struck, assign one rejecting prime to
each. A prime appearing once gives at most \(2p\) allowed pairs
\((t_0,d)\bmod p\). A prime appearing twice gives at most four
pairs, because two different row numbers give an invertible
two-by-two system. This includes primes dividing a.

For the distinct assigned primes the product is below \(2^{wk}\).
The joint probability of any assignment compatible with a good
step is at most \((1+2^{-32})^2\prod_i(2/p_i)\), including repeat
factors. This follows by the Chinese remainder theorem and rounding
each of the two draw intervals. Summing over assignments gives the
following bounds with \(S=\sum_{Y<p\le Z}1/p\).
\[
 \begin{aligned}
 \Pr[\text{bad step}]&\le(1+2^{w-wk-32})S,\\
 \Pr[\text{good step and incomplete coverage}]
 &\le12266645(1+2^{-32})^2(2S)^k .
 \end{aligned}
\]
Use the [Mertens ratio](grid_sphere_bandrotate.md#how-many-positions-retain-the-deeper-screen)
to bound S. At \(Z=759250124,\ k=16\) it is below 0.136011,
so the unconditional chance of a good step and complete coverage
exceeds **85.29%**. Divide the second bound by the lower bound on
good-step probability for the table.

## A limit on this type of reuse

For fixed W and a, require the difference between
\(W-(a j+B_t)^2\) and \(N'_j(C_0)\) to have every polynomial
coefficient in j divisible by \(2^{r+s}L=2^{2e}P\). Allow any
nonzero arithmetic step \(B_{t+1}-B_t=h\). The **minimum absolute
step is H**, attained above.

Indeed \(a^2=T^2\bmod 2^{2e}P\), giving \(v_2(a)\ge e\) and
\(\gcd(a,P)=1\). The linear terms give
\(aB_t=T\bmod 2^{r+s}P\), hence \(v_2(a)+v_2(B_t)=r\),
\(P\mid h\), and \(v_2(h)\ge s+v_2(B_t)\).
The constant terms require \(2^{2e}\mid h(2B_t+h)\).
The second factor has valuation \(1+v_2(B_t)\), giving
\(v_2(h)\ge s+v_2(a)\ge s+e\).

At the prize parameters put \(j_0=J-2>2^b\). The original domain
contains \(\pm j_0,\pm3\). Require the height bound on that whole
domain, so the changes from \(N'_j(0)\) lie in \((0,T^2/2)\).
Comparing the sums at the two opposite pairs yields
\(2|T^2-a^2|(j_0^2-9)<T^2\), so \(|a|>T/2\). For n consecutive
rows compare the change between \(j_0\) and \(-j_0\) on the first
and last rows. This gives \(4|a h|j_0(n-1)<T^2\), hence
\[
       n-1< T/(2^{b+1}H) \le 2^{m-s-b-\ell}.
\]
The construction is within a factor 16 of this row-count bound.
In particular using the 110-million primorial in these same
coefficientwise conditions would preclude a second row.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_rotatepack.py
~~~
