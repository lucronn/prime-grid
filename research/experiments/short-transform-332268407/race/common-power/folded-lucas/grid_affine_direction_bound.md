# Can we inspect only the promising directions?

A 100,000,001-digit composite passed the small-prime screen and gave two
identical partial flags at the same index. Their sum canceled. This is a
constructed control for the [79-bit locator](grid_affine_parity.md).
The [control program](grid_affine_sign_plant.py) checked the arithmetic
on the full-size integers in 31.82 single-thread CPU seconds.

A separate counting argument below concerns random accepted starts.
Even with all the shared residues and 400,000 extra bits describing the
start, choosing up to \(2^{80}\) large-modulus directions hits **any**
contributing point with probability below \(2^{-21411}\) per row. This
includes directions allowing both signs locally. A search using the
entire start or summing many directions symbolically falls outside the
bound. [Exponent checks and small examples](grid_affine_direction_bound.py)

## Setup

Use the [projected search parameters](grid_affine_signs.md#the-progression).
Set \(N=332192810,\ X=2^N,\ W=9699690\). The certified product q has
216,697 distinct 512-bit prime factors. Q contains its first 4,159 factors
and \(C=q/Q\). P is the product of primes in \((19,75800000]\). Write
\[
 R=QP,\quad B=QP^2,\quad S=4Wq,\quad SB=4WCR^2,\quad K=\lceil X/S\rceil.
\]
The row contains \(n_i=1+S/2+S(A+iB)\), \(0\le i<M\le 2^{26}\), for A
in \([K,2K)\) with \(\gcd(n_0,P)=1\). A point is a positive integer
pair \(v=(x,y)\) of squared norm \(n_i\). The locator counts only
primitive pairs with odd x and even y.

## A composite with two isolated signals

Use the saved q. Let \(D_0\) contain Q and all primes in P congruent
to 1 modulo 4 through 73,822,000. Let \(D_1\) contain all primes in P
congruent to 3 modulo 4, plus the primes congruent to 1 modulo 4 in
\((73822000,74775000]\). Put \(D=D_0D_1\). The program reproduced the
primorial, the saved seed digests, and the following bit lengths.

| Integer | Bits |
|---|---:|
| \(D_0\) | 55,365,973 |
| \(D_1\) | 55,367,117 |
| \(D\) | 110,733,089 |
| \(D\min(D_0,D_1)\) | 166,099,061 |
| \(4\ell\sqrt X\) | 166,096,434 |

Choose \(c=8720,\ \ell=1+c^2=76038401\), a prime beyond the screen.
Take \(Y=Wq(D_0/Q)t\) with t odd, coprime to \(D_1\), and
\(17\sqrt X<16Y<18\sqrt X\). Solve \(Y=c\bmod\ell\) and check that
\(n=1+Y^2\) passes the screen with \(\ell^2\nmid n\). The first lift
worked. The remainder modulo \(\ell^2\) was 4,722,494,995,809,111.
Place n deliberately at index 2,310 by setting
\[
 A=\big(Wq((D_0/Q)t)^2-2\big)/4-2310B .
\]
The replay checked \(X\le SA<2X,\ \gcd(n_0,P)=1\), and the upper end
of the row. Its start had 221,339,900 bits, its stride 331,673,462.

Put \(a=1-c^2,\ b=2c,\ T=\left(\begin{smallmatrix}a&b\\b&-a\end{smallmatrix}\right)\).
The two points are \(v=(1,Y)\) and \(w=Tv/\ell\). Both are positive
integer points of the required parities, and \(T^tT=\ell^2 I\).
The first coordinate of \(T^tw\) is \(\ell\), so a common prime divisor
of the coordinates of w could only be \(\ell\). Its square does not
divide n. At 29 the second coordinates are 0 and 21, respectively.
Thus the points are distinct even allowing a sign change at every prime.

Each part of the calculation fixes the **signed** point modulo D,
allowing every completion at the 28,318 primes of \(R/D\). The number
of residue points in each such part is \(\prod_{p\mid R/D}(p-1)\), with
740,967 bits. Quotienting by signs at the free primes gives a count
with 712,649 bits. Signs at the fixed primes stay fixed.

To verify isolation, consider a point \(v+Dh\) anywhere on the row.
The norms agree modulo \(D^2\), so \(v\cdot h=0\bmod D\) since D is
odd. Also \(\|h\|\le 2\sqrt{3X}/D\). As \(D_0\mid Y\), the first
coordinate of h is divisible by \(D_0\) and must vanish. Coprimality
of Y to \(D_1\) then forces the other coordinate to vanish. Starting
from \(w+Dh\) gives \(v\cdot T^th=0\bmod D\). The same proof applies
to \(T^th\) since its length is at most \(2\ell\sqrt{3X}/D\), smaller
than either divisor in the table. This proves isolation without
enumerating the completions.

The program recovered the index independently from each norm by
division by the stride. Both singletons gave
\((1,2310,10521454,32464911)\), which decodes to 2,310. Adding the
words in characteristic two gives zero. The complete parity bit there
is also zero since \(\ell\) divides n exactly once and \(n>\ell\),
so n cannot be a prime power. Other positions can still contribute to
the complete compressed word. This example tests the inference from
a partial flag. It supplies no estimate of false-positive frequency.

## Direction collisions for a uniform accepted start

Fix any eligible q. For uniform A conditioned on acceptance, consider
**all** positive points of squared norm in \((X,3X)\) equal to \(n_0\)
modulo \(SB\), even outside the M positions. Except on a set of
probability below \(2^{-900000}\), every two distinct such points obey
\[
             \gcd(R,\det(v,v'))<2^{100000000}.
\]
Consequently a specified projective direction at all primes of any
divisor of R at least this large contains at most one point. Here a
direction identifies two nonzero vectors over the local prime field
if one is a scalar multiple of the other. This allows every remaining
prime of R to vary freely.

### Counting both points together

Write \(H=\sqrt{3X}\). Order the points so the squared norms differ by
\(SBd\), with \(0\le d<2^{642379}\). At each prime dividing
\(D=\gcd(R,\det(v,v'))\), the norms are equal units. The scalar relating
the points must be \(+1\) or \(-1\). Partition \(D=UV\) by the sign,
and negate the second vector if needed so \(U\ge V\). Both vectors
\(a=(v-v')/U,\ b=(v+v')/V\) are nonzero integer vectors. We have
\[
 a\cdot b=m=4WCR(R/D)d,\quad
 \|a\|_\infty\le L=2H/U,\quad \|b\|_\infty\le Z=2H/V .
\]
There are at most \(3^{4442649}<2^{7041433}\) assignments of primes
to U, V and the unused part. Since \(U\le R,\ V\le\sqrt R\),
\(L>2^{54620501},\ Z>2^{110358453}\). For a violating pair,
\(LZ=12X/D<2^{232192814}\). Swap coordinates and negate both vectors
as needed to write \(a=g(\alpha,h)\) with \(g,h\ge1\),
\(|\alpha|\le h,\ (\alpha,h)=1\). A factor 32 covers all order and
orientation choices. Given U,V,a,b the original points follow by
addition and subtraction.

### Distinct norms

Here \(g\mid m,\ h\le L/g\). Write \(\tau\) for the divisor count.
By submultiplicativity,
\(\tau(m)\le 2^{10+212538+2\cdot4442649+642379}<2^{9800000}\).
For fixed g,h the equation \(\alpha b_1=m/g\bmod h\) leaves at most
\(9Z\) possibilities, since each eligible \(\alpha\) fixes one
residue of \(b_1\) and \(b_2\) is forced.

* There are at most \(\tau(m)2^{20000512}\) choices with \(h<2^{20000512}\).
* If \((gh,m)>2^{48000000}\), take \(e=(gh,m)\mid m\).
  Then \(e\mid gh\le L\). For each g and e there are at most
  \(L/e\) choices of h. This costs at most
  \(\tau(m)^2L2^{-48000000}\) choices.

Each count is below \(L2^{-24000000}\). Otherwise, choose a product
\(T\mid C\) of primes coprime to gh until
\(2^{20000000}\le T<2^{20000512}\). This works since \(C>2^{108606918}\)
and \((C,gh)\le(gh,m)\). T has fewer than 40,000 prime divisors.
Modulo T the dot product vanishes, \(b_2=-\alpha b_1/h\), and
\(\|v\|^2=1\). Thus
\[
 (\alpha^2+h^2)(U^2g^2+V^2b_1^2/h^2)=4\bmod T.
\]
For each \(\alpha\) the second coordinate variable \(b_1\) has at most
two residues per prime. There are at most \(T2^{40000}\) residue pairs.

Put \(g_0=(m/g,h),\ r=h/g_0,\ b_1=g_0 b'\). Then
\(\alpha b'=m/(gg_0)\bmod r\), a unit on the right. For fixed residues
modulo T the ranges of \(\alpha,b'\) are progressions of step T and
lengths at most \(3h/T,3Z/(g_0T)\), since \(g_0\le2^{48000000}\).
If either length reaches r, each residue in that progression occurs
at most twice its average, giving at most \(18Z/T^2\) solutions.

For two shorter progressions, finite Fourier inversion modulo r gives
a zero term at most \(9Z/T^2\) and an error at most
\[
 16\tau(r)^2\sqrt r(1+\log r)^2 .
\]
Indeed multiply the two index progressions by the inverse of the
unit step, incorporating their offsets in the phases. The complete
Kloosterman sum at frequencies j,k is bounded by
\(\tau(r)\sqrt{r(j,k,r)}\) by Weil–Estermann. Majorize the square
root of the gcd by the sum of \(\sqrt e\) over common divisors.
Each normalized interval coefficient at nonzero frequency j is at
most \(1/(2|j|)\) with the least absolute representative. The sum on
nonzero multiples of e is at most \((1+\log r)/e\). Using this for
one or both nonzero frequencies gives the stated bound.
[Details and reference](proth_diffusion_fareyouter.md)

For primes at least \(65536\), \(a+1\le p^{a/16}\). Smaller primes
cost at most an extra factor 32 each. Hence
\(\tau(r)\le 2^{327680}r^{1/16}\). As \(r\le L\le Z\), the error
is below \(2^{655420}Z^{5/8}<Z/T^2\).
Summing the rectangle counts over the residue pairs and using
\(\sum_{g\mid m}1/g\le 1+\log m<2^{28}\) gives the required saving.

### Equal norms

Now \(b=j(h,-\alpha)\), with \(1\le |j|\le Z/h\). Take any T in
the same range dividing C. The norm condition is
\[
 (\alpha^2+h^2)(U^2g^2+V^2j^2)=4\bmod T.
\]
If \(h\ge T\) fix g,j and count \(\alpha\). Otherwise \(Z/h\ge T\),
so fix \(g,\alpha\) and count j. In both cases there are at most
\(2^{40000}\) residues of the counted variable. For each h this
costs at most \(9LZ\,2^{40000}/(hT)\), using \(g\le L/h\).
The harmonic sum is again below \(2^{28}\).

### Probability and what a selector can use

Including orientations and exceptional cases, either count is below
\(2^{-19959950}LZ\) per partition and d. Each pair fixes one residue
\(A\bmod B\). Exactly \(B\varphi(P)/P\) residues pass the screen,
because \(P\mid B\) and S is a unit modulo P. Each residue occurs
either \(\lfloor K/B\rfloor\) or \(\lceil K/B\rceil\) times in
the start interval. Hence an accepted residue has probability below
\(16/B\) using \(P/\varphi(P)<6\). The base-two exponent after
summing is bounded by
\[
 7041433+642379+232192814-19959950+4-220818241=-901561.
\]

Condition on a good residue. All its starts are equiprobable, and
there are at least \(2^{421518}\) of them. Each point lies in at most
M of these rows. A selector using q, the residue, private randomness
independent of A and at most b additional bits about A can inspect at
most G directions per transcript. For adaptive queries, fix the
randomness and follow the path of misses until the first hit. A
union over the at most \(2^b\) transcripts bounds the chance of any
hit by
\[
       2^{-900000}+G\,2^{b-421492}.
\]
A miss here conveys only absence of a point. More informative replies
must count toward b. The bound concerns choosing individual directions
and does not assess a collective operation on a larger set.

## Replay

Two small grids set \(W=2\) and used \((Q,P,C)=(3,5,7),(3,35,11)\).
They gave 1,178 and 5,696 points. The replay checked the sign and dot
product identities for all 18,181 unordered pairs sharing a residue,
including 3,792 equal-norm pairs. Of the unequal-norm pairs, 11,541
also allowed division by gh modulo C. These controls check the
identities. The large-parameter inequalities use the separate ledger.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_direction_bound.py
~~~

Run the same command with grid_affine_sign_plant.py for the constructed
example. It uses the previously certified seed files.
