# Can a local signed mask find the singleton?

## Protocol · 2026-12-20

Use the [widest step](prime_norm_window_wheel_extension.md)
and the [accepted site law](prime_norm_window_wheel_sitecost.md)
with no prior exclusions. Before locating sites, try keeping
only specified pairs of residues of the two signed coordinates.
Allow arbitrary supports, weights and rank dependence at any
odd modulus \(Q\le2^{1024}\) supported on the existing wheel,
including selection by the start modulo \(Q\). A prime has
one signed site. Test whether the fraction of singleton prime
sites reached can be much larger than the fraction of ordinary
sites touched. Allow full benefit from any cancellation after
acquisition. Count the union of the supports used.

Predict an unconditional upper bound of 12.01 times the
nominal prime rate per unit of selected support. Apply a
Selberg square directly to the *two coordinates*, completing
their norm divisibilities by signed annulus counts on the
identical draw. Lower-bound the sieve denominator by the
harmonic sum of ideals of \(\mathbb Z[\sqrt{-2}]\), grouped
by the radical of their norm. Require numerical margins at
the physical size and a resulting limit on how sparse the
mask can be at .50 discovery odds. Check whether this also
excludes signed masks that individually cancel every pair
of sites on all represented semiprimes.

Test the local density, split and inert contributions,
the exact finite Selberg square, its denominator and the
site and prime counts against independent small integer
enumerations. Include repeated prime powers in the mask,
the opposite character sign, a missing prime power in the
harmonic argument, and a two-site cancellation control.
Reject an identity on any discrepancy. These are structural
tests, without label training, predictive holdouts, target
integers, GPU or cloud. Use one low-priority local thread.

### Broader support before replay

Permit any modulus \(Q\le 2^{1024}\), including dyadic
start bits, powers of three and off-wheel primes. Test
the dyadic cells separately from the odd CRT. Also allow
up to \(2^{256}\) disjoint convex windows per cell, using
their area fraction in the rank annulus. This includes
fine sectors and coordinate boxes. Seek the same 12.01
ceiling with an absolute residual below \(2^{-400}\).

## Result

On the finite widened draw a fixed local filter has at most
**12.002 times the nominal prime rate per expected signed site
touched**, up to \(2^{-400}\) absolute error per rank. This
bound allows perfect decoding after reading the selected sites.
Even free access to one sixty-fourth of the eligible support
on \(2^{24}\) slots gives a discovery ceiling below .44951.
The calculation uses a sieve on the two signed coordinates
and requires no prime-distribution hypothesis.

A second obstruction applies to an exact local identity on
the whole unbounded progression. A signed mask cancelling
every represented product of two distinct split primes is
constant on each unit norm fibre and twice that constant
is zero. Thus an exact universal pair-cancelling rule of
this form cannot select just some orientations of a prime.
The finite and unbounded statements have different scopes.

### The acquired support

Use \(X=T^2,\ T=2^{166096404},\ A=2^{110730963},
D=4A,\ H=332192809\), and \(M\ge2^{221461820}\)
with radical \(W\) the wheel from 5 through 105,250,000.
Write \(B=M/\varphi(M)<12,\ p_*=3B/(H\log2)\).
At fixed rank \(i\) the [wide draw](prime_norm_window_wheel_extension.md)
uses \(u\in[0,M)\) uniform subject to the label being a
wheel unit. The exact sites are
\[
 F=2x^2+x+9z^2-2z=b+A(u+iM),\quad N=72F+17 ,
 \qquad 72b+17=X+1+3D.
\]
Equivalently use the annulus
\(b+iAM\le F<b+(i+1)AM\), with \(F=b\bmod A\).
Each integer pair determines its unique start.
Each prime has exactly one pair by unique factorization
in \(\mathbb Z[\sqrt{-2}]\) and the orientation below.

Before the start is disclosed, fix a finite support policy
for this rank. It may use \(x,z,u\bmod Q\) and real
coordinate windows. Independent coins and other independent
starts may select the policy. Use the union of the supports
of all the signed masks being evaluated. The result covers
successes requiring a prime's site to be in that union.
When using the bound on expected acquisition, charge every
site in that support. A mask selected after seeing the full
start or an implicit signed summation with cheaper access
requires a separate analysis.

Write \(Q=2^h q\le 2^{1024}\), \(q\) odd. The cells are
\[
   (z\bmod2^h,\ u\bmod2^h,\ x\bmod q,\ z\bmod q).
\]
The first coordinate fixes \(x\bmod2^h\) by the odd
difference quotient of \(2x^2+x\), since \(2^h\mid A\).
The last two fix \(u\bmod q\). Conversely for any actual
vertical integer in the cell, its prescribed dyadic start
determines exactly one horizontal residue modulo \(A2^h\).
Combining with the odd part gives horizontal spacing \(AQ\)
and vertical spacing \(Q\).

Discard cells with \(\gcd(N,Q)>1\), since \(N>Q\).
For \(p>3\) write
\[
 \chi_p=(-2/p),\quad c_p=p+(p-1)\chi_p,\quad
 g_p=c_p/p^2,\quad L_m=\prod_{p\mid m,\ p>3}(1-g_p).
\]
The zero norm conic has \(c_p\) points, two lines
meeting at one point when split and only zero when
inert. There are \(Q^2 L_Q\) eligible cells, including
all lifts to repeated prime powers. Neither 2 nor 3
divides the label.

Allow each cell a union of up to \(J=2^{256}\)
disjoint convex windows. In each cell measure their
combined area inside the annulus, divided by the whole
annular area \(\pi AM/\sqrt{18}\). Average this
fraction over the eligible cells to get \(\alpha\).
Whole cells, sign restrictions, sectors split at angular
width \(\pi\), and coordinate boxes are examples.

### Counting one norm divisibility

For squarefree \(d\) prime to \(6Q\), put \(c_d=\prod c_p\)
and \(g(d)=c_d/d^2\). Assume \(Qd<T\).
Let \(C_d\) count selected integral sites with \(d\mid N\),
before imposing the rest of the wheel. Then
\[
 \left|C_d-\alpha L_Q\frac{\pi M}{\sqrt{18}} g(d)\right|
 \le 10JTQ\,\frac{c_d}{d}.
 \tag{1}
\]
Indeed each cell and each of \(c_d\) local pairs has
vertical spacing \(Qd\) and horizontal spacing \(AQd\).
Intersect the convex window with either filled ellipse.
The horizontal length is unimodal with height at most
\(T\), by convexity. Summing it on the vertical
progression costs at most \(2T\) deviation from the
integral divided by \(Qd\), before division by \(AQd\).
Rounding the horizontal count adds at most one per
vertical integer on a span below \(T\). Subtract the
two sublevels and sum over at most \(JQ^2 c_d\)
pieces. The factor \(1/d\) on the right of (1)
matters for a high sieve level.

Let \(S\) count the selected sites on one accepted
rank. Use the [annulus Bonferroni bounds](prime_norm_window_wheel_sitecost.md)
through orders 127 and 128 on the remaining wheel primes.
The area bracket is at most \(5^{128}/128!<2^{-418}\).
The rounding term has fewer than \(2^{2944}\) summands
with \(d<2^{3456}\) and \(c_d/d\le 2^{128}\).
Even with \(JQ\), division by \(\varphi(M)>M/12\)
makes those errors below \(2^{-55000000}\). Thus
\[
 E S=\alpha\,m L_{\rm extra}+\epsilon,\quad
 m=\frac{\pi B}{\sqrt{18}}L_W,\quad
 |\epsilon|<2^{-410}.
\]
Here \(L_{\rm extra}\) is over primes of \(Q\) outside
\(6W\). Fewer than 40 such primes divide \(Q\), giving
\(L_{\rm extra}>1-80/105250000\). The measured wheel
product bounds \(m>.999992\), so \(ES>.99999\alpha-2^{-410}\).

### A prime sieve on the selected coordinates

Use \(Z=2^{27681700}\) in the proof only. On the
squarefree \(d\le Z\) coprime to \(6Q\) define
\[
 h_d=\prod_{p\mid d}\frac{g_p}{1-g_p},\quad
 G=\sum_d h_d,\quad
 \lambda_d=\frac{\mu(d)h_d}{g(d)G}
         \sum_{\substack{m\le Z/d\\(m,d)=1}}h_m
\]
with the same restrictions on \(m\). Then
\(\lambda_1=1,\ |\lambda_d|\le1\) because every such
\(m\) times every divisor of \(d\) occurs in \(G\).
Also
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_l h_l^{-1}\left(\sum_{l\mid d}\lambda_d g(d)\right)^2
 =1/G
\]
by the [Selberg inversion](prime_norm_window_translates.md).
For a prime label the square of \(\sum_{d\mid N}\lambda_d\)
is one, and all other weights are nonnegative. Every
prime label automatically passes the wheel.

Apply (1) to each least common multiple. Since
\(c_{[d,e]}/[d,e]\le \tau(d)\tau(e)\) and
\(\sum_{d\le Z}\tau(d)\le Z(1+\log Z)\), the total
rounding after normalization is at most
\[
 120\,JTQ Z^2(1+\log Z)^2/M<2^{-679}.
\]
Here \(1+\log Z<2^{25}\) and \(QZ^2<T\).

For the denominator use the ideals of
\(\mathcal O=\mathbb Z[\sqrt{-2}]\). At a split prime
the sum of reciprocal norms of ideals with norm
a positive power of \(p\) is \((1-1/p)^{-2}-1\).
At an inert prime it is \(1/(p^2-1)\). Both equal
\(h_p\) exactly. Grouping by the radical of the norm
therefore includes in \(G\) the full reciprocal sum
through norm \(Z\) coprime to \(6Q\). Removing the
forbidden parts from the unrestricted sum costs at
most their complete Euler factors. The reciprocal
multiplier for removing 2 and 3 is
\((1-1/2)(1-1/3)^2=2/9\) since 2 ramifies and 3 splits.

The norm is Euclidean by nearest-integer rounding in
the two coordinates, with error norm at most \(3/4\).
Each ideal has two associate generators. In the
metric \(a^2+2b'^2\), unit cell radius is below one
and area is \(\sqrt2\) after scaling. Thus the
number of nonzero ideals through norm \(v\ge1\) is
at least \(\pi(v-2\sqrt v)/(2\sqrt2)\), by covering
the disk of radius \(\sqrt v-1\) and dropping zero.
Partial summation gives
\[
     G\ge\frac29 L_Q\frac{\pi}{2\sqrt2}(\log Z-4).
\]
This cancels the local factor in (1), even for
filters supported on many split primes.

Let \(P_{\rm reached}\) denote the probability of
a prime whose unique site is selected. Combining the
two estimates gives
\[
 P_{\rm reached}
 \le \alpha\frac{3B}{\log Z-4}+2^{-679}
 <12.001\,p_*\alpha+2^{-678}
 \le12.002\,p_* ES+2^{-400}.
\]
The intermediate ratio \(H\log2/(\log Z-4)\) is
12.0004507763 rounded upward. No distribution of
prime orientations or independence of ranks enters.

### Discovery and acquisition limits

Sum over all planned ranks using
\(p_*\le14288242912/10^{17}\). The support may
differ at each rank. At average \(\alpha\le1/32\)
on the 35 starts with 8,650,752 positions, even the
union of all prime hits has probability below .46356.
At average \(\alpha\le1/64\) on \(2^{24}\) positions
it is below .44951. Reaching .50 using a full
preselected list therefore requires over 291,566
expected selected sites before charging execution or
false positives. This expectation concerns the entire
planned support. It gives no wall-clock lower bound on
a reader that stops early, nor on a direct aggregate.

The exclusions hold even at zero filter-generation,
training, inference, search, proof and replay cost.
For a surviving method the [35-start calendar](prime_norm_window_wheel_extension.md)
charges the base-3 deterministic proof and base-6 replay
at 4,999,094.86 projected T4 seconds plus one CPU second.
After reserve, positions and the 4,700-second setup
sensitivity there are 19,905,350.79 seconds for the
entire remaining acquisition and decoding. This study
has no measured reader or speed improvement.

### Exact cancellation on the unbounded progression

For this separate statement take \((Q,6)=1\), use
only residues modulo \(Q\), and require an identity
for all sufficiently large labels in the progression
\(N=72b+17\bmod18D\), without the finite upper endpoint.
The site coordinates in \(\mathcal O\) are
\[
 \alpha=3(4x+1)+2(9z-1)\sqrt{-2}.
\]
Each sign orbit on a norm \(17\bmod72\) has a unique
representative in these classes. The real part is odd
and divisible by three, hence one sign is 3 modulo 12.
The other coefficient is even, with square 4 modulo 9,
hence one sign is \(-2\bmod18\). Neither can vanish.
A split prime has one orbit, and a product of distinct
split primes has two, by unique factorization.

Take any two invertible residues \(\alpha,\beta\)
of the same norm modulo \(Q\). There is a unit
\(\delta\) with \(\delta/\bar\delta=\rho=\alpha/\beta\)
locally modulo \(Q\). At each prime power take
\(1+\rho\) when invertible, otherwise
\(\sqrt{-2}(1-\rho)\). In the second case \(\rho=-1\)
in the residue field or both split components by its
unit norm, so this choice is invertible. Join by CRT
and set \(\gamma=\alpha/\delta\).

Impose additionally \(\delta=1\bmod18D\) and
\(\gamma=\gamma_0\bmod18D\), where \(\gamma_0\)
is the oriented element at \(z=0\) with
\(2x^2+x=b\bmod A\). Its norm is a unit at 6.
By the prime ideal theorem in ray classes, choose
generators in these two classes of distinct degree-one
prime ideals of different rational norms above the
wheel cutoff. Indeed the classes of the corresponding
principal ideals prescribe a generator up to a unit,
and degree-two ideals have zero prime density. Then
\(\gamma\delta\) and \(\gamma\bar\delta\) for the chosen
generators are already oriented, have residues
\(\alpha,\beta\), and give the two signed sites of the
same allowed semiprime. The start modulo \(Q\) at
any fixed rank is also determined by their common norm.

For additive weights in any abelian group, exact
cancellation now requires \(w(\alpha)+w(\beta)=0\)
for every such pair, including equal local residues.
Consequently \(2w=0\) and all weights on a norm fibre
agree. Over characteristic zero they vanish. Over the
binary field the only choices per fibre are all sites
or none. This proof gives no finite bound for the first
semiprime realizing each pair, which is why the physical
support estimate above uses the direct sieve.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_singleton.py
~~~

The [replay](prime_norm_window_wheel_singleton.py) checked
15,739 cells, 5,227 retained sites, 1,548 prime sites and
2,940 expanded Selberg terms on the same toy populations.
The opposite sign failed at every tested odd sieve prime.
At the inert prime 5 the norm-25 contribution survives
even though the norm-5 count vanishes.

Independently enumerate all 2,008 products of distinct
split primes above 11 up to \(2^{22}\) in the class
\(17\bmod288\). Each has exactly two signed sites.
Connect their residues by an edge at each modulus.
At moduli 5, 7, 11 and 25 there were respectively
4, 6, 10 and 20 connected components, one per unit
norm, each with an odd cycle. Keeping only \(x=0\)
modulo that modulus broke 629, 467, 321 and 145
cancellations. These are exact finite controls with
no fitted features, sample confidence intervals or
extrapolated prime counts. Two low-priority local runs
used .31 CPU and .34 summed wall seconds with peak
RSS 36,175,872 bytes. Independent review of the
finite-scale sieve remains open. A next test is a
nonlocal pairing law using information from one
located site to bypass other sites at that rank.
