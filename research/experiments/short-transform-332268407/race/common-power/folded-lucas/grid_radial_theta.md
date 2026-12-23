# A single binary coefficient rule for all 62 rows

A 1,302-byte addition to the [saved walk](grid_radial_walk.md) defines
a second grid of **57,074,844 different integers**, all 5 modulo 8.
It preserves every prime-divisibility flag through 262,144, reusing
all 47,099,140 eliminations. The two grids share the **positions**
of the 9,975,704 survivors. Primality needs to be determined separately
for the revised numbers.

The [grouped construction](grid_radial_chi8.md) uses the same draws
to define a third grid. Its screen through 1,048,576 applies to the
original walk and the grouped labels. The counts here refer to the
binary grid through 262,144.

Over a new draw of the entire construction the lower bound for the
presence of a prime is **54.739524%**. The earlier bound was
50.26807781%. These are lower bounds for different sampling rules.
The first **55 rows** already give a lower bound of **50.50178%**.
The probability for the specific saved numbers is unknown.

Four random parity checks followed by at most 26 binary decisions
give a certified hit with probability above **51.3182%** in the fresh
62-row experiment, conditional on being able to compute the requested
parities exactly. On the saved list at most 24 binary decisions suffice
after an odd result.

The [compiled calculation](grid_radial_theta_batch.md) beat an ordinary
segmented sieve by 1.41× in one dense million-entry control. Every pair
of the revised prize-size indices is at least \(2^{332192768}\) apart.
The same interval technique cannot deliver a practical speedup here.
Computing the sparse parities is the outstanding cost.

[Generation and verification](grid_radial_theta.py) · [Saved draw](grid_radial_theta.draw) ·
[All-position check](grid_radial_theta.cpp) · [Probability arithmetic](grid_radial_theta_bounds.py) ·
[Selection and proofs](grid_radial_theta_select.py) · [Gap certificate](grid_radial_theta_spacing.py)

## Changing the labels while retaining the screen

Use \(N=332192810,\ X=2^N,\ H=2^{N+44},\ x=262144\). Let q be the
[product of 216,697 certified primes](grid_radial_seed.md), each
512 bits. Write \(W=\operatorname{lcm}(1,\ldots,70)\), with odd part
\(W_o=W/64\), and \(P=\prod_{3\le p\le x}p\) over primes.
There are 920,562 scales \(a\mid W,\ 1\le a\le2^{35}\).

For each row take the original k and two independent additional draws
conditional on q. Choose U uniformly modulo \(4W\) subject to
\(U=2\bmod4\) and \(\gcd(1+2qU,W_o)=1\). Choose z uniformly among
unsigned 64-bit integers. Make these choices independently for each
row. For a scale a put
\[
 r_a=\gcd(a,P),\quad D_a=P/r_a,\quad
 t_a=[(U-ak)D_a^{-1}]_{4a},\quad
 f_a=ak+D_a t_a+4a^2Pz,\quad n_a=1+2q f_a.
\]
Brackets select the representative starting at zero. Removing every
odd prime of a once from the squarefree P makes the inverse available
even at scales containing high powers.

* \(f_a=U\bmod4a\), so \(n_a=5\bmod8\) and \(n_a=1\bmod q\).
* At each odd \(p\le x\) outside a, the correction vanishes modulo p.
  At \(p\mid a\) the previous residue was 1 and the new one is
  \(1+2qU\ne0\bmod p\). Both numbers are odd. Thus their gcds with
  the screen primorial agree, including on the discarded positions.
* \(P<2^{377192}\) and \(0\le (f_a-ak)/a<2^{377300}\). With
  \(K=\lceil X/(2q)\rceil\) the original k is in \([K,256K)\).
  Since \(K>2^{221243945}\), \(X<n_a<H<q^3\). The revised labels
  have 100,000,001 through 100,000,014 decimal digits. The
  [final order proof](grid_radial_order_tree.md) applies with
  exponent \(2f_a\) for the first power. The original shared row
  exponent \(2kW\) depended on a different divisibility relation.

The saved draw stores 62 pairs in row order. Each uses 13 bytes for
U and eight for z, unsigned big-endian. The replay requires the saved
digests. A fresh row uses the sample function. To recover an individual
number, load q, shared and seeds with load_grid(), then call
label(q, shared, seeds, row, a) with a zero-based row and the scale
itself.

## Why one bit can mark a prime

Over the binary field write \(\Delta(Z)=\sum_{i\ge0}Z^{(2i+1)^2}\).
For \(n=5+8h\) the [two-square identity](grid_radial_theta_batch.md)
gives
\[
 [Z^n]\Delta^5
 = \#\{(i,j)\ge0:T_i+4T_j=h\}\pmod 2,\qquad T_i=i(i+1)/2 .
\]
Every prime in this class gives one. A composite one must have the
form \(p s^2\) with p prime and \(s>1\). Screening at x makes this
exception rare over fresh draws, as quantified below.

A read on any subset is the XOR of these coefficients over its ranks,
including repetitions if they occur. Equivalently it is the constant
term of \(\Delta^5\sum Z^{-n}\) over the subset. To select a rank,
take a uniform subset by including each rank with probability one half.
For any nonempty set of marks the parity is uniform. Repeat independently
until odd or out of attempts. Split that subset by the midpoint of the
rank range. Reading the lower half determines which half is odd.
Continue to one rank. Empty grids give zero for every query.

For a proposed hit use an independent base drawn uniformly below H.
At a prime n the loss from a zero residue or a missing order factor is
at most \(2/n+\sum_{\ell\mid q,\ \ell\ \mathrm{prime}}2/\ell<2^{-492}\).
The order and cubic discriminant checks are deterministic. If a
composite produces an odd coefficient it still cannot pass the proof.

## Fresh-draw probability

### Averaging each scale over one small modulus

The [walk](grid_radial_walk.md) makes each k marginally uniform on
\([K,K+R')\) on drawing the original row residues and walk. Fix q
and condition on \(k\bmod4\). Write \(k=k_0+4j\), \(0\le j<L\),
with the first compatible \(k_0\). Since \(4L\) is within three of
\(R'\) and \(R'>64X/q\), we use \(L>2^{221243949}\).

Fix a and z. Write \(a=2^e b\) with b odd. Projection makes
\(U\bmod4a\) uniform over \(2^e\varphi(b)\) residues. The power of
two contributes \(2^e\) choices and each allowable residue modulo b
has the same number of lifts to the odd wheel. Thus the labels run
over the reduced classes modulo \(8qa\) which are 5 modulo 8 and 1
modulo q, all with the same probability. For a given U the sequence
is
\[
 A+2qD_at_a+8qaj,\qquad A=1+2q(ak_0+4a^2Pz).
\]
Every such class covers its entire portion of the common interval
\([A+8qaD_a,A+8qaL)\), since \(0\le t_a<4a\). Every prime there
in the specified class modulo \(8q\) is coprime to a. The mean prime
probability is therefore at least the prime count in that one class
divided by \(L2^e\varphi(b)\).

Use the [step discrepancy estimate](grid_radial_seed.md#discrepancy-on-the-920562-scales)
at modulus 8, one of the original moduli \(2a\). The same bound
applies to any reduced residue because its character factors have
unit magnitude before the triangle inequality. For all but a step
loss below \(2^{-39}\), the normalized endpoint error is at most
\(2^{-100}\) at each end. The two errors together are at most
\(2H2^{-100}/(254X)<2^{-60}\) relative to the interval length.
The two endpoints minus one are above \(X/2\) and below H, with
sum divided by difference below 1.01. This follows from
\(R'=255K-O(qP_{65536})\) with truncation smaller than
\(qP_{65536}\), and corrections in k units smaller than \(2^{377300}\).
Use the small-modulus theta estimate
\(|\theta(y;8,c)-y/4|<y/(160\log y)\) at both ends.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=4)

Write \(w=(N-1)\log 2,\ v=\log H,\ C(a)=2a/\varphi(2a)\).
Dividing by v converts the prime-log estimate to a count. Since
\(D_a/L<2^{-100000000}\) and \(q/\varphi(q)\ge1\), the expected
number Y of prime positions per row satisfies
\[
 E Y\ge\frac{\sum_a C(a)}v
 (1-2^{-60}-1.01\cdot4/(160w))(1-2^{-100000000})
 >0.01557925017 .
\]
The previous sum used a small-modulus error depending on each a.
Averaging the new residues pays only the modulus-eight error.

### Two scales in one row

Fix k modulo four, U and z. As a function of j each label is affine
with slope \(8qa\). In the [Selberg pair bound](grid_radial_common_density.md#correlation-between-two-scales)
all forbidden-residue counts at primes through x agree with the
original ones since \(j\mapsto k_0+4j\) permutes each odd field.
Primes dividing q forbid nothing. For distinct scales a and b the
determinant after canceling the common slope factor is
\[
 B=b-a+2q(bD_at_a-aD_bt_b)+8qPab(a-b)z.
\]
It is nonzero modulo q because \(0<|b-a|<q\). Its absolute value
is below \(2^J,\ J=2^{27}\) by the size bounds. Above x, charge all
possible collisions at primes dividing \(a-b\) to the original
\(J(a,b)\) factor. Further collisions can only be at primes
\(p\mid B,\ p>x,\ p\nmid q(a-b)\). Their product of \(p/(p-1)\)
is denoted by F.

Expand F over squarefree divisors d of that additional radical,
with weights \(1/\varphi(d)\). Each d specifies one residue of z,
because the determinant slope is invertible there. Its probability
is at most \(1/d+2^{-64}\). For the first term extend the sum to all
squarefree d with prime factors above x. The product is at most
\(\exp(\sum_{m>x}1/(m(m-1)))=\exp(1/x)\). For the second term
use \(d<2^J\) and expand \(d/\varphi(d)=
\sum_{e\mid d}\mu^2(e)/\varphi(e)\), then bound the remaining
harmonic sum by \(1+J\log2\). Thus
\[
 E_z F\le e^{1/x}(1+2^{-64}(1+J\log2))<1.000003815 .
\]
This treats the dependence caused by a shared z.

Use the [original finite pair sum](grid_radial_common_density.md#bounding-all-pairs-without-a-quadratic-scan)
\(V<16900089223688\), \(Z=L^{0.49999}\) and \(q/\varphi(q)<1+2^{-492}\).
Restoring excluded q factors costs at most the square of this ratio.
The summed endpoint error \(920562^2 Z^2(1+\log Z)^2/L\) is below
\(2^{-4300}\). The pair estimate gives
\[
 E[Y(Y-1)]\le
 \frac{2V(1+2^{-492})^2 E_z F}{(\log Z)^2}+2^{-4300}
 <0.005749159,
\]
where the common upper bound on the expectation of F applies to
every pair. Hence \(\Pr(Y>0)\ge E Y-E[Y(Y-1)]/2>0.01270467\).

The original c residues and the added U,z are refreshed independently
in each row. Extending the walk state by these independent coordinates
preserves its nonconstant operator norm bound
\(\lambda<8.109\cdot10^{-10}\). For row hit bound h the
[walk estimate](grid_radial_walk.md#why-these-short-moves-preserve-the-chance-of-a-hit)
bounds the miss probability by
\((1-h)(1-(1-\lambda)h)^{m-1}\) over m rows. The step loss and
duplicate-factor loss are charged once. The revised rule needs no
coprimality assumption on k and q.

### Composite marks

In a fixed progression of length L and stride \(S=8qa\), a surviving
square factor \(s^2\) has all prime factors above x and is coprime
to S. Divisibility by \(s^2\) selects one class of j. For \(s\le2^{80}\)
the quotients form a progression of length at least \(2^{B-160}\),
\(B=221243949\), and stride S in a reduced class.
Brun–Titchmarsh bounds the per-position probability of this s
and a prime quotient by
\[
 \frac{2C(a)(q/\varphi(q))}{(B-160)\log2}(s^{-2}+2^{-B}).
\]
Let \(A=\sum_{p>x}p^{-2}\) over primes. Sieving through \(2^{24}\)
and bounding the remaining odd reciprocals by an integral gives
\(A<3.107769\cdot10^{-7}\). The sum of \(s^{-2}\) for allowed
\(s>1\) is at most \(A/(1-A)\) by expanding over ordered prime
products. For larger s discard the primality condition and sum
\(s^{-2}+1/L\) through \(\sqrt H\). The probability of even one
composite mark across 57,074,844 positions is below
**0.0000009015**. This bound averages over the draw and does not
assign odds to a particular recorded label.

| Rows | Prime present, lower bound | Random reads | Maximum additional reads | Certified success lower bound with exact reads |
|---:|---:|---:|---:|---:|
| 62 | 54.739524% | 4 | 26 | 51.3182% |
| 62 | 54.739524% | 10 | 26 | 54.6859% |
| 55 | 50.50178% | 7 | 26 | 50.1071% |

Each last entry subtracts the composite-mark risk, multiplies by
\(1-2^{-t}\) for t random masks and subtracts the proof-base risk.
A saved 55-row prefix has 8,932,682 survivors. A new draw can have
different counts.

## How far apart are the indices?

The [spacing replay](grid_radial_theta_spacing.py) bounds all
1,891 pairs of rows at once per pair of leading prefixes. It also
covers every pair of scales up to \(2^{35}\) within a row.
In the [shared walk representation](grid_radial_walk.py) write
\(V k_i=A+h_i R'+d_i\) with \(0\le h_i\le V\).
Drop \(m=221339740\) low bits from A and \(R'\) before combining
them and dividing by V. With integer flooring the resulting
prefix \(x_i\) satisfies \(x_i\le k_i/2^m<x_i+4\) since \(d_i<2^m\).

For each sorted pair x,y of prefixes use the Euclidean algorithm
on x and y. It produces consecutive combinations \(ax-by\) and
\(cx-dy\) with nonnegative remainders, unimodular coefficient rows,
\(ac<0\) and \(|a|\le2^{35}<|c|\). The first remainder bounds
\(|s x-t y|\) below for any \(0< s\le2^{35}\) and arbitrary integer t.
Indeed in this basis subtracting two nonzero multiples of the
combinations forces the first coefficient above the allowed magnitude.
Adding them adds the remainders. A multiple of just the second
combination also exceeds the limit.

The least remainder was 42543186962652621460274186572837789515435243.
Within one row the smallest prefix supplies a lower bound. Subtract
\(8\cdot2^{35}+2\) for both floor errors and both label shifts.
Multiplying back by \(2^m\) and by a lower bound for \(2q\) gives
a gap of at least \(2^{332192771}\) in n, or \(2^{332192768}\) in h.
Consequently the window traversal cannot combine two saved addresses
in any practical contiguous window. Extending its iteration count to
all surviving singleton windows gives at least \(2^{166096426}\)
outer iterations. A different method for sparse coefficient sums is
needed.

## Replays and checks

* The compiled loop checked the new class at all 57,074,844 positions.
  An independent reconstruction from the saved walk agreed on all
  9,975,704 low words of h. These words identify the locations where
  the parities are needed. Full arithmetic on rows 1, 32 and 62 checked three
  surviving and three excluded labels. The excluded gcds were 89,
  7,117 and 6,261.
* The [scaled selector](grid_radial_theta_select.py) tested 4,094
  possible mark sets, and eight small grids with 2,255 survivors,
  703 odd coefficients and 666 prime appearances. In 2,048 searches,
  1,805 returned a certified prime, 104 selected a composite rejected
  by the proof and 139 found no odd random subset. Small grids use a
  shorter screen and three-bit jitter, and retry small proof bases.
* SHA-256 of the saved U,z pairs and of the unsigned little-endian
  64-bit words \(h\bmod2^{61}\), in increasing scale then row order

~~~
b64e702a15a0aa641febbe3a4cf84a81fc96fd5490912defc9963e824ec2761f
83e043e8bebdba4ff14080ad9b08d264a6eea64e56d99f513aaf51d188be17ca
~~~

Run the scripts from this directory. The full-size scripts check the
existing saved inputs and use temporary compiled helpers.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_theta.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_theta_bounds.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_theta_select.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_theta_spacing.py
~~~
