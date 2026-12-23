# Finding and checking primes with the same circle

On all **4,473,652** positions of the form \(17+120t\) in
[Prime Grid](<../../../../../../Explore Prime Grid.html>),
one weighted sum classified **880,844 primes** correctly. The other
3,592,808 positions were composite. The same sum modulo two provides
a search signal. A test on [33,554,432 more positions](grid_circle_farey.md)
also agreed with a separate sieve.

For random progressions at the target size, **108 bits** from one
weighted polynomial coefficient and one exact integer coefficient
suffice for a probability above **54.358317%** of selecting and
verifying a 100,000,001-digit prime. This is a bound on the information
needed if the coefficients can be computed. The cost of obtaining them
is still prohibitive. [Replay](grid_circle_tracks.py)

The [cyclic grid](grid_circle_cyclic.md) reduces the search output
to 31 bits in two adaptive reads. A fixed full-size test evaluated
1,024 terms of the mark expansion across 81,264,640 positions.

## One positive sum

For \(n=17+120t\), let \(S(n)\) sum the odd x over all positive pairs
\(x^2+y^2=n\) with x odd. The exact test is
\[
 n\ \text{prime}\quad\Longleftrightarrow\quad
 S>0,\quad S\ \text{odd},\quad n-S^2\ \text{a positive square},
 \quad\gcd(S,n)=1 .
\]
Indeed, the square test exhibits a point with first coordinate S. Its
contribution uses the entire positive sum, so this point is unique.
The gcd makes it primitive. Any prime divisor congruent to 3 modulo 4
would divide both coordinates. All divisors therefore split in the
Gaussian integers, where the number of positive odd-first points is
\(\prod_{p^e\parallel n}(e+1)/2\), with the division applied once to
the product. A value of one requires a single prime to exponent one.
Conversely every prime here gives one primitive point. The count uses
\(n\equiv1\bmod4\) and the fact that \(n\equiv2\bmod3\) excludes a
square, so neither coordinate vanishes.

The [single-row derivation](grid_circle_single.md) forces
\(x^2\equiv1,\ y^2\equiv16\bmod120\). Thus, over the integers,
\[
 S(n)=[z^t]\left(\sum_{x>0,\ x^2\equiv1\ (120)}
        xz^{(x^2-1)/120}\right)
        \left(\sum_{y>0,\ y^2\equiv16\ (120)}
        z^{(y^2-16)/120}\right).
\]
All weights are positive. Saturating at \(1+\lfloor\sqrt n\rfloor\)
is enough for the final decision. The scalar then fits in about 20 MiB
at prize size. The number of summands remains enormous. Modulo two
every x weight becomes one. Call the binary product G and a position
with odd S a mark. Every prime is marked. A composite mark can only be
a prime times a square.

On the viewer there were **947,660 marks**, including 66,816 composite
marks. Of 927,619 singleton counts, **46,775** were imprimitive.
For example 2,057 has \(S=11\), with \(2057-121=44^2\) and gcd 11.
The three points for 14,297 have \(S=189\), already too large.
The replay checked every flag against the actual HTML sieve and
10,000 random flags with FLINT. The first 98,304 parities matched a
separate binary multiplication. On one run the weighted calculation
took 0.286 seconds and the viewer sieve including Node startup took
0.099 seconds.

## The seven progressions

Use \(X=2^{332192803}, L=2^{24}\). Draw seven starts \(A_r\) uniformly
in \([X,2X)\), \(1\le r\le7\), and one common stride B uniformly in
\([1,X/L]\), independently on the integers. Positions are
\[
       n_{ri}=17+120(A_r+iB),\qquad 0\le i<L.
\]
These are 117,440,512 positions, allowing repeated values. This
sample is independent of the saved Proth sieve and of the seven
illustrative primes on the [quadratic path](grid_quadratic_paths.md).

Label each position by the nonzero field element \(\lambda(rL+i)\)
whose coordinates in a polynomial basis for \(\mathbb F_{2^{27}}\)
are the 27 bits of the integer. Read
\[
 S_j=\sum_{\text{marked positions}}\lambda(rL+i)^j,\qquad j=1,3,5,7.
\]
The four words can be collected as components of one coefficient.
Use commuting variables \(e_0,e_1,e_2\) with each \(e_j^2=0\), and set
\[
 \Psi(u)=\prod_{j=0}^2(1+e_j\lambda(u)^{2^j}).
\]
Then \(\Psi(u)\Psi(v)=\Psi(u\mathbin{\mathrm{XOR}}v)\). Set
\(T=\max_r A_r+(L-1)B\) and read
\[
 [z^T]G(z)\left(\sum_{r=1}^7 z^{T-A_r-(L-1)B}\Psi((r+1)L-1)\right)
 \prod_{j=0}^{23}\big(1+z^{B2^j}\Psi(2^j)\big).
\]
A term from i uses shift \(B(L-1-i)\). XOR with the row label
complements those 24 bits, giving \(rL+i\). The monomial with mask j
therefore has coefficient \(S_j\). This uses 108 output bits against
the [previous 28 adaptive bits](grid_circle_single.md). All four words
are available together. The algebra can require extra intermediate work.

## Decoding up to four marks

Recover \(S_{2j}=S_j^2\) through index eight. If the marked labels are
\(x_1,\ldots,x_k\), with \(1\le k\le4\), then
\(H_{ij}=S_{1+i+j}\) for \(0\le i,j<4\) factors as
\(V\operatorname{diag}(x_\ell)V^\mathsf{T}\) with \(V_{i\ell}=x_\ell^i\).
Its leading k-square block is invertible by the Vandermonde determinant,
and its rank is k. Solve
\[
 \sum_{j=0}^{k-1}S_{1+i+j}c_j=S_{1+i+k},\quad 0\le i<k .
\]
The monic polynomial \(z^k+\sum_{j<k}c_jz^j\) has exactly those k roots.
Require distinct in-range labels and recompute the four words. Take
the smallest decoded label and evaluate the integer test at its number.
On a failed decoding or a failed test, return no prime.

The final test matters even after recomputing the four words. The 12
labels \(L+4,\ldots,L+15\) imitate \(L,\ldots,L+3\). On this four-bit
face each exponent uses at most three Frobenius factors, so the sum
over the full face vanishes. The replay reproduces the collision and
also checks 640 synthetic sets of zero through four marks at full
position width. It uses synthetic data only for the decoder at this width.

## Probability of a genuine prime

Use the [single-progression estimates](grid_circle_single.md) with
\(a=1.62860429\cdot10^{-8}, b=1.62860529\cdot10^{-8}\) and
\(f=8.592164\cdot10^{-10}\). Let P count prime positions, including
any repeated numbers. For each row the expected count is at least La,
and its expected ordered prime pair count is at most \(1.24(Lb)^2\).
Conditional on B the starts of different rows are independent, each
with prime probability at most b at a fixed position. Thus
\[
 E[P]\ge7La,\qquad E[P(P-1)]\le7(1.24+6)(Lb)^2.
\]
On integer counts \(\mathbf1_{1\le P\le4}\ge P(5-P)/6\). Subtracting
the union bound for composite marks gives
\[
 \Pr(1\le P\le4,\ \text{no composite marks})
 \ge (28La-7(1.24+6)(Lb)^2)/6-7Lf >0.54358317 .
\]
Every such draw yields a verified prime given the exact coefficients.
The bound needs no independence between primes within a row.

## Smaller controls

For each width, 256 seven-row draws used \(X=2^{20}\).
The first draw at each width deliberately repeated a start.
Every factored calculation agreed with a direct sum. All 273 sets
within capacity decoded exactly. Primes are more common at the
smaller sizes, so the wider controls often exceeded capacity.

| Positions per row | Within capacity | Over capacity | Primes verified | Composite returns rejected |
|---:|---:|---:|---:|---:|
| 2 | 217 | 39 | 202 | 10 |
| 4 | 56 | 200 | 52 | 2 |
| 8 | 0 | 256 | 0 | 0 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_tracks.py
~~~
