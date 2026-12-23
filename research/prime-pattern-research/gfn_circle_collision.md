# Matching ordinary circle parities while the prime label changes

## Protocol before the matched-height search · December 21, 2026

A prime-researcher found a defect in replacing primitive parity
by an arbitrary function of ordinary coordinate parity counts.
At \(N=B^4+1\), B equal to 16 gives a prime. At
\(B=78591704553669893541626904592\) the norm is \(q^2T\)
with \(q=96658589017\) and T prime. All three positive
even-odd solutions have residue (256,1) modulo \(3\cdot2^{16}\)
and the middle solution has gcd q. Both ordinary parity
histograms equal that of the prime. The two inputs are easy
to distinguish by magnitude.

Try to remove this difference. Keep fourth powers and the
same exact small-factor screen through 32. Set
\(M=\operatorname{lcm}(2^{16},1,2,\ldots,32)\).
Require the bases congruent to 16 modulo M and all three
bit lengths for B, \(X=B^2\) and \(N=X^2+1\) to agree.
Require at least 128 identical leading bits in each of the
three values as well. The entire positive even-odd coordinate
histogram must agree modulo two at modulus M, before and after
removal of the endpoint. Test the gcd filter on the same points.
Record any failure. No interpretation as a frequency or
a holdout estimate.

Use \(b=-M/2\), \(a=3|b|+1+2j\), \(0\le j<4096\),
stopping at the first prime \(q=a^2+b^2\). Put
\(R=a^2-b^2,\ S=2ab\) and lift the smaller of the two
square roots of \(R/S\bmod q\) to a square root modulo
\(q^2\). Combine with \(16\bmod M\) by CRT. Try the first
2,048 nonnegative representatives spaced by \(Mq^2\) until
the residual T passes a GMP prime screen. From this B try
\(B'=B+kM,\ 1\le k\le2048\), stopping at the first GMP
prime screen success for \({B'}^4+1\). Require FLINT proofs
for q, T and the control prime before claiming a collision.
Use one low-priority M4 thread and pause the proof attempt
if the local experiment ceases to be cheap. Check the
prime-researcher's preliminary fourth- and eighth-power
cases in the same run. If the main comparison passes,
preserve the ordinary and primitive histograms as controls
for future proposals.

## Follow-up after the first match

The first matched input passed at 1,195 bits. The independent
reviewer identified a simple distinguishing feature. Of its two
extra points one has first coordinate smaller than the second.
An angular split at 45 degrees separates them. Test whether the
collision can persist even when tagging points by the leading
nine bits of **each** coordinate, padded to the width of X.
This also retains the octant for the planned examples.
Use the same M and limits, changing only the first a to
\(2^{12}|b|+1\) to make the two extra angles small. Require
all three points and the matched prime endpoint to share
one pair of leading-bit tags as well as the residue. Require
the same input prefix lengths as in the original protocol.
Check whether the gcd of the coordinate differences of the
two extra points equals M, which would give a sharp boundary
for the residue collision after deleting the endpoints.

For a separate control, the prime-researcher found collisions
after imposing coprimality on the entire square and folding
the norm modulo 32. Independently recompute all sixteen
even-odd abscissa/ordinate residue choices per coordinate
for each scaled remainder and compare the supports for
B equal to 1072, 1360, 1552 and 2288. Check the formula on
small full boxes by literal gcd through even B equal to 20.
Record the cost at physical X for the literal calculation.

## Results on the exact circle

Write \(\pi=a+bi\), \(q=\pi\bar\pi\), \(\pi^2=R+Si\).
The lift ensures \(X=B^2\equiv R/S\bmod q^2\), since
\(R^2+S^2=q^2\). Thus
\[
 \rho=u+wi=(X+i)/\pi^2,\quad
 u=(RX+S)/q^2,\quad w=(R-SX)/q^2
\]
is integral of norm T. The three points, viewed as complex
numbers, are \(\pi^2\rho,q\rho,\bar\pi^2\rho\).
For every tested case these already have positive coordinates
with even first coordinate and odd second coordinate. Their
gcds are \(1,q,1\). The two-square formula gives exactly three
possible positive even-odd points at these norms because
\(\tau(q^2T)=6\). At the matched prime there is just one.
Modulo M we have \(R=q,\ S=0\), so all tested points have
residue \((256,1)\). The actual modulus is 295738476326092800.

| Quantity | First experiment | Narrow angle |
| --- | ---: | ---: |
| Split, residual, control offsets | 26, 52, 167 | 68, 242, 291 |
| a | 443607714489139253 | 605672399515838054537 |
| T bits | 960 | 1,093 |
| B, X, N bits | 299, 598, 1,195 | 343, 685, 1,369 |
| Shared leading bits of B, X, N | 233, 230, 229 | 275, 275, 274 |
| Leading pairs at the two extra points | (216,162), (75,259) | (296,0), (296,0) |
| Leading pair at both endpoints | (270,0) | (296,0) |

The [replay](gfn_circle_collision.py) prints the full bases and q.
FLINT proved primality of each q, T and control. For the first
case an independent Gaussian Euclidean gcd calculation recovered
both split factors and enumerated the three associates. OpenSSL
also accepted all three primes in a separate probable-prime check.

For each of the two matched experiments the ordinary parity
histograms agree **exactly for the moduli dividing M**. To see the
converse after deleting the known endpoints, the gcd of the two
coordinate differences of the extra points is M. To include the
endpoints, pair the prime point with one of the three composite
points, then pair the remaining two. The gcd of all four coordinate
differences for each of the three possible pairings is M, checked
as an integer. These pairings exhaust the parity cancellations.
Even adding the nine-bit coordinate tags and the octant retains
the second collision. This rules out any decoder using only those
ordinary parity bins and the matched input features on this panel.
The exact gcd condition still separates the labels.

The two preliminary controls use \(B^8+1\) at 121339702661776
versus 208 with \(M=192,\ a=289\), and \(B^4+1\) at the
first pair in the protocol with \(M=196608,\ a=294949\).
Their residues are (64,1) and (256,1) respectively. Both
were checked by the same norm identities and prime tests.

## What happens when imposing the gcd before folding

As a separate scalar test take every even \(1\le a\le X\) and
odd \(1\le b\le X\) with gcd one. XOR into the bin of
\(a^2+b^2\bmod32\) for each pair. Möbius inversion modulo
two sums the unrestricted boxes of size \(\lfloor X/d\rfloor\)
for odd squarefree \(d\le X/2\), with norms multiplied by
\(d^2\). In either coordinate a complete block of 32 cancels
in pairs 16 apart. Only the remainder modulo 32 matters.
The literal squarefree pass still visits \(X/4\) odd
positions, at least \(2^{166096401}\) for a shift-four X.

| Prime base | Composite base | Entire support of the folded parity histogram |
| ---: | ---: | --- |
| 1072 | 1360 | 5, 9, 29 |
| 1552 | 2288 | 1, 5, 9, 13, 17, 29 |

These fourth powers plus one have B equal to 16 modulo 32
and all pass the 32 screen. Deleting the endpoint toggles
bin one in both members of a pair. The prime-researcher
first used a 128-period pilot, then a 64-period search on
48 survivors, folding at smaller periods. The independent
array calculation reproduced the two modulus-32 pairs and
matched direct primitive enumeration for all ten even bases
through 20. This is a collision for the combined norm bins
modulo 32. Other observations, tighter angular ranges and
larger moduli may separate these cases. No target prevalence
inference follows from engineered controls.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_circle_collision.py
~~~

On one M4 thread the initial matched run used 2.58 CPU /
2.61 wall seconds. The combined replay took 6.39 CPU /
6.47 wall seconds, peak 90,898,432 bytes. API check .06
CPU / .08 wall. Preliminary agent searches and folded
controls took 1.01 CPU seconds, at most 93,224,960 bytes.
Independent review took .13 CPU / .18 wall seconds.
No accelerator or cloud use. These checks leave the
[replicated price](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
intact. Next try a valuation of the displacement from the
known endpoint to separate points with identical residues.
