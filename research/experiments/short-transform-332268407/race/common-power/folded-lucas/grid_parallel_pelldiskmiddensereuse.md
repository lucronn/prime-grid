# Reusing the recorded trials on the dense row

The saved results exclude **422,537 more candidates**, 2.7043% of
the 15,624,622 [trial survivors](grid_parallel_pelldiskmiddensecheck.md).
The original first survivor is composite. In fact, for \(p=665765279\),
\[
       1+301\cdot2^{332192812}\equiv12699440p\bmod p^2.
\]
The first of the **15,202,085 unresolved candidates** is now
\(j=24,\ N=1+721\cdot2^{332192812}\). Computing the
[27-byte parity result](grid_parallel_pelldiskmiddense.md)
at this exponent remains open.

[Replay and verification](grid_parallel_pelldiskmiddensereuse.py) ·
[Native projection](grid_parallel_pelldiskmiddensereuse.cpp)

## Translating the saved records

Write \(M=332192807,\ Q=2^{M+5},\ H=2^{27}\) and
\(N_j=1+Q(1+30j)\), \(0\le j<H\). For any archived prime
\(p>T=71582789\), let \(h=-2^{-M}\bmod p\). Then
\[
                     p\mid N_j\iff 960j=h-32\bmod p.
\]
The program adds a multiple of p to the nonnegative residue of
\(h-32\) until it is divisible by 960, using a table indexed by
\(p\bmod960\). Dividing gives the unique root \(j_0<p\). Since
\(2p>H\), only \(j_0,j_0+p\) need checking.

Several nearby exponents supply h directly. For
\(1+(2+3t)2^M\) use \(2+3t\), and for
\(1+(1+3u)2^{M-1}\) use \((1+3u)/2\bmod p\).
The Riesel row \((2^{30}+1+6i)2^{M+1}-1\) gives
\(-2(2^{30}+1+6i)\), while the paired Proth row gives
\(5^{24}(1+6i)2^{-55}\bmod p\). For other archives the projection
uses squaring and modular halving at the archived p.
[Proth bands](proth_eta_band34.md) · [Paired rows](paired_band.md) ·
[Earlier translation](proth_cm58wraplogreuse.md)

The replay restores the original trial mask and the mask with even
valuations at every tested prime. It credits a position to the first
source group that eliminates it. The records column counts distinct
\((j,p)\) within that credit. Several records can hit one position.
The extras are already known composites whose parity could be one.

| Source | Inputs | Records | Trial survivors removed | Extras proved zero |
|---|---:|---:|---:|---:|
| Nearby exponent and paired records | 3,286,666 | 108,274 | 102,440 | 5,361 |
| [Norm hits](grid_record_normscan.md) | 1,533,549 | 144,776 | 136,893 | 7,219 |
| [Proth windows](grid_proth_windows.py) and [square screens](grid_parallel_sqcomplement.py) | 107,617 | 2,260 | 2,153 | 106 |
| [Eisenstein rows](grid_eisenstein_150m.py) | 668,507 | 88,662 | 84,043 | 4,393 |
| [Sphere records](grid_sphere_cross.py) | 885,080 | 12,586 | 11,977 | 604 |
| [Midpoint and neighboring pixels](grid_record_extension.md) | 1,101,207 | 56,793 | 53,967 | 2,777 |
| [Mersenne archive](proth_cm58wraplogarchive.md#source-archives) | 1,752,921 | 27,749 | 26,286 | 1,440 |
| Cyclotomic and generalized Fermat tables | 380,478 | 0 | 0 | 0 |
| Total | 9,716,025 | 441,100 | 417,759 | 21,900 |

For each credited pair the replay verifies primality of p with
FLINT, then uses positive powering modulo \(p^2\) to check
\(p\parallel N_j\). A mark would require \(N_j=pv^2\), forcing
\(p=17,113\bmod120\). For every one of the 34,701 records in those
classes, a Legendre-symbol check finds a prime \(r\le59\) at which
\(pN_j\) is a nonsquare. Thus all **439,659** positions have parity
zero. The SHA-256 of the sorted pairs, each two unsigned little-endian
64-bit words, is 6ca6aa6d4c3e74a2c0e6416b9610c8683042973c295a5afcd7b02cd57e89b3cf.

## Exact label matches

The [wide 28-bit trial mask](proth_cm58wraplogroot.md) covers
\(t=10+320j<2^{28}\), the first 838,861 dense positions, because
\(2+3t=32(1+30j)\). The archived mask rules out 6,615 of the original
trial survivors. After the direct records above, **4,778** of these
exclusions remain additional. Their compositeness relies on the
saved sieve. The replay checks the archived digest and label identity.
All 4,778 stay in the possible parity mask.

The [joint parity exclusions](grid_joint_diagonals.md#reusing-the-results)
also cover \(u=2t+1<2^{27}\) over the first 209,716 dense positions.
There are 4,069 matches among trial survivors, already covered by
the direct records. The joint mask resolves a further 193 extras.
The resulting masks have \(H/8\) bytes each, low bit first in
increasing j. The function **replay()** returns the last two masks.

| Mask | Set bits | SHA-256 |
|---|---:|---|
| After direct records, trial survivors | 15,206,863 | 91800a82594ea655b446e6013d549de6f6ca22fd798a0c198f3c9ecacf5c2408 |
| After both checks, unresolved candidates | 15,202,085 | 5eacebfe4a528451836a05767bab7d9d38718d7055028fb001e3d2094f9cf331 |
| After both checks, possible parity marks | 16,008,667 | 746fb44a318ed43b4a91fbd08b0d9422e07c46ba3434ab7afbc65ac028507bde |

Restoring the existing screen took 2.65 native and 0.26 Python CPU
seconds. Reusing and checking the archives took 4.86 more CPU seconds
on one low-priority thread, excluding compilation.

## How much of the square contribution survives

I compared the [known contribution from square multipliers](grid_parallel_pelldiskmiddenseimplicit.md)
with both masks. Among its 8,461 positions, **7,237 have a proved
zero final mark**. The unresolved part of the series must cancel the
known contribution at each of those positions. Another 40 positions
are known composites with unresolved marks. The remaining **1,184**
are candidates, with the first at \(j=116\).

The replay forms the 27-byte contribution independently by direct
polynomial powers at each retained position. The eight-mark decoder
rejects all three readings.

| Positions included | Count | Hexadecimal, low coefficient at the right |
|---|---:|---|
| All square multipliers | 8,461 | 6894884fcaed65c9ffadb099ea45dd41e6e08a4f097f4411102b8e |
| Possible final marks | 1,224 | db60d97455c5c187c519c271c9e412b4080de4fd1678af47a914b6 |
| Candidates | 1,184 | b6844d79ead87f9abbf9fab7282d51b363b0507b27388c9ddea562 |

I also ran the forward scan and proposal code against the updated
mask. It rejected the [shortened false hit](grid_parallel_pelldiskmiddensecover.md)
at 10 and selected 24 from a synthetic pair at 10 and 24.
The [two full-size proof steps](grid_parallel_pelldiskmiddenseproof.md#two-full-size-proth-steps)
use 24 as a timing input. Its primality is unknown.

## Conditional probability after reuse

Let X count primes, F count marked composites on the remaining
\(C=15202085\) candidates, and G count marks on the
\(E=801804+4778=806582\) other possible positions. The eight-mark
decoder discards the G positions after decoding. Credit one proof
attempt with \(x/(x+f)\) when \(1\le x+f\) and \(x+f+g\le8\),
and zero otherwise.

Model uncertainty over the unknown arithmetic after incorporating
the archive. Assume \(E[X(X-1)]\le1.30\mu^2,\ \mu=E[X]\),
\(E[F]\le Cb,\ E[G]\le E(180/10^9+b)\). This last allowance
charges all 4,778 archive-only cases at the same broad rate as the
old extras. For F, a mark requires some \(p^2\mid N_j,\ p>T\).
As before, assume each such event has probability at most
\(1/(p(p-1))\) for each remaining candidate. The two mean brackets
below each assume \(110n/10^9\le\mu\le180n/10^9\) using the listed n.
These are unverified assumptions about the fixed row. The arithmetic
eliminations preserve the actual prime count and change the set on
which a per-candidate model is applied.

| Mean bracket population n | Previous bound after reuse | Sharper bound |
|---|---:|---:|
| Original total row estimate, 15,624,622 | 50.5194% | 50.6061% |
| Remaining candidates, 15,202,085 | 49.9028% | 50.0257% |

Each entry rounds down. The previous column uses the
[original minorant](grid_parallel_pelldiskmiddense.md#conditional-chance-of-one-proof)
and \(b=9.830185\cdot10^{-10}\). The sharper column uses
\(b=7.644\cdot10^{-10}\) and the corresponding minorants below.
With the upper rate fixed at 180 per billion on C, the sharper
lower estimate crosses 50% between **109.865 and 109.866 per billion**.

### A tighter sum over large squares

For \(L=\log T\) let \(I_k=\int_L^\infty e^{-s}s^{-k}\,ds\).
Partial summation with
\(\pi(t)<t/\log t+3t/(2\log^2 t)\) gives
\[
 \sum_{p>T}\frac1{p(p-1)}\le
 \frac T{T-1}\left(2I_1+3I_2-\frac{\pi(T)}{T^2}\right).
\]
Indeed the first comparison replaces \(1/(p(p-1))\) by
\(T/((T-1)p^2)\). Integrate the prime count against \(2/t^3\)
above T and subtract the lower endpoint.
[Rosser and Schoenfeld, Theorem 1](https://doi.org/10.1215/ijm/1255631807)

The replay independently counts \(\pi(T)=4205683\) and verifies
\(L>18.08636\) by ball arithmetic. The recurrence
\(I_k=T^{-1}L^{-k}-k I_{k+1}\) gives upper bounds
\(TI_1<u-u^2+2u^3\) and \(TI_2<u^2-2u^3+6u^4\) at
\(u=1/18.08636\). Both right sides increase with u here.
The result is below \(7.644\cdot10^{-10}\).

### Sharpness in the aggregate count model

For \(h(x)=ax-b_2x(x-1)\), the credit is at least
\(h(x)-f/4-dg\). Use
\[
 (a,b_2,d)=(1/2,1/12,5/24)
 \quad\text{or}\quad (26/51,3/34,10/51).
\]
The second tuple is used for the sharper remaining-candidate row.
For \(1\le x\le6\) the replay checks \(h(x)\le d(9-x)\),
\(d\le1/4\), and \(h(x)-f/4\le x/(x+f)\) whenever \(x+f\le8\).
For the other x the polynomial is nonpositive. By concavity take
the smaller endpoint value of
\[
 a\mu-1.30 b_2\mu^2-Cb/4-dE(180/10^9+b).
\]

Both sharper estimates attain equality in the relaxed aggregate
model. Put \(\mu\) at its lower endpoint and \(X\in\{0,3,4,5\}\).
Assign \(F=1\) on probability mass \(Cb\) within \(X=3\).
Set \(G=4\) at \(X=5\). At \(X=4\), take \(G=0\) for the original
population and \(G=5\) for the reduced population. All other F and G
are zero. The replay solves the three linear equations for the
mean, second factorial moment and G allowance, checks nonnegative
probabilities and verifies equality exactly. This demonstrates the
limit of those aggregate count constraints.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensereuse.py
~~~
