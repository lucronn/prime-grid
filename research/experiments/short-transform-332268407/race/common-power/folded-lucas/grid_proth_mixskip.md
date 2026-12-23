# Skipping 2,698 Riesel tests with archived divisors

The [30-bit Riesel list](paired_band.md) has **10,871,945** unresolved
positions after 2,698 further verified exclusions. Each excluded number
has 100,000,009 decimal digits. Checking the archive transfers took
0.762 seconds after restoring the old mask. The complete replay took
5.2 seconds on one low-priority CPU thread.

[Compressed CSV of zero-based indices and divisors](grid_proth_mixskip.csv.gz) · [Replay and mask loader](grid_proth_mixskip.py)

A uniform draw from the Riesel survivors gains a factor of
\(10874643/10871945=1.00024816\ldots\) in prime density if any prime
is present. Across the [31-bit positive list](proth_cm58wraplogtags.md)
and the Riesel list together the ratio is \(1.00008578\) rounded up.
The individual proof still needs a long modular computation.

## Which calculations transfer

Use \(M=332192807,\ B=2^M,\ K=2^{30}+1,\ C=(2K+2)/3=715827884\).
The positive and negative lists are
\[
 P_t=1+(2+3t)B,\quad 0\le t<2^{28},\qquad
 R_i=2(K+6i)B-1,\quad 0\le i<2^{27}.
\]
The stored [31-bit Proth divisors](proth_eta_band31.md) apply to the
first quarter of the positive list. A prime \(q>2^{30}\) dividing
both labels has to divide
\[
 (P_t+R_i)/(3B)=C+t+4i\le1521134247<2^{31}.
\]
Consequently \(q=C+t+4i\) exactly. Each stored pair \((t,q)\)
therefore requires only subtracting \(C+t\), checking divisibility
by four and testing the resulting index against the old Riesel
bitmap. Of 178,659 pairs, 11,665 map into range and 835 land on
live positions. For example, \(q=1077216383\) divides both
\(P_{67044211}\) and \(R_{73586072}\).

For other [saved factor tables](proth_cm58wraplogarchive.md), use
\(x=2^{-M-1}\bmod q\). Take \(j=-(x-K)q\bmod6\) in 0 through 5.
Then \(i=(x-K+jq)/6\) is integral since \(q^2=1\bmod6\).
It lies strictly between \(-q/6\) and q. If negative, the next
solution exceeds \(5q/6>2^{27}\), so only i itself needs testing.
The replay computes x by modular squaring and halving.

| Source | Hits on the old Riesel mask | New distinct indices |
|---|---:|---:|
| Proth prefix | 835 | 835 |
| Historical Mersenne factors, 1,273,870 rows | 1,865 | 1,861 |
| Tenth cyclotomic table | 2 | 2 |
| Fermat quartets, twelfth cyclotomic and Keller tables | 0 | 0 |
| Total | 2,702 | **2,698** |

The four duplicates were identical Proth and Mersenne witnesses. For
example, 1,572,740,591 divides \(2^{23761}-1\) and \(R_{21445913}\).
The tenth cyclotomic hits give 9,793,699,841 at index 48,293,109
and 308,732,231,681 at 125,988,475.

### Duplicate and status checks

The [earlier 31–34-bit screen](proth_eta_band34.md) covers positive
labels. The later [Riesel sampling code](crt_draw.py) uses the same
[30-bit Riesel mask](paired_band.json) as this replay. A search of
the local records by exponent, progression, count and mask digest
found no later Riesel screen covering these rows. All 2,698 indices
were individually set on the restored mask and all divisors exceed
the old cutoff. The checks establish the change relative to that mask.

For every retained witness the replay verifies the source identity,
FLINT primality of q and
\((K+6i)2^{M+1}=1\bmod q\) using the positive exponent.
The compact CSV verifier separately uses GMP primality testing
and inverse powering. All indices and all divisors are distinct.
The three SHA-256 digests are

| Item | Digest |
|---|---|
| Riesel mask before | 5d6c3028236a6eb0dff69090a5cde8b8739464b074d18fc8e1d42c90cd8c4653 |
| Rows sorted by i, each field little-endian uint64 | 2a45fdc1573f1850382f389cfbe7a6a0fef2981ff73081d6f95311c1a9bd1f12 |
| Riesel mask after | e9298362fcdaf1c16aba8e52e63ccf4fae81db58859aca97809998bb4e371bb6 |

## Does grouping the surviving tests save enough work?

After the full 31-bit positive screen, all 20,581,832 remaining
positive labels and all 10,871,945 updated negative labels are
pairwise coprime. For two labels of the same sign, a common prime
would divide the difference of the two indices, below the sieve
cutoff. For opposite signs the common prime would be below
\(2^{31}\) by the sum bound above. Thus replacing the product H by
the LCM in the [mixed Lucas test](grid_proth_mix.md) saves zero bits.
All labels exceed B, so
\[
 \log_2 H>W=31453777M=10448718472382039.
\]
One dense residue needs over 1.306 PB. Writing one after each of
\(M-2\) squarings costs over 42,964 device-years at 320 GB/s.

### Skipping writes and representing each checkpoint by polynomials

Suppose this whole batch contains at least one prime. Put
\(F(X)=X^2-2,\ Z_j=F^{\circ j}(-2/3)\bmod H\). Consider writing only
every L-th checkpoint through \(j=M-3\), starting at zero. At each
such checkpoint allow a fresh rational expression \(A(w)/D(w)\)
in the signed multiplier \(w=\sigma d\) of \(n=dB+\sigma\).
It must represent \(Z_j\bmod n\) for every label with unit denominator.
Allow integer polynomials A and D of degree up to 1,024. Charge only
the largest coefficient magnitude in bits, denoted by \(h_j\), once
per checkpoint. All other coefficients, choice of the expression,
arithmetic and reads are free.

For every label \(w=-1/B\bmod n\), including both signs. Evaluate
the expression there over the rationals and clear \(B^{1024}\).
Both resulting integers have bit length at most
\(H_j=h_j+a,\ a=1024M+1\) by summing a geometric series. This gives
one exact rational representative \(X_j\) of the simultaneous residue.

The [height argument for grouped traces](grid_record_height.md)
can be applied across a gap of L steps. Put \(E=2^L\).
One exact rational update at most doubles the larger bit length and
adds one. Thus the cross-multiplied difference between
\(F^{\circ L}(X_j)\) and \(X_{j+L}\) has magnitude below
\(2^{E(H_j+1)+H_{j+L}}\). It is a multiple of H by coprimality.
If nonzero, those two checkpoints alone require a combined charge of
at least
\[
 T=\left\lfloor\frac{W-E(a+1)-a}{E}\right\rfloor+1 .
\]

If every transition in a block spanning 54 or more updates is exact,
then its final rational height exceeds W. Indeed, at a prime in the
batch the order of the corresponding root at every retained stage
is divisible by eight by the mixed seed proof. This excludes
\(0,\pm1,\pm2\) as exact rationals. A reduced denominator above
one squares at each step without cancellation. An integer of absolute
value at least three gives magnitude at least \(2^{2^r}+1\) after
r updates by induction. Either way the last bit length is at least
\(2^{54}>W\), and the charged height exceeds T.

Consequently every disjoint block of
\(1+\lceil54/L\rceil\) retained checkpoints costs at least T bits.
No assumption on the orders at the composite labels is needed.

| Update spacing L | States per block | Complete blocks | Minimum device-years of writes at 320 GB/s, rounded down |
|---:|---:|---:|---:|
| 1 | 55 | 6,039,869 | 390.54 |
| 2 | 28 | 5,932,014 | 191.77 |
| 4 | 15 | 5,536,546 | 44.72 |
| 6 | 10 | 5,536,546 | 11.16 |
| 8 | 8 | 5,190,512 | 2.60 |
| 9 | 7 | 5,272,901 | 1.30 |
| 10 | 7 | 4,745,611 | 0.57 |

This bound is specific to the full mixed batch, uniform spacing,
explicit coefficient writes and a 365.25-day year. At spacing ten
it no longer rules out a year by writes alone. Computing a different
statistic, breaking the batch apart or using implicit representations
would require separate analysis.

## Reproduction

The small controls checked 46,464 cross gcds, including five nontrivial
ones, and the LCM equality after the two screens. An independent
base-B expansion checked 468 rational transitions through gaps of one
to three, including four exact transitions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mixskip.py --rebuild
~~~

Use `--quick` instead to check the CSV and reduced controls only.
Calling `grid_proth_mixskip.riesel_mask()` restores the older mask
and applies the compact CSV in memory, low bit first.
