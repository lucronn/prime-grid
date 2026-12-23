# Transferring historical Mersenne divisors to the exponent grid

The archived GIMPS results prove **7,419 additional positions
composite** on the [5,776,044-position starting mask](grid_parallel_pelldiskmiddenserectspot.md).
This leaves **5,768,625** unresolved on that mask, a 0.12844%
reduction. All transferred divisors are above \(2^{28}\) and below
\(2^{31}\). When combining screens, intersect the surviving positions
because divisors from different intervals can hit the same position.

[Verified witness list](grid_parallel_pelldiskmiddenserectinherit.gz) ·
[Replay and loader](grid_parallel_pelldiskmiddenserectinherit.py) ·
[GIMPS source archive](../../cofactor/reuse/alternate/factors.zip)

## Which information transfers?

A winning grid prime cannot divide a prime-exponent Mersenne number
by the [order restriction](grid_parallel_pelldiskmiddenserectcross.md).
A historical divisor of such a number can still divide a composite
grid label. Its source exponent helps determine which rows to test.

The [archive decoder](proth_cm58wraplogarchive.md#source-archives)
reads FACTORS.CMP and checks its saved digest. Select the records
\[
 q=2kp+1,\qquad 2^{28}<q<2^{31},\quad q=1\bmod3,\quad k\le63 .
\]
There are 165,189 pairs. Both p and q passed FLINT primality checks
and each pair satisfies \(2^p=1\bmod q\). The multiplier limit
bounds the cost of the following row test.

Write the label as
\[
 n_{ij}=1+2^a3^b,\qquad a=166096406+4i,\quad b=104795165+4j,
 \qquad 0\le i,j<8192 .
\]
For q to divide the label we must have \(2^a(-3)^b=1\bmod q\).
Raising this equation to p eliminates the column. Since q is one
modulo three, minus three is a square, so
\[
 z=(-3)^p\bmod q,\qquad z^k=1,\qquad h=\operatorname{ord}_q z
           \ \Longrightarrow\ h\mid b
\]
at a hit. The replay finds h by at most 63 multiplications. An even
h excludes all rows, eliminating 45,068 records. For each remaining
record take the unique class \(j=-104795165/4\bmod h\), with the
whole row list allowed when \(h=1\). If three divides h, skip
columns where three divides a because the starting screen excludes
a common odd exponent divisor.

The [existing progression code](grid_parallel_pelldiskmiddenserectwheel.cpp)
tabulates \(2^a\bmod q\) by column, then matches \((-3)^{-b}\bmod q\)
on the permitted rows. The native pass visited 1,093,347,339 table
entries versus 2,706,456,576 for both full axes at every selected
record. It took 1.43 CPU seconds on one low-priority thread, excluding
compilation, archive decoding and checks. This is a selective extension
of the [complete screen](grid_parallel_pelldiskmiddenserectbalance.md).

## A diagonal that transfers

The archive records
\[
 329818039=2\cdot33\cdot4997243+1,\qquad
              2^{4997243}=1\bmod329818039 .
\]
Here \((-3)^{4997243}=1\) as well. Modulo 329,818,039,
\(16^{482}=81^{635}=259494974\). Thus all hits satisfy
\[
              635i+482j=2862537\bmod4997243 .
\]
Indeed 16 has the prime order 4,997,243. Raising a hit to 635
expresses the column and row multipliers as powers of 16.
The constant follows from the hit at \((469,5321)\). Raising to 635
is invertible in this subgroup, giving the converse. Independent
positive and inverse power tables verify all 13 positions. Five were
still present on the starting mask.

| Column i | Row j |
|---:|---:|
| 469 | 5,321 |
| 1,915 | 3,416 |
| 4,325 | 241 |
| 7,402 | 6,555 |
| 7,884 | 5,920 |

## Checks and reuse

Of 6,964 useful archived divisors, two each removed five positions.
The 7,431 verified incidences hit 7,407 positions once and 12 twice.
For example \((299,5647)\) was divisible by both 513,783,631 and
1,504,511,023. Across the two branches the remaining counts are
3,165,971 with \(3\mid a\) and 2,602,654 with \(3\mid b\).

The default **survivors()** returns the checked mask as 8,192 Python
row integers. Each line of the 99,955-byte gzip file gives i, j, p,
q in decimal. The loader verifies the source and target with ordinary
integer modular powers and proves both small primes independently
of the matching code. The SHA-256 digests are for the uncompressed
witness lines and the resulting row bytes, respectively. Rows are in
increasing j, with the low bit of each row at column zero.

~~~text
6940e96665bf2feee6c19ec0eeb29ccb7a28b999e0f1666c72a2e11e453c330b
e31025240cee3105108e60722e02fe33b78c03c533a8e91de4e3a48d16066df6
~~~

Append **--rebuild** to regenerate the sorted witness lines from the
original GIMPS archive and compare every byte.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectinherit.py
~~~
