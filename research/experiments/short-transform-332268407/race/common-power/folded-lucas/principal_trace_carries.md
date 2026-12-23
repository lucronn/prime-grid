# Which Lucas–Lehmer bits still match at step 29?

Across 39,197 archived exponents, the same 64-bit word occurred at the middle of the [step-28 common interval](principal_trace_fold.md). One more square gave **38,832 distinct words** at that offset. All repetitions come from the same 366 large exponents having no high contribution at that position. The other two extremes each gave 39,197 distinct words.

[Replay](principal_trace_carries.py) · [Storage when groups can change](principal_trace_partition.md) · [Prime Grid control](grid_gap_sanity.md)

## Actual checkpoint

Use the integers \(C_0=4,\ C_{j+1}=C_j^2-2\). The Lucas–Lehmer state at step j is \(C_j\bmod(2^p-1)\). The archive contains distinct prime exponents from 332,237,359 through 999,999,751. The 1,020,037,890 bits of \(C_{29}\) occupy 127,504,737 bytes. Dividing this integer into p-bit chunks gives four chunks for 35,619 exponents, three for 2,517 and two for 1,061.

Both replays gave the following counts. Bit zero is the least significant bit.

| Offset | Distinct words | Exponents with a common upper word |
|---:|---:|---:|
| 0 | 39,197 | 0 |
| 101,010,101 | 38,936 | 262 |
| 255,009,441 | 38,832 | 366 |
| \(p-64\) | 39,197 | Position varies |

Step 28 had the word aa4fc7aea28a0a1f at offset 255,009,441 on every candidate. At step 29 none of the words there equals it. The average number of changed bits between **adjacent exponents** at step 29 was 31.7134 of 64. Removing the 365 forced zero differences gives 32.0115. The four samples do not determine the other bits.

For each fixed interior offset i, the common suffix of the sorted exponent list consists of the p with \(p+i\ge 1,020,037,890\). The first members are 919,944,689 and 766,303,667, respectively. In both cases \(p+i\) clears the end by over 900,000 bits. Thus the second chunk contributes zero throughout the word and in the preceding 64 bits. The successful carry bounds below force the carry to be zero there. The first chunk supplies the same word in every case. Subtracting those repetitions leaves one distinct value for every remaining exponent.

## End-around carries

Rotate each of the k chunks right by i within p bits, padding the last chunk with zeros. Let R be their sum. Rotation is multiplication by \(2^{-i}\) modulo \(M=2^p-1\). Rotating the canonical residue preserves the range \(0,\ldots,M-1\). With \(c=\lfloor R/M\rfloor\) its low word is
\[
       (R+c)\bmod 2^{64}.
\]
Only the k low words and c are needed. Since \(0\le c\le k\) and \(R+c=c2^p+(R\bmod M)\), if T sums the top d bits of the rotated chunks then
\[
  \left\lfloor T/2^d\right\rfloor\le c\le
  \left\lfloor(T+k)/2^d\right\rfloor .
\]
Indeed the omitted low parts plus c total at most \(k2^{p-d}\). When the bounds differ, double d until they agree or use the full remainder. Every one of the 156,788 archive requests closed at d = 64.

## Checks

The replay checked 3,172 small cases against direct arithmetic. Of these, 2,989 closed at 64 bits, 44 needed a longer lookback and 139 reached the full remainder. Two full-size direct FLINT remainders matched all four words.

| p | Low | Second | Middle | High |
|---:|---|---|---|---|
| 332,268,407 | 84d8e79467f877f9 | ef5c9649b68cadc2 | bfea0de22f40ffe9 | c9d507b40583c07e |
| 337,223,773 | 4cf0c0182153ffda | 9ae7d58f214c15a0 | 1462640cbec84b9a | 794675bcc1bdce91 |

The SHA-256 of the sorted little-endian records, each one 32-bit exponent followed by four 64-bit words, is 626ba6cf1bb1d10db84923ae9b2093b7544ce49ddef1f5e78ee7b1845c312363. The second replay used 1.2307 CPU seconds in setup, 0.4831 for reads with digest and 4.4228 for direct checks after loading the archive. The two replays agree. These timings cover four words per exponent. A full primality test takes hundreds of millions of subsequent steps.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_carries.py
~~~
