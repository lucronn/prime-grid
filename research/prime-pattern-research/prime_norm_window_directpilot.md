# Direct-prime segment and record pilot

## Protocol · December 20, 2026

Test the [reciprocal line's public generator](prime_norm_window_reciprocal.md)
with byte-flag length \(S\) and direct-prime limit \(D\) chosen
independently. Compare \((\log_2 S,\log_2 D)=(23,23),(24,26),(25,27)\).
Use the same eight-byte direct records, rates and \(2^{16}\)
queue slices as in the [earlier larger-segment study](prime_near_stream_order.md).
Time only the direct-record pass on one low-priority M4 thread.
Predict that passing over records with \(p>S\), including those
that strike a later segment, will fit the old combined allowance
of **8 ns per visited record plus 1.5 ns per mark**. Reject that
price for a tested group if the median of five consecutive
segment ratios exceeds one. Report individual misses as well,
the aggregate price and the multiplier needed to cover each
group. Separately time clearing and scanning the flags against
3 ns per position.

* Include all primes from 17 to 1,023 in three adjacent windows
  split at 73 and 257. For each subsequent nonempty bin
  \([2^{10},2^{16}),[2^{16},2^{20}),[2^{20},2^{23}),
  [2^{23},S),[S,D)\) take three disjoint runs of consecutive
  primes near the bottom, geometric center and upper portion.
  Use 64, 1,024, 8,192, 16,384 and 16,384 records per run
  respectively. Use deterministic synthetic initial offsets
  shared for any repeated primes. Include zero, last-position,
  exact-boundary and multi-segment skips for large primes.
* Carry all offsets through five full segments. For every
  record and segment independently compute the clipped
  progression using the absolute origin and division. Check
  every flag against a separate packed reference, count duplicate
  writes at full cost and check the exact outgoing offset even
  when the segment contained no hit. Require skipped records to
  reactivate and a stale-offset negative control to fail.
  Cover a short last segment by a separate untimed check.
* Charge the complete direct list in a production model. The
  sample proportions are chosen to exercise distinct access
  patterns. Do not treat the unweighted aggregate as a production
  estimate. Use the same sample on all five passes with advancing
  offsets, retain all passes, and report cache and timing
  limitations. Exclude prime generation, initialization, the
  queue, downstream arithmetic and validation from the kernel
  timer. Report overall CPU and memory including controls.
  Aim below three local CPU seconds and 60 MB. No production
  inputs, GPU, cloud, model training or prime search.

### Confirmation after the initial pilot

The 16 MiB flags met all six median prices. The 32 MiB flags
missed four. Test transfer with the segment order reversed and
a fresh deterministic offset sequence. Move each lower and
middle sampling window one full window width up, and each upper
window one width down. All runs above 1,023 then use new primes.
Retain exhaustive small primes and force the same boundary
cases. Keep the policy only if each median bin ratio passes
on both trials, including the bin above the segment length.
Price the largest observed group median after charging 8 ns
per record, along with the original price and the actual
worst individual ratio. Treat any sensitivity extrapolation
as a model.

## Result

The **16 MiB flags with a \(2^{26}\) direct-prime limit** met
the combined allowance on all 60 timed group passes. The
slowest used .856 of its allocation. The 32 MiB flags missed
on 40 of 60 passes. Their cost increased most for strides
between 1,024 and 65,535. The sample is consistent with a
cache-size effect. It does not isolate cache misses or
measure behavior under concurrent queue traffic.

The table reports elapsed process CPU divided by
\(8\,\#\text{records}+1.5\,\#\text{marks}\) ns. Every cell is
the median of five ratios followed by the confirmation median.
One record is visited per prime per segment, including every
prime without a mark. Multiple writes to one position count
in full.

| Prime range | 8 MiB, \(D=2^{23}\) | 16 MiB, \(D=2^{26}\) | 32 MiB, \(D=2^{27}\) |
|---|---:|---:|---:|
| 17 through 1,023 | .502 / .438 | .713 / .553 | 1.411 / 1.545 |
| \(2^{10}\) to \(2^{16}\) | .595 / .488 | .568 / .453 | 2.077 / 2.137 |
| \(2^{16}\) to \(2^{20}\) | .518 / .406 | .511 / .422 | 1.860 / 2.029 |
| \(2^{20}\) to \(2^{23}\) | .297 / .256 | .336 / .287 | 1.628 / 1.596 |
| \(2^{23}\) to \(S\) | — | .200 / .207 | .587 / .655 |
| \(S\) to \(D\) | — | .238 / .246 | .300 / .310 |
| Sample aggregate | .504 / .432 | .693 / .541 | 1.413 / 1.542 |

| Flags | Sampled records per pass | Marks first / second over five passes | Total marking CPU, ms first / second | Worst individual ratio | Group-pass misses |
|---|---:|---:|---:|---:|---:|
| 8 MiB | 28,006 | 39,782,695 / 38,086,298 | 31.158 / 25.296 | 1.411 | 2 / 40 |
| 16 MiB | 126,310 | 80,067,436 / 76,660,786 | 84.062 / 62.440 | .856 | 0 / 60 |
| 32 MiB | 126,310 | 159,841,303 / 153,032,785 | 356.060 / 348.930 | 2.322 | 40 / 60 |

The 8 MiB misses both occurred on the initial sample, one in
each of the two highest bins. Its two worst bin medians were
.595 and .488. The 32 MiB misses occurred in all five passes
of the first four bins on both inputs, including all ten
aggregate passes. Clearing and then counting the marked bytes
cost median .0206 / .0179, .0228 / .0209 and .0250 / .0253 ns
per position respectively. The maximum was .0571 ns. Retain
the 3 ns production allowance since additional handoff work
and memory pressure remain to be tested.

### Pricing sensitivity

After deducting 8 ns per record, divide each residual price by
the actual number of marks. The largest group median over both
inputs is .891, 1.069 and 3.208 ns per mark in ascending flag
size. A negative residual in an individual bin means the
record allowance alone covered all its work. The two costs
were timed together. For sensitivity, round the three largest
medians up to .90, 1.10 and 3.25 ns.

For \(s=\log D,\ t=33.75\log2,\ C=657140754\) and
\(C_0=\lceil D(1+1.5/s)/s\rceil\), use the original
[wheel price](prime_norm_window_reciprocal.md) at
\(\Delta=2^{52},\ M=\lfloor\Delta/30030\rfloor\).
Direct visits and queued visits per processed position obey
\[
 d\le\log(1.782(s+.5/s)5760/30030)+C_0/M,\qquad
 q\le\log\frac{1.782(t+.5/t)}{1.781(s-.5/s)}+C/M .
\]
The per-record term is \(8C_0(1/S+1/M)\), including the
last partial segment. Retain the 40 ns queued mark and the
original emission, fixed and slice rates. Substituting either
1.5 ns or the indicated sensitivity for the direct mark gives
these modeled ns per wheel position.

| Flags | Original 1.5 ns | Rounded sensitivity |
|---|---:|---:|
| 8 MiB | 23.9263 | 22.9078 |
| 16 MiB | 20.5629 | 19.8351 |
| 32 MiB | 19.0290 | 22.2792 |

For the 16 MiB version, the original-price result corresponds
to 3.9442 ns per raw integer after multiplying by \(5760/30030\)
and rounding up. The 32 MiB sensitivity reverses its projected
advantage over 16 MiB. The direct sample omits most large
prime records. A full sweep also has to pay for constructing
and streaming the complete prime records and serving the queue.
The measurements do not establish a production calendar.

### Offset checks

Each direct record holds the prime and a 32-bit offset.
Starting from a record with \(0\le r<p\), write all
\(r+hp<L\) for \(h\ge0\) in the current segment of length
\(L\le S\). Carry the first unused term minus \(L\).
When \(r\ge L\), carry \(r-L\) even if no write occurred.
The outgoing offset lies in \([0,p)\) and every addition
is below \(S+D<2^{28}\).

The [replay](prime_norm_window_directpilot.c) sieves its
windows and gives each prime a deterministic synthetic
origin. For the larger primes the last five records instead
receive offsets \(0,S-1,S,3S,3S+1\) in reverse record order.
Across both trials the independent absolute-index calculation
verified 3,367,512 carried offsets, 547,837,675 marks and
189,644,776 duplicate writes. All byte flags agreed with
the packed oracle, including the 65,533-position tail after
each sequence. There were 963,118 no-hit records, all of
which would have had an incorrect offset if left unchanged.
Another 200,662 records struck after a segment they skipped.
These totals include untimed controls.

### Reproduction and resources

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_directpilot.c -o /tmp/prime_directpilot_orbit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_directpilot_orbit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_directpilot_orbit --confirm
~~~

Both executions used 1.24 CPU and 1.28 wall seconds total,
peak RSS 41,385,984 bytes. Two builds including the change
for confirmation used .31 CPU and .47 wall seconds, peak RSS
59,293,696 bytes. The combined cost was 1.55 CPU seconds.
The clock measured process time on one low-priority M4 thread.
No queue timing, GPU, cloud, production candidate labels or
statistical prime prediction entered the trial.

## Boundary protocol · December 20, 2026

Before testing intermediate segment sizes, fix \(S=20,22\)
MiB and \(D=4S\). Use the same six bins and five consecutive
full segments per sample, plus the short final check. Run 20
then 22 MiB followed by a second sample at 22 then 20 MiB.
Give each sample a fresh deterministic offset sequence. Retain
all primes below 1,024 and the five forced edge cases. Above
1,023 use four disjoint sets of windows, also separate from
the earlier pilot. In each row take the three starts listed
below, plus \(j\) times the window width for sample
\(j=0,1,2,3\). Use the original numbers of consecutive primes.

| Bin | Three starts in MiB or KiB | Width |
|---|---|---|
| 1K–64K | 16, 32, 48 KiB | 2 KiB |
| 64K–1M | 128, 384, 768 KiB | 32 KiB |
| 1M–8M | 1.5, 4, 6 MiB | 256 KiB |
| 8M–S | 9, 12.5, 18 MiB | 512 KiB |
| S–D | 24, 48, 76 MiB | 512 KiB |

Require the median ratio for each bin on **both** samples to
be at most one at 8 ns per record plus 1.5 ns per mark.
Report every bin, individual misses, the largest residual
mark price, clearing and scanning, full arithmetic checks
and resources. Preserve the earlier invocations. Use one
new low-priority CPU-only run with a two-second CPU target.

### Boundary results

**Both intermediate sizes missed the original price.** The
20 MiB flags passed every median on the first sample. In the
second, the median for primes from 1,024 through 65,535 rose
to 1.066. The 22 MiB flag segment missed in that same bin
on both samples. Its second sample also missed in the smallest
bin and the bin from \(2^{16}\) to \(2^{20}\).

| Prime range | 20 MiB, first / second | 22 MiB, first / second |
|---|---:|---:|
| 17 through 1,023 | .896 / .824 | .967 / 1.007 |
| \(2^{10}\) to \(2^{16}\) | .859 / 1.066 | 1.020 / 1.332 |
| \(2^{16}\) to \(2^{20}\) | .727 / .729 | .931 / 1.178 |
| \(2^{20}\) to \(2^{23}\) | .428 / .356 | .546 / .693 |
| \(2^{23}\) to \(S\) | .246 / .242 | .262 / .321 |
| \(S\) to \(D\) | .258 / .282 | .279 / .291 |
| Sample aggregate | .878 / .800 | .938 / .986 |

At 20 MiB, four of 60 bin passes missed, with a maximum ratio
of 1.154. At 22 MiB, 16 of 60 missed and the maximum reached
1.935. Misses use unrounded times. The original 16 MiB trial
remains the largest tested size passing every group median
on both streams. This procedure cannot localize a sharp cache
threshold from just five passes per stream.

The 20 MiB mark timers summed to 126.295 and 117.736 ms over
93,281,677 and 92,461,950 writes. At 22 MiB the corresponding
values were 149.455 and 160.113 ms over 102,227,033 and
101,938,118 writes. Both sizes visited 126,310 records per
segment. The median clear and scan prices were .0247 / .0232
and .0230 / .0248 ns per position respectively. The maximum
was .0559 ns.

After charging 8 ns per record the largest group medians were
1.600 and 2.001 ns per mark respectively. At 20 MiB, rounding
the first rate up to 1.65 ns moves the wheel-position model
from 20.0623 to 20.3371 ns. At 22 MiB a 2.05 ns charge moves
it from 19.8505 to 20.8609 ns. These are sensitivities to a
changed price. The original rejection criterion still applies.

The four samples checked 3,031,440 offsets, 390,140,758
marks, 129,759,016 duplicate writes and 225,131 reactivations.
Every one of 974,509 skipped records disagreed with the stale
offset control. The packed reference matched all full and
partial segments.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_directpilot_orbit --boundary
~~~

Using the build command above, the additional compile took
.16 CPU and .19 wall seconds with 57,360,384 bytes peak RSS.
The boundary execution took .79 CPU and .80 wall seconds,
peak 29,573,120 bytes. Total incremental use was .95 CPU
and .99 wall seconds, including the rejected cells.

## Tiled protocol · December 20, 2026

The intermediate-size misses all came from the first three
bins. Predict that completing these bins together on each
successive 4 MiB tile will bring all group medians within
the original prices. Use \(S=20,22\) MiB and \(D=4S\) as
above. The former uses five full tiles and the latter five
full tiles followed by one 2 MiB tile. Visit every record
for \(p<2^{20}\) on every tile, including misses. Keep all
primes at or above \(2^{20}\) on the original full segment
once. Charge 8 ns per visit and 1.5 ns per mark including
duplicates. Count and price the additional production visits
separately.

Reuse the four sets of boundary primes in the same order,
with four fresh deterministic offset sequences. The timing
comparison shares prime windows with the boundary study and
is conditional on those samples. Use five full segments,
all carried offsets at every tile boundary and the separate
65,533-position tail. Check the complete byte bitmap against
the absolute progression oracle. Keep the verdict per size
only if all twelve group medians pass, with all individual
misses reported. Retain earlier invocations and target two
CPU seconds including compilation, with no full list or
queue measurement.

### Tiled results

**The tiled 20 MiB segment passed all twelve medians.** At
22 MiB the second sample missed in the first untiled bin,
from \(2^{20}\) to \(2^{23}\), with a median ratio of 1.015.
All bins receiving tiled writes stayed below .437 on the
median measure across both segment sizes.

| Prime range | 20 MiB, first / second | 22 MiB, first / second |
|---|---:|---:|
| 17 through 1,023 | .422 / .431 | .430 / .428 |
| \(2^{10}\) to \(2^{16}\) | .422 / .436 | .416 / .430 |
| \(2^{16}\) to \(2^{20}\) | .367 / .350 | .345 / .330 |
| \(2^{20}\) to \(2^{23}\) | .834 / .810 | .852 / 1.015 |
| \(2^{23}\) to \(S\) | .283 / .284 | .308 / .397 |
| \(S\) to \(D\) | .265 / .259 | .277 / .296 |
| Sample aggregate | .424 / .430 | .430 / .430 |

At 20 MiB, one of 60 individual bin passes exceeded its
allowance, at 1.176. At 22 MiB five of 60 missed with a
maximum of 3.853. All six misses were in the first untiled
bin. The maximum group-median residual rate after deducting
8 ns per record was 1.061 ns per mark at 20 MiB and 1.541 ns
at 22 MiB. The two initial boundary experiments shared the
same primes with their tiled counterparts. Fresh offsets and
different cache states limit interpretation of paired timings.

Each segment used 126,310 distinct records, including 3,430
small records processed on each tile. This made 140,030 or
143,460 total visits per full segment. At 20 MiB the five
pass timers summed to 62.116 and 62.404 ms for 93,281,758 and
92,461,723 writes. At 22 MiB they summed to 69.641 and 71.266
ms for 102,227,029 and 101,938,056 writes. Median clear and
scan costs per position were .0340 / .0310 and .0327 / .0349 ns
respectively, with a maximum of .0448 ns.

For the modeled full direct list, there are
\(\pi(2^{20})-6=82,019\) small primes after excluding the
six wheel primes. With \(h=\lceil S/2^{22}\rceil\), additionally
charge
\[
 8(82019)(h-1)(1/S+1/M)
\]
ns per wheel position. Each distinct strike lies in exactly
one tile. The final partial segment has at most \(h\) tiles.
This adds .125169 ns at 20 MiB and .142239 ns at 22 MiB.
The original-price totals are 20.18744 and 19.99269 ns per
wheel position, or 3.87212 and 3.83477 ns per raw integer
before fixed charges. The 20 MiB result supports a conditional
3.9 ns model. Full-list memory service and the queue remain
unmeasured.

The [replay](prime_norm_window_directpilot.c) checked all
3,340,140 outgoing offsets, including every internal tile edge.
The reference verified 390,140,596 marks with 129,759,543
duplicates, 974,548 skipped records and 225,343 reactivations.
All stale offsets on skipped records failed. The full flags
and short tails agreed exactly.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_directpilot_orbit --tiled
~~~

Rebuilding the benchmark added .16 CPU and .18 wall seconds,
peak RSS 58,408,960 bytes. The tiled invocation used .53 CPU
and .54 wall seconds, peak RSS 29,573,120 bytes. Added cost
was .69 CPU and .72 wall seconds, including the rejected size.
