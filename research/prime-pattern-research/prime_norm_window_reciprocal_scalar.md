# Three direct residue transforms on the reciprocal line

## Protocol · December 20, 2026

Keep the [ten-limb direct candidates](prime_norm_window_reciprocal_ten.md)
and the original 58-limb control. Keep the exact square in
18M positions. Replace the two quadratic-extension transforms
by three ordinary transforms with one 32-bit word per field
and position. Try to remove every shift, the histogram and
the cost of pair recovery from reflected frequencies. Seek
a layout that removes a full transform traversal. This route
earns discovery credit only with matched complete arithmetic
and comparable supply, proof and replay.

1. Enumerate all primes \(1\bmod 18\cdot2^{20}\) fitting
   in 32 bits. Verify their primality and transform roots
   independently. Determine the minimum number of fields
   above \(2^{31}\) for a fixed zero shift with parity and
   without it, retaining the full redundant digit box.
   Count the positions where parity is needed. Also try
   only primes below \(2^{31}\), allowing one automatic
   shift and a one-bit test per digit. Require the exact
   outgoing correction, a unique lift and the original
   deterministic Euler certificate.
2. Check a scalar transform split at 4,096 by 4,608.
   Include the twiddle cost and both index maps. Establish
   the exact shared-memory requirements, frequency order,
   data movement and operation counts for an explicit
   schedule. Compare the [two-field reference](prime_norm_window_reciprocal_chain.md)
   with equal input and output accounting. Identify which
   savings come from the arithmetic and which a different
   reference could recover by better scheduling.
3. Check signed limb operations at endpoints and on seeded
   random inputs, including corrupted parity and wrong
   residues. Compare small transform outputs to direct
   convolution, validate actual-length one-dimensional
   passes on sparse references and test repeated reduction
   on the two multiplier widths. Include nonzero midpoint
   and wrap terms and an independently implemented integer
   check. Keep all tests small while on battery. No cloud,
   target-length powers or new candidate search.

## Exact recovery

Write \(D=18\cdot2^{20}\), \(n=9,227,578\), \(H=2^{35}\).
The [enumeration and replay](prime_norm_window_reciprocal_scalar.py)
find 31 primes of the form \(kD+1<2^{32}\), 16 below \(2^{31}\).
Trial division through each square root certifies the primes.
For every chosen root check its power at \(D\) is one and
its powers at \(D/2,D/3\) differ from one.

| Field | Modulus | Root of order D |
|---|---:|---:|
| p | 2,113,929,217 | 1,793,004,870 |
| q | 2,095,054,849 | 719,307,430 |
| r | 4,076,863,489 | 1,893,955,809 |

The [carry rule](prime_norm_window_reciprocal_local.md) gives
\(-H-1\le d_i\le H\). Every raw coefficient has magnitude at
most \(E=n(H+1)^2\), attained at the center of the constant
negative row. For \(Q=pqr\), \(Q/E=1.657389514\ldots\).
Thus each residue in \([0,Q)\) has at most two lifts in the
box, separated by odd \(Q\). Parity chooses the lift. A square
has even coefficients at odd indices and parity \(d_j\bmod2\)
at \(2j\). The fixed zero shift removes histogram selection.
The same local reduction, outgoing correction and terminal
comparison with \(-L\) apply.

The bound at \(i\) is \(\min(i+1,2n-1-i)(H+1)^2\).
Only indices 7,646,845 through 10,808,309 can need parity.
This takes 1,580,732 digit reads or 197,592 bytes if packed.
The kernel reads the 64-bit digits directly. For the Garner
representation \(a+pb+pqc\) outside this range,
\(\lfloor |C_i|/(pq)\rfloor\le2,038,431,730
<\lfloor r/2\rfloor=2,038,431,744\).
Therefore \(c>\lfloor r/2\rfloor\) detects a negative lift
without comparing the low pair. The [lift](prime_norm_window_reciprocal_crt.metal)
also removes the scale \(D\,2^{32}\) and verifies the padding.

The largest all-narrow product is \(0.759637E\). For this
alternative let \(h\) count digits with \(|d_i|>3H/4\).
If \(8h\le3n\), zero shift has energy at most
\(n(5(3H/4)^2+3(H+1)^2)/8\). Otherwise shift once. Each
large magnitude then leaves a centered remainder of magnitude
at most \(H/2\), with incoming correction at most one. The
energy is at most \(n(5(H+1)^2+3(H/2+1)^2)/8+1\), including
the last carry. Both bounds fit and Cauchy–Schwarz bounds
each square coefficient by that energy. For fixed shift zero
the maximum product with one wide prime is \(Q\). Two wide
primes with one narrow can reach \(2.777247E\), enough for
centered recovery throughout. These thresholds concern this
box bound and the specified residue sets.

## Transform schedule

For input \(x_{4608a+b}\) and frequency \(u+4096v\), the
transform phase splits as
\(\omega^{4608au}\omega^{bu}\omega^{4096bv}\).
The [slab kernels](prime_norm_window_reciprocal_slab.metal)
run the 4,096-point width pass, both 4,608-point height
directions with the square between them, then the inverse
width pass. For \(u=q+8w\) the slab layout is
\([q,\lfloor b/8\rfloor,w,b\bmod8]\). Decomposing \(bu\)
into low 12 bits and a multiple of 4,096 uses two table
lookups. The inverse uses the negated exponent modulo \(D\).
The per-field table occupies 51,200 bytes.

Count operations in the kernel source before optimization.
A radix eight uses five modular products and 24 additions
or subtractions. A radix nine uses ten and 42. A 512-point
pass uses \(64(3\cdot5+2\cdot7)=1,856\) products. A width
pass costs 20,992 per line, a height pass 25,920 plus two
products per mixed phase. Both directions with one encoding
per live digit and \(D\) pointwise squares cost 509,398,330
Montgomery products per field and 968,884,224 additions or
subtractions outside the products. The three fields use
1,528,194,990 products. The [packed control](prime_norm_window_reciprocal_chain.md)
uses 226,713,600 pair products, 91,759,616 pair scales and
505,819,136 pair additions or subtractions per field. Each
pair product takes four base products at 31 bits or three
at 61 bits. Each scale takes two. These counts exclude the
lift and carry kernels. The operation costs differ by field.

## Logical buffer traffic per complete square

Count bytes at each kernel input and output. Count raw row
words once per tile and row with the full unshift lookahead
on both sides of the comparison. The boundary kernel reads
138 words and writes 121 entries read back once. With
\(J=\lceil(n/2)/253\rceil\), the combined tile and boundary
reads are \(2n+4+138J\) words. Charge the two padded zeros
in the raw output and all final digits.

| Buffers | Packed, shift zero | Three scalar fields |
|---|---:|---:|
| Input, transforms, residue and parity reads | 2,865,992,608 | 1,593,062,224 |
| Histogram, partial counts and scores | 37,933,112 | 0 |
| Raw writes, reduction, boundaries and digit writes | 546,952,644 | 546,952,644 |
| Total bytes | 3,450,878,364 | 2,140,014,868 |

Each scalar field reads \(8n\) digit bytes and moves \(20D\)
slab and result bytes. Recovery adds \(12D\) residue bytes
and 12,645,856 parity-source bytes across all three. In the
packed control each pair occupies 24 bytes across two fields.
The two conversions and five read/write passes move twelve
pair arrays. Add \(2\cdot9\cdot1024\) repeated pair reads
in the reflected tail and \(16n\) bytes for digit input
and parity. A nonzero shift also reads predecessor digits.

The **37.98637% logical reduction** depends on this schedule.
Fusing packed conversions with width passes could recover
some savings. The table references before compiler reuse
total 390,070,272 scalar words per scalar field and
148,474,880 pairs per packed field. The totals above exclude
these cache-sensitive accesses, constants, status flags,
spills, and host validation. Physical traffic and elapsed
time require device measurements.

## Validation and pending measurement

The CPU replay passed 6,350 arithmetic cases, every frequency
of both physical line lengths on five fields, 18 reduced
chain steps and twelve order or twiddle fault controls. The
final replay used .81 CPU and .84 wall seconds, peak RSS
43,384,832 bytes. A separate CPU harness serialized the
butterflies on four primes and checked direct transforms,
inverse coefficients and sampled cyclic squares. The
[lift replay](prime_norm_window_reciprocal_crt.py) compared
the actual kernel body against Python integers in 4,232 live
and 32 padding cases, including 408 parity reads.

The M4 runtime compiler built all three fields, lift and
reduction pipelines in 1.98 wall and .80 CPU seconds, peak
RSS 191,660,032 bytes. The three transform kernels support
1,024 threads and use 32,768, 24,576 and 32,768 bytes of
threadgroup storage respectively. Full dispatch awaits AC
power. The [driver](prime_norm_window_reciprocal_chain.py)
requires two full-width raw checks, then both GMP endpoints
and the original alternating comparison at fixed shift zero.
Eight synthetic logs passed and 26 malformed logs failed.
Repeat a successful comparison with new data and reversed
order. Price observed mean wall times with the [matched
calendar](prime_norm_window_reciprocal_matched.py).

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_scalar.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_crt.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --scalar --check
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --scalar --save prime_norm_window_reciprocal_scalar.txt
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --scalar --replicate --save prime_norm_window_reciprocal_scalar_repeat.txt
~~~
