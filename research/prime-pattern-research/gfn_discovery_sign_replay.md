# Independent host replay of the low-31-bit full-power tag

## Protocol before drawing the four windows · December 21, 2026

Test whether the [full exponent truncation](gfn_discovery_sign_tag.md#host-timing-protocol-after-the-traffic-check)
retains a CPU gain when seed multiplication is cheaper. Use
the [wide graph](gfn_complete_screen.md#a-fixed-width-inverse-for-products-over-300-bits)
with 314 starting ladders and 13,905 modular products in both
arms. Fixed product count is the reason to choose this graph.
Its prior incremental host timing gain was not replicated.
Compare the original affine 31-bit tag (A) with the least
significant 31 bits of each canonical Montgomery key (B).
Keep full powers on both sides, including the negative right
orientation. Use the same right insertion, bucket count,
chain layout, mask, inverse Euler gate, complete search, order,
direct power confirmations and output accounting.

* Use Python 3.12 Random(202612219873), widths 75, 77, 81 and
  82 in order. These widths are disjoint from the 73, 74,
  79, 80, 83 and 84-bit host windows used for the first test.
  Take 8,192 consecutive k from each chosen block. Draw the
  initial block number uniformly with randrange from
  \(2^{b-25}/8192\) to \(2^{b-24}/8192\) exclusive for width b.
  Include every k, composite and prime. No other timings,
  windows or exclusions.
* Independently regenerate mask bits with unsplit residue
  classes and Euler passes by integer powers. At both endpoints
  of every pass list compare all 4,800 Montgomery residues with
  direct Python powers. On all passes require the complete hit
  list, with multiplicity, to match a separate sorted join
  on full keys. Plant two genuine hits at the first pass of
  each block, using opposite bases, and a false truncation
  match differing by \(2^{31}\) from a canonical right key.
  Require that the false hit prompts a confirmation and fails.
  Force capacity-one overflow, discard it and verify recovery.
* On one low-priority M4 thread with Apple Clang C++17 -O3,
  time each complete block from mask initialization through
  output storage. Keep reference checks outside timing. Warm
  each arm once per window. For each even-indexed window use
  initial arms A B B A for the four paired rounds, reversing
  that order for the odd-indexed windows. The other arm follows
  immediately within each pair. Require at least 2% lower total
  time, 11 of 16 paired wins, a positive saving in each of
  the two width pairs (75/77 and 81/82) and after deleting
  any single window or round. Keep failures and report both
  ratios and absolute times. Separate setup and audit costs.
  These paired repetitions are correlated on one machine.
* This is a join benchmark. No new target candidates or labels,
  holdout band of the factor census, cloud allocation or GPU.
  Retain all discovery and proof charges pending matched device
  throughput and a production collision-cost argument.

## Result · December 21, 2026

The truncation passed all prespecified timing and correctness
checks in the first run. Across 16 pairs A took 0.697856040 s
and B took 0.654321583 s. B saved **6.2383%** (1.06653×),
or 2.721 ms per complete 8,192-position screen. B won all 16
pairs. Savings were 5.468% on widths 75/77 and 7.130% on 81/82.

| Bits | First k | Unstruck | Passes | A seconds | B seconds | Saving |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 75 | 1484005172682752 | 1,012 | 319 | 0.175965334 | 0.167225708 | 4.967% |
| 77 | 8505518516748288 | 1,057 | 349 | 0.198443416 | 0.186711541 | 5.912% |
| 81 | 82072103033618432 | 1,076 | 317 | 0.176514040 | 0.160467709 | 9.091% |
| 82 | 261745066371031040 | 1,052 | 277 | 0.146933250 | 0.139916625 | 4.775% |

| Round | A seconds | B seconds | Saving |
| ---: | ---: | ---: | ---: |
| 1 | 0.196244709 | 0.178712751 | 8.934% |
| 2 | 0.167851707 | 0.158520458 | 5.559% |
| 3 | 0.166946375 | 0.158609083 | 4.994% |
| 4 | 0.166813249 | 0.158479291 | 4.996% |

Deleting a single window left a 5.273–6.667% saving. Deleting
a single round left 5.184–6.630%. These ranges measure
sensitivity to the sample. The trials shared the same machine,
code and four windows. The large first round supplied some of
the measured gain.

The unsplit masks and independent Euler calculation agreed at
all 32,768 positions, with 4,197 unstruck and 1,262 passes.
The eight endpoints matched all 38,400 direct residues. Across
one sweep A traversed 3,549,361 links and made 3 confirmations.
B traversed 3,548,647 and made 5. Every sorted join agreed,
with zero natural hits. In each planted row A made two checks
and B made three. Both retained exactly two hits, discarded
the incomplete capacity-one output and recovered both on replay.
The B probe specifically visited the planted false pair (2,0)
and rejected it by the direct power test. Matching tags are
necessary for matching canonical keys. Retaining every linked
entry and checking the input values handles extra matches.
These sparse observations give little information on rare
high-collision windows.

[Python driver](gfn_discovery_sign_replay.py) and
[C++ replay](gfn_discovery_sign_replay.cpp) reuse the same wide
graph and linked probe as the existing complete screen. The
Python driver emits SHA-256 digests of the little-endian pass
lists and endpoint keys for each width. The independent elements
are the new widths and schedule, mask and power oracles, sorted
join and planted controls. The shared arithmetic and host limit
the scope of the replication.

Run from the project root, with assertions enabled, on Apple
M4 and Apple Clang 21.0.0. The single-threaded run used 3.44 s
user and 0.14 s system, 3.81 s elapsed and 124,780,544 bytes
maximum RSS. Shared setup took 0.638 s, reference fixture
generation 0.100 s, compilation 0.612 s, warmup 0.328 s and
native verification 0.377 s. No training, inference, device
time or prime tests of target candidates were used. Both arms
charge the same setup with no extra tag table for B.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 \
  python -B -u gfn_discovery_sign_replay.py
~~~

Discovery odds, testing, proof and replay costs retain 1×
credit. The next test is a matched device comparison including
collision tails, fallback cost and full output handling. This
host timing measures a factor-screen stage only.
