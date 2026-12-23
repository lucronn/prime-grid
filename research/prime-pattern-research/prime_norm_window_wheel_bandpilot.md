# A real integer search on the six-coordinate band

## Protocol · December 20, 2026

The [single-band check](prime_norm_window_wheel_sameband.md)
used a list as its witness oracle. Exercise the complete
linear constraints with the locally installed isl 0.27.
The solver receives only the six ranges, affine energy,
interval, rank coefficient and modulus. It must return
an actual integral point or a void result. A parser
error, operation cap or missing witness fails the test.

* Take all 16 and 32 word grids from the earlier complete
  law at \(P=5,J=7,11\) in the weighted basis, selecting
  \(z_0=0,3,7,11\) before inspecting the answers.
  Retrieve every witness by first-difference splitting.
  Compare against all feasible linear tuples and all
  actual sites including aliases. Check that a single
  linear answer is insufficient when its three monomials
  are inconsistent. Exercise a deliberately invalid
  solver request separately. Include all parsing, branch,
  extraction, interval and solver costs for the reader.
* For a width sensitivity use \(U=2^e,\ e=16,32,64,128,
  256,512\), \(R=2,\ V=2U,\ W=2^{e/2}\), five ranks,
  \(J\) the largest integer congruent to one modulo 30
  fitting \(5J\le2^{e-6}\). Use a supplied word
  \(z_0=\lfloor U/7\rfloor\) and first-label origin
  \((T^2+12B-16)/72+B\), \(T=4VW\), with the smallest
  \(B\ge V\) of power-of-two exponent three modulo six.
  Add a planted companion using the same low word,
  \(x_0=\lfloor U/3\rfloor\) and target \(F(x_0,z_0)\).
  Set a fixed radius two in both basis coordinates.
  Compare to direct finite enumeration in the box.
  Charge empty and planted cases separately. This varies
  coefficient width while the box stays small.
* Use one low-priority M4 thread, at most 100,000 isl
  operations per witness request and under two seconds
  of process CPU for the planned replay. Record all
  failures and replays. No GPU, cloud or physical draws.
  Give no production-speed credit for small boxes.

### Extension after the first run

The 16 registered small boxes returned 114 linear
witnesses and four true sites after 743 solver calls.
Test a second exact path using isl's own point visitor,
with the full set parsed once. Use the same complete
boxes in alternating order and the same supplied
larger pairs. Include extraction and all three dependence
checks for both. Compare exact sets and pooled CPU,
including comparisons on the empty and planted groups.
The native visitor has no credited worst-case traversal
bound. Reject on an incomplete list, duplicate, timeout
or incorrect point. Charge any failed trials.

## Result

The native point visitor took **34.557 ms** against
324.140 ms for 743 separate witness searches on the
16 miniature boxes, 89.34% less CPU or 9.38×. Both
methods matched all 114 linear outputs and the four
actual sites. Eight first witnesses had inconsistent
monomials. Six boxes were empty.

The separate width series is a control for the abundance
of witnesses in the first group. For the empty cases
the visitor took **1.07% more** CPU in aggregate. For
the six planted cases it saved 70.96%, or 3.44×.

| Low-word bits | Empty split ms | Empty visit ms | Planted split ms | Planted visit ms |
|---:|---:|---:|---:|---:|
| 16 | 1.374 | 1.267 | 5.490 | 2.166 |
| 32 | 1.276 | 1.419 | 4.428 | 1.090 |
| 64 | 2.512 | 2.351 | 6.754 | 2.253 |
| 128 | 3.770 | 3.936 | 11.104 | 2.513 |
| 256 | 18.249 | 18.352 | 21.791 | 7.149 |
| 512 | 17.619 | 17.954 | 13.611 | 3.177 |
| Total | 44.800 | 45.279 | 63.178 | 18.348 |

Each empty case needed just the initial search. Each
planted case needed ten split calls and had exactly one
site. The plant deliberately fixes the norm at rank zero
and tests the linear reader only. It supplies no prime
or wheel-selection data. Timings use one process-CPU
measurement per method and box in the matched pass.
The first standalone split pass gave 320.225 ms on
the 16 small boxes. Both runs rejected an intentionally
malformed request explicitly.

### Reader and scope

The [program](prime_norm_window_wheel_bandpilot.py)
uses the public C API of isl 0.27 with GMP. It constructs
the affine energy, constrains it to its legal range and
requires the rank-dependent congruence. The separate
oracle consumes a fresh set at every witness call.
The point visitor owns each returned point and the
set remains live until traversal finishes. Both paths
check integer coordinates and all three monomial
identities. Parser and operation-limit errors must
propagate separately from a void point. The reference
enumerates the signed norm and adds the three
independent monomial errors. It is outside timed code,
as is the shared creation of the coefficient tuple.
Both timed paths include converting the coefficients
to text, parsing the set, visiting results and testing
the monomials.

The capped [same-band calculation](prime_norm_window_wheel_sameband.md)
permits at most \(U/16\) linear outputs on the charged
path for \(16U\) potential ordinary panel requests.
The empty-call cost therefore matters. The small
measurements give no evidence of a saving on those
calls. The native visitor would need its own traversal
bound before replacing the witness algorithm in that
calculation. Its physical coefficients would have
millions of bits and its variable ranges would also
grow. The same-band budget still charges every empty query,
guarded proof and independent replay.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_bandpilot.py
~~~

Two M4 runs including the first split-only trial took
1.30 CPU and 1.34 wall seconds, peak RSS 28,327,936
bytes. The [list-oracle replay](prime_norm_window_wheel_sameband.py)
after factoring out the search traversal reproduced all
192 boxes in .12 CPU and .13 wall seconds, peak RSS
22,642,688 bytes. No fitting, accelerator, cloud or
production candidates. Next test whether a cheap exact
empty-box check can reject inputs before a full solver call.
