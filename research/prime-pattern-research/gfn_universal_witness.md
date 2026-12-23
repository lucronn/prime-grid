# One displacement and the complete odd GFN inventory

## Protocol · December 20, 2026

For \(L=2^{22}, B=2^{53}D, N=B^L+1\) over
odd \(77,137,917\le D\le90,999,999\), compare
the [fused scalar set](gfn_fused_scalar.md) with
a sign and a single displacement. The agent
proposed \(1+2B^{L/8}\) or \(1+2B^{L/16}\)
to complete the list. Try keeping \(x=B^{L/8}\)
fixed and changing the coefficient to four on
the exceptional class. Require a proof for every
input and no additional factors or character
assumptions. Check both signs and all exceptional
residues. Reject a witness rule on one disagreement
with the character or a deterministic exact decision.

* Try scalars in order 3, 5, 7, 11, 13 before
  resorting to a rotation. Check the remaining
  positive odd scalars through 15 for extra
  coverage. Count by residue progressions and
  independently on the actual integer list.
  Check the single-displacement exceptions among
  all multiples of three and among multiples of
  15, regardless of which scalar won.
* For small analogues use \(L=8\) and \(16\).
  Force \(x=1\) or zero modulo 257 or 65,537 by
  choosing B in the appropriate class, with
  \(D<2^s\) for the order bound. Use shifts 23
  and 26 and the first 32 eligible odd D per
  case. Compare both signs and both coefficients
  with independent Jacobi and FLINT primality.
  Check the full signed-rotation power against GMP
  on each qualifying positive witness. Include a
  deliberately wrong wrap sign. The cases test
  arithmetic, with no measured prime enrichment.
* Apply the [same 32-bit screen](gfn_bases.cpp)
  to all odd D, changing only the input predicate.
  Cross-check the original raw and surviving counts
  and surviving sum. Validate each rejection by
  direct modular arithmetic. Compare the original
  sample lower bound and a separate random sample
  of surviving rows, seed 20261220445. Keep every
  survivor unlabeled. Report elapsed cost and
  memory. No new deep or cloud work.
* Compare whole-list conditional hit probabilities
  at the upper width using the same independent
  prior, first on the direct classes, then including
  the rotations. Recompute the [one-year ranking
  constraints](gfn_rank_budget.md) for the measured
  inventory at 12 primaries and a single generic
  confirmation. Charge one physical scan on a
  single M4 against the time left. Keep the earlier
  mixed-plan prices unless changed explicitly.
  No device throughput credit for the sparse option.

## A common displacement suffices

Let \(x=B^{L/8}\), so \(N=x^8+1\). For
\(a\in\{2,4\}\), let \(P=a^8+1\), respectively
257 and 65,537, both prime. For \(A=1+ax\),
\(a^8N\equiv P\bmod A\). The multiplier is a
square coprime to A. Both N and P are one modulo
four. Hence the Jacobi symbol satisfies
\[
 (A/N)=(N/A)=(P/A)=(A/P).
\]
If \(P\nmid D\) then \(x=1\bmod P\) since
\(P-1\mid2^{19}\). Thus the required symbols
are \((3/257)=-1\) and \((5/65537)=-1\) by
quadratic reciprocity. If P divides D the symbol
is plus one. Replacing A by \(1-ax\) gives plus
one at two and **minus one at four** when P
does not divide D. The sign follows by replacing
3 and 5 by −1 and −3 respectively. For negative
A use its absolute value in reciprocity, since
\((-1/N)=(-1/P)=1\).

Use scalar three when \(3\nmid D\), as \(N=2\bmod3\).
Otherwise use \(a=2\) unless 257 divides D, then
use four. The sole odd multiple of \(257\cdot65537\)
in the interval is 84,215,045, coprime to three.
This dispatch therefore covers every input.
There are 2,301,359 and 8,989 inputs in the
two rotation classes after three. Restricting
to multiples of 15 gives 460,271 and 1,798.
The original agent proposal used the displacement
\(L/16\) at 65,537. Using four keeps a common
displacement at the cost of a larger correction.
Independent review reproduced the signs and the
exceptional count. Any exact Euler minus one
[proves primality by order](gfn_witness_choice.md).

### Arithmetic test and carry bound

The [driver](gfn_universal_witness.py) checked
512 small instances, including five primes. The
256 applicable positive witnesses matched direct
powers and FLINT on three primes and 253 composites.
All 256 incorrect wrap signs changed the endpoint.
The 256 character exceptions included two primes,
showing that the divisibility branch matters.
The agent also checked 32 small sign cases.

Write R for the signed one-digit shift with
\(R^L=-I\), \(t=L/8\), and split the recovered
unscaled square coefficients into \(u+Bv+B^2w\)
with [centered parts](gfn_fused_scalar.md).
Compute
\[
 z=(I+aR^t)(u+Rv),\quad
 k=\lfloor (z+B/2)/B\rfloor,\quad
 y=z-Bk+Rk+R^2(I+aR^t)w .
\]
Evaluation at B proves the represented product
because subtraction of Bk cancels Rk. The
unscaled split gives \(|w_i|\le2^{20}\). Hence
\(|k_i|\le1+a\) and
\(|y_i|\le B/2+5(2^{20}+1)<B/2+2^{24}+1\).
At output i the wrap tests are \(i<t,t+1,t+2\)
for the three rotated terms, after normalizing
halo indices. The agent's 168 small arrays
covered 27,264 digits, 11,968 corrections beyond
one and a largest magnitude of five. The existing
unit correction alone fails. No physical sparse
kernel has been timed.

## Measured physical inventory

Assign scalars in increasing order, then a rotation
for any remainder. The labels 1 and 9 are squares,
and a negative symbol for 15 requires a negative
one for 3 or 5. Direct Jacobi calculations on all
odd classes modulo 30,030 matched separate scalar
Euler-character lookups on every physical input.
The final internal table code 17 denotes a rotation.
Among the 62,318 raw rotation inputs, 62,075 need
coefficient two and 243 need four.

| First witness | Raw | Surviving 32 bits | Cumulative net prior |
| --- | ---: | ---: | ---: |
| 3 | 4,620,694 | 4,025,755 | .49573208 |
| 5 | 1,848,279 | 1,610,594 | .61668159 |
| 7 | 264,040 | 230,259 | .63140855 |
| 11 | 108,015 | 93,934 | .63725180 |
| 13 | 27,696 | 24,109 | .63873644 |
| Rotation | 62,318 | 54,250 | .64205487 |
| All | 6,931,042 | 6,038,901 | .64205487 |

Only the eligibility predicate changed in a scratch
copy of the existing 44-prime screen. Each of
892,141 rejections was rechecked directly. All
256 sampled survivors passed all 44 independent
GMP checks. The original surviving D sum matched
338,440,975,065,647, with total 507,684,674,880,095.
The five class exceeds its earlier one-sided pilot
lower count by 50,555. No survivor has a primality
label from this pass.

SHA-256 of the little-endian 32-bit first-mark
array and of the sorted survivor sample respectively

~~~text
a61049757dd90d8001ba7001c7b05ebadf70dc352fe64fe4e86a49410bf35437
ac94979187f4d1ba52b62ca1b896f4d3b72b73d0252371df75c227179e2faebe
~~~

### Effect on discovery odds

Assume the original independent rate
\(p=1.781072417990198\cdot32/333192839\)
for each 32-bit survivor. Testing every survivor
would give .64405697 gross, .64205487 after
the single execution debit. The extra rotations
contribute just .33184 percentage points of
whole-list hit probability above the scalar list.
There is ample supply for the 320,000 shallow
additions using five alone. The deep counts,
rate prior and execution risks remain open.

The optimistic [12-test budget](gfn_rank_budget.md)
with one generic confirmation leaves 97,399.27 s
before scanning. Charging this entire M4 run
serially leaves 97,382.26 s or .01405 s per raw D
for ranking and any further costs. That capacity
assumes the original test rates for all chosen
inputs. For 50% net the selector must find a hit
in 77.94% of nonempty lists and at least 61.36%
of lists with a unique prime. It needs 244,562×
the hit probability of a random 12, or 339,637×
their cumulative log-failure magnitude. The
information bound is 8.676 bits on average. The
larger list supplies no such predictor. Retain
the 145,261.22-year reference and 144,835.20-year
extension sensitivity for the matched mixed plans.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_universal_witness.py
~~~

The complete invocation used 16.49 CPU and 17.01
wall seconds on a low-priority M4 thread, peak
RSS 156,811,264 bytes. The build, screen and
direct rejection checks took 16.06 s of that.
No accelerator or cloud test. Next price capping
the intermediate survivor count before expensive
screening using a nested-count shortage bound.
