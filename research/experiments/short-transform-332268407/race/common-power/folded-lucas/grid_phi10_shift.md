# Can a fixed 49-bit shift make the prime search fast enough?

Two independent sieves eliminated **3,601,347 candidates** and agreed on all **8,398,166 unresolved positions** through \(2^{35}\). The order proof now covers every even base below \(2^{84}\) at the target exponent, including multiples of three. The certificate verifier can replace one large gcd with a comparison against zero.

At this depth, searching this family alone projects to **3,695,513 tests** for a 50% chance of discovery under the independent rough-number model. A year allows 8.53 seconds per test. The earlier T4 profile spends 16.26 days on the transforms for one test even if all carry costs are removed. This rules out reaching the goal by optimizing just the carry at that transform speed.

## Two patterns with exact uses

Let \(M=2^{20},\ B=2^{49}d,\ X=B^M,\ N=\Phi_{10}(X)=X^4-X^3+X^2-X+1\). Take \(1,234,208,654\le d\le1,267,207,312\). These limits keep the radix between \(912987^4\) and the smallest base in the [older four-input list](../../phi10/uniform.md). Only the upper endpoint overlaps that list. The [newer four-input list](grid_phi10_supply.md) has \(v_2(B)\le27\) and is disjoint. The new interval gives 100,000,002 through 100,048,065 digits.

**A periodic condition picks a fixed first witness.** Keep exactly \(d=3,5,6,8\bmod11\). These give \(X=4,3,3,4\bmod11\), respectively, so that \(N=7,6,6,7\bmod11\). Since \(N=1\bmod4\), reciprocity gives \((11/N)=-1\). On a row-major map of d with the Prime Grid width of 32,767, moving down one row and right two columns preserves this condition because \(32767+2\) is divisible by 11. This describes a layout of the multipliers. The installed viewer plots ordinary primes. Other classes of d can also give primes with a different first witness.

**Four geometric progressions cover all trial strikes for each q.** Every possible prime divisor q must be 1 modulo \(10M\) by the order of B. The exceptions 2 and 5 are ruled out directly. There are 343 eligible trial primes through \(2^{35}\). The smallest, 104,857,601, exceeds the entire interval width. For each q choose g of order \(10M\) and generate

\[
 d=2^{-49} g^{a+10j}\pmod q,\qquad
 a\in\{1,3,7,9\},\quad 0\le j<M .
\]

The exponents are exactly the units modulo \(10M\). For each a, negating the first half supplies the second half. Each residue strikes at most one position. The implementation checks every strike by an independent power and polynomial evaluation. The second implementation uses independent roots of order \(2M\) and 5, a rectangular table of powers, and a separate reduction method. Both found 4,252,949 divisor incidences. The two C++ programs took 3.11 and 3.14 CPU seconds on separate low-priority runs. [Primary sieve](grid_phi10_shift.cpp) · [Independent sieve](grid_phi10_shift_check.cpp) · [Driver and direct sample](grid_phi10_shift.py)

| Multiplier d | In starting set | Unresolved |
|---|---:|---:|
| Odd, coprime to 3 | 3,999,838 | 2,799,561 |
| Odd, multiple of 3 | 1,999,918 | 1,400,451 |
| Even, coprime to 3 | 3,999,839 | 2,798,395 |
| Even, multiple of 3 | 1,999,918 | 1,399,759 |
| Total | 11,999,513 | 8,398,166 |

The [mask](grid_phi10_shift35.bits) starts at the lower endpoint, one bit per integer d in increasing order, least significant bit first. Unselected and eliminated positions are clear. Its 4,124,833 bytes have SHA-256 digest 05b2987cda82c52a9da74ad2d688ba64f77e86340e8e92464a6f5ea2cd7a04be. The driver independently checked 1,200 positions. A separate perfect-power check found three cubes among the starting bases, all struck already. For \(B=A^p\) with p prime to 10, \(\Phi_{10}(A^M)\) divides N.

## Proof and arithmetic checks

The [updated descent](../../phi10/uniform.md) shows that **one** prime divisor congruent to 1 modulo X suffices. A proper such divisor would give a pair with both members 1 modulo X, which the descent rules out. The proof now handles \(3\mid B\) by removing the single factor of three from \(t^2+t+1\) when present and checking the remaining cases modulo 8 or 32. This adds 2,800,210 surviving multiples of three to the proof's scope in the combined odd and even rows.

For a supplied witness w let \(R=\operatorname{rad}(B)\) and \(H=w^{X/R}\bmod N\). Check \(H^{R/2}=-1\bmod N\) and

\[
 \prod_{p\mid R,\ p\ \mathrm{odd\ prime}}\left(1+H^{R/(2p)}\right)\ne0\bmod N .
\]

Some prime power dividing N sees a nonzero product. At its underlying prime the sign forces the full 2-part, and the uniqueness of lifting the root −1 of \(T^p+1\) excludes each missing odd component. The [verifier](../../phi10/uniform.py) uses the comparison only inside the proved ranges. For example, outside them 19 has order 6 modulo 7 but order 2 modulo 5. The sign and nonzero product both pass modulo 35 for order 6.

The smaller range \(M=16,\ 16\mid B,\ B<2^{34}\) has its own descent argument in the same proof. The code independently checked 640 examples against FLINT and certified all seven primes, four on retry. Five additional FLINT-confirmed primes with \(3\mid B\) passed, two with a second witness. The ordinary sign test with base 11 still requires the initial power. [Proof controls](../../phi10/check_uniform.py) · [Reduced certificates](grid_phi10_step.py)

The [new splitter](grid_phi10_shift49.h) reconstructs the signed coefficient in columns starting at bits 0, 25, 49, 74, 98 and 125. It biases the scaled coefficient before division. For \(n=r2^k+x\), \(r<d\), \(0\le x<2^k,\ k\le28\), the quotient estimate uses the high word of a 32-by-32-bit product with \(\lfloor2^{62}/d\rfloor\). Its downward error before truncation is below \(2^{30}/d+d2^{k-62}<0.944\), so one correction suffices. Five divisions give the two centered digits and the high carry. Python exact arithmetic checked 9,984 signed splits and 8,704 targeted divisions with 4,096 corrections. [Bounds and replay](grid_phi10_shift49_check.py)

At the lower endpoint the shift-specific reconstruction matched the general path on all 4,194,304 coefficients of a full-width structured square times 11. The host driver also checked all 25,165,824 final field words and the integer carry equations, plus 112,128 output words on shorter inputs using four fixed-shift bases. The shift-specific path ran alongside the original host path for comparison. It has no measured GPU rate. [Host integration](grid_phi10_step.cpp)

## How much work is left?

The uniform local model predicts 8,400,791 survivors through the sieve cutoff. Only the counts through that cutoff have been measured. With \(u=35e^\gamma/\log_2 N\) for the largest input, the independent model gives \(1-(1-u)^{8398166}=79.30\%\) over the entire list. A 50% chance requires 3,695,513 inputs, allowing **25.68 ns per step** at 332,352,478 steps per input in 365 days.

| Comparison for this family alone | Average step | T4-years for 50% |
|---|---:|---:|
| Earlier compressed T4 timings with the longest possible plain suffix | 5.187 ms | 202,019 |
| Earlier profiled forward, middle and inverse passes alone | 4.228 ms | 164,670 |
| Cost matching Mersennes with the same rough-number model | 4.031 ms | 156,987 |

The first two rows transfer a [different GPU implementation's measurements](../../phi10/cuda/summary.json). They omit proof, verification, setup, failures and other search overhead. The [earlier 44-bit family](grid_phi10_supply.md) needs fewer tests. The remaining research question is how to remove or share the long first power across inputs.

## Offline replay

Run from this directory with assertions enabled and the existing cached packages and Homebrew GMP. The default driver compares the recorded mask.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_shift.py
rtk proxy nice -n 19 python3 -B - <<'PY'
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
with TemporaryDirectory() as tmp:
    path = Path(tmp)/'check'
    run(['rtk','proxy','clang++','-std=c++17','-O3','-Wall','-Wextra','-Werror','grid_phi10_shift_check.cpp','-o',path],check=True)
    run(['rtk','proxy',path,'grid_phi10_shift35.bits'],check=True)
PY
rtk proxy nice -n 19 python3 -B grid_phi10_shift49_check.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u ../../phi10/check_uniform.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_step.py
~~~
