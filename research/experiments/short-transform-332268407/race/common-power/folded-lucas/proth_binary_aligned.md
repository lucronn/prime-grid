# A binary prime screen with numerator one

For every label in the [binary family](proth_binary_phase.md), read 64 bits
of \(1/(qn)\) at one common offset. One multiply-high, an increment and
a modular product convert the bits to a common target. Every prime passes.
For one shared random 64-bit prime \(q\), the chance of **any** composite
pass on all 8,994,752 labels is below **0.06324%**. The estimate uses
integer divisibility and holds independently of any prime-density model.

[Replay](proth_binary_aligned.py) · [Input generation](proth_binary_phase.cpp)

## The unit numerator

Write \(F=2^E+1\) as in the binary family. Every prime label divides
\(F\), and every composite label is coprime to \(F\). Choose \(q\)
uniformly among primes in \([2^{63},2^{64})\). Reject \(q\mid n\)
immediately. The order proof gives \(q\nmid F\).
With \(L=2^{64}\), compute
\[
 X=\left\lfloor L\left\{2^E/(qn)\right\}\right\rfloor,\qquad
 Z=1+\left\lfloor qX/L\right\rfloor.
\]
Keep the label for proof when \(Zn\equiv F\bmod q\).

Write \(2^E=Jn+r\) with \(0<r<n\), and \(j=[J]_q\).
Then \(0\le j+r/n-qX/L<q/L<1\), so \(Z=j\) or \(j+1\).
At a prime, \(r=n-1\) and \(1/n<1/L\le 1-q/L\).
This forces \(Z=j+1\), which passes.

At a composite, both \(r+1\) and \(n-1-r\) are strictly positive
and less than \(n\). Neither depends on \(q\). A pass implies
\[
 q\mid r+1\quad\text{or}\quad q\mid n-1-r.
\]
Each integer has at most \(H=\lfloor332192882/63\rfloor=5272902\)
prime divisors from the interval. Its [prime population](proth_floor_window.md)
exceeds \(P=1.5\cdot10^{17}\). A union bound gives \(2KH/P\)
for any false pass among \(K\) labels. This is at most
0.00042183216 for six million or 0.00063237927747072 for the full set.
An exact base-\(q\) digit \(j=\lfloor q\{2^E/(qn)\}\rfloor\)
instead permits setting \(Z=j+1\) always and halves the bound.

## A common raw 32-bit block

To use a smaller block, sample a shared \(k\) uniformly from \(1,\ldots,q-1\)
and an independent shared threshold \(a\) uniformly from \(0,\ldots,q-1\).
At each surviving label let \(v=[kn]_q\) and take \(t=v\) if \(v\le a\),
otherwise \(t=v-q\). Compare
\[
 \left\lfloor 2^{32}\{t2^E/(qn)\}\right\rfloor
 \quad\text{with}\quad
 \left\lfloor 2^{32}[kF]_q/q\right\rfloor .
\]
For a negative numerator complement the positive word bitwise. The
fraction has a nonzero odd denominator after reduction since \(q\nmid t\),
so the complement is exact. At primes, \(tF/n\equiv kF\bmod q\).
The correction \(-t/(qn)\) has magnitude below \(1/n<1/(2^{32}q)\),
smaller than the distance to either boundary.

At a fixed surviving label \(v\) is uniform on the nonzero residues.
For \(1\le j<q\), each sign of \(t=\pm j\) occurs for exactly \(q-j\)
of the \(q(q-1)\) draws. This reproduces the difference distribution
in the [triangular estimate](proth_binary_phase.md). Its necessary
distance condition is even in \(t\), so the expected number of false
passes is below 0.008186 per six million. The signed input fits in
one 64-bit magnitude and a sign.

## What was evaluated

For \(m=8,x=1\), the labels 3329 and 11521 give a prime and a
composite with common exponent 37440. Literal shifts and integer
division for the unit test at this exponent and its fivefold multiple
gave 104 prime passes, 99 composite rejections and three false passes
using widths 3 through 8. Two passes used the successor and one the
floor. The signed three-bit test had 1,386 prime passes, 1,068
composite rejections and 318 false passes. A separate enumeration
of ordered residue pairs on the original exponent at four bits gave
49,162 prime passes including 24,581 negative numerators.

At full scale the replay built the least CRT representative \(x\)
and \(R\), with 41,096,441 and 816,504 bits respectively. For the
fixed illustrative draw \(q=12595762810509136963\),
\(k=4272285900443374790\), \(a=3141592653589793238\) it computed
\[
 \begin{aligned}
  2^m xW\bmod q&=1563117583373224888,\\
  E\bmod(q-1)&=50196749415556326,\\
  F\bmod q&=5107598217255761148,\\
  \lfloor2^{32}[kF]_q/q\rfloor&=3574173621 .
 \end{aligned}
\]
The native loop computed all 8,994,752 values of \(n\bmod q\), verified
each against the norm equation, and generated all signed inputs.
There were 6,751,498 negative signs and zero \(q\mid n\) exclusions.
The sum of magnitudes modulo \(2^{64}\) was 2941745623480471807.
Python independently verified label six million at \(-1323278716608348943\).
Preparation and enumeration used 4.784 and 1.269 CPU seconds on the
second run, excluding compilation and the small controls.

The full run computed inputs and shared targets. The costly distant
digits \(X\) remain unresolved. The ordinary reference computes
\(2^E\bmod qn\) for each label. The common target alone supplies
no evidence of a prime. A surviving label still requires the
individual binary proof and independent verification.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B -u proth_binary_aligned.py
~~~
