# What can a lookahead scalar save on the mixed power?

## Protocol · December 21, 2026

Encode the exact binary state x by \(s x\bmod N\) before
each squaring. The scalar is an arbitrary unit chosen
from known exponent bits and position. Keep the original
number of squarings and both protected endpoints. The
[earlier recoder](gfn_recode.md) optimizes a whole chunk.
Can a cheap bounded-window rule get similar savings?

* For a scalar chosen only from unread bits, predict an
  invertible map from input words to the Jacobi signs
  of the correction multipliers. Check arbitrary scalars
  on primes, composites and nonunit starts. For available
  corrections 1, 3 and 27, require a proof about every
  bit string. Include a modulus where the sign assumption
  fails and a counterexample when unrestricted past
  information is allowed.
* Allow one already read bit and up to 24 unread bits.
  Predict that on physical inputs the only changes are
  disjoint 11 to 03 substitutions in the exponents of
  three. Prove the statement starting from modular
  equivalence. Check all short binary words and their
  nonoverlapping substitutions through length ten,
  including the active and switch counts. Test a larger
  recoding with two past bits to probe sharpness. Also
  test the expected cost for uniform independent bits
  by enumeration of small lookup tables.
* Use leading mixed chunks six through nine in each of
  the eight endpoint bases of the shift-four and shift-one
  rectangles, after the first five in the earlier study.
  Check the exponent extraction against a complete smaller
  power and the known leading prefixes. For lookahead
  2, 4, 8 and 10, bound the equal-weight cost saving of
  **every** lookup table used at all interior positions
  of a given base, allowing different tables by base
  and granting free last-window choices. Reject the
  earlier 15% combined target if the upper bound is
  smaller. Check a rule that consumes the last pair of
  each run, keeping both outside digits unchanged.
  The measured counters are timing proxies, with no
  device or time credit. No prime labels enter the test.

### Additional actual-word test before examining coverage

The all-words hypothesis can be removed for a stationary
unread-only table when the observed chunks themselves
contain every word of length \(h+1\) at interior steps.
Test h=1 through 10 separately on the zones of each
physical base above. Predict that h=6 works at all
sixteen bases. A missing window invalidates this particular
proof at that horizon. Retain each individual cutoff.

## Unread bits alone

Write \(N=B^L+1\) on the [shift-four](gfn_shift_four.md)
or [shift-one](gfn_disjoint_grid.md) list. Since
\(N=17\bmod24\), the Jacobi symbol of 3 is −1 even
at composites. For each binary word \(b_1,\ldots,b_n\)
define the state after i bits by
\[
 x_i=3^{b_i}x_{i-1}^2,\qquad
 y_i=s_i x_i,\qquad y_i=m_i y_{i-1}^2\pmod N.
\]
Exact scalar conjugation uses units \(s_i\) and
\[
                 m_i=3^{b_i}s_i/s_{i-1}^2 .
\]
This identity works for any initial residue, including
nonunits. Demand \(s_0=s_n=1\) at protected boundaries.
Write j for the bit indicating a negative Jacobi symbol.
Then \(j(m_i)=b_i\mathbin{\rm XOR}j(s_i)\).

When \(s_i\) depends on position and only the unread
tail \(b_{i+1},\ldots,b_n\), this is a permutation
on n-bit words. Recover the input from the rightmost
position backwards. Thus independent fair input bits
give independent fair signs. For **any** unit coefficients,
expected nonidentity count is at least \(n/2\) and
expected multiplier changes at least \((n-1)/2\).
The original binary schedule attains both. No bit model
for actual powers follows from this argument.

For the [proposed third multiplier](gfn_recode.md)
with alphabet \(\{1,3,27\}\), an exact family-wide
rule using unread bits alone must leave every word
unchanged. Assume \(s_{i-1}=1\) for every word.
With the same unread tail after i, the two choices
of \(b_i\) give \(s_i\) and \(3s_i\). Only 1 and
3 are in that ratio, forcing \(s_i=1\). Induct
from the protected start. This conclusion permits
position-dependent rules and arbitrary lookahead.
It requires both choices for each tail.

### Rigidity on the physical words themselves

Now let a common table \(s(u)\) use just the next
h unread bits, fixed at interior positions of a
given base. Suppose every word of length \(h+1\)
occurs on an edge between such positions. Take u of
length \(h-1\), and bits b and z. Then
\[
          m(buz)=3^b s(uz)/s(bu)^2 .
\]
For each z, the two b choices have opposite signs.
The ratio \(m(1uz)/m(0uz)=3s(0u)^2/s(1u)^2\)
is independent of z. It determines the ordered pair
uniquely, since \(3,27,1/3,1/27\) are distinct
modulo N. Hence \(s(u0)=s(u1)\). Drop the final
bit and repeat. The resulting constant s allows
both \(1/s\) and \(3/s\), forcing \(s=1\).
This proof applies even to a table chosen after
inspecting the actual tested words. If 01 is
missing with h=1, the local assignment \(s(0)=1/3\),
\(s(1)=1\) gives the allowed multipliers 3, 1, 3
on 00, 10, 11. The missing edge would require 9.

## One consumed bit plus lookahead

Allow \(s_i\) to use \(b_i\) as well as up to 24
unread bits and position. Require a single exact
rule for every word at fixed N and length, with
both protected boundaries. Then the only possible
changes using 1, 3 and 27 are **disjoint replacements
of 11 by 03** in the exponents of three.

First recover integer equivalence from modular
equivalence. Let \(m_i=3^{d_i}\), \(d_i\in\{0,1,3\}\),
and use E and D for the ordinary and recoded integers
read in radix two. Flip input bit k. Only edges k−24
through k+1 can change, clipped to the word. The
entering and leaving scalars of this interval agree
between both inputs. Horner composition therefore gives
equal powers of three for the two local differences
\(D_{\rm loc}-E_{\rm loc}\) modulo N. These local
differences can differ by at most
\[
                    3(2^{26}-1)+2.
\]
The flipped bit is at most one position from the
right end of the local interval. The power of three
at this upper bound is below \(10^{99\,999\,999}\)
by \(3^{25}<10^{12}\). The two local differences
must agree as integers. This argument avoids division
of an exponent by a power of two modulo an unknown
order. The full difference \(D-E\) is invariant
under each input flip, so it is a constant.

This constant is nonnegative by the all-zero input.
If positive, the resulting interval of \(2^n\)
consecutive D values would contain a positive multiple
of \(2^n\). But the only even digit is zero. Successive
division by two would force every digit of that word
to be zero. Thus \(D=E\) for all words.

Write \(t_i=E_i-D_i\) for the deficit on the first i
bits. With r bits remaining, \(2^r t_i\) equals the
recoded suffix value minus the original suffix value.
Thus \(-1<t_i<3\), and \(s_i=3^{-t_i}\) uniquely
determines \(t_i\). Set all bits before \(b_i\) to
zero, preserving this scalar. Nonnegative digits now
give \(t_i\le b_i\). The transition equation is
\[
                d_i=2t_{i-1}+b_i-t_i .
\]
A deficit of one can start only at a one, with digit
zero. Its successor must be a one with digit three,
since two is forbidden and the next deficit is at
most the next bit. This proves the classification.
Two consumed bits already allow more. Replace 101
by 013 on a fixed three-position subblock, leaving
other words alone. The intermediate deficits 1,1
use at most two past and two future bits. On 01010
the result 00130 drops the switch count from four
to three.

### Switching cost

Hold the first and last digits fixed as in the earlier
optimization. Write \(c_i=t_i\) for a substitution start
and put zero outside the chunk. For the number S of
changes between consecutive multipliers the exact
difference is
\[
 S_{\rm new}-S_{\rm old}
    =\sum_i c_i\big(2b_{i-1}+b_{i+2}-c_{i+2}\big)
    \ge0 .
\]
The incoming edge to a start changes by \(2b_{i-1}-1\),
the internal 03 edge adds one, and the exit adds one
when followed by an unpaired one. A following start
counts its own incoming edge. Each pair removes one
nonidentity multiplier. For independent fair inputs
\(c_i\) is independent of \(b_{i-1}\). Thus the
expected change in the sum of switches and nonidentity
count is \(\sum_i E[c_i(b_{i+2}-c_{i+2})]\ge0\).
Equality is possible, for example by selecting only
the last pair of each run, using the pattern 110.

For actual words, group eligible positions by the
next h bits. The table may have a separate choice per
base. For each group let \(n_0,n_1\) count preceding
bits 0 and 1 at occurrences of 11. Even with hindsight
the combined saving is at most
\(\sum (n_0-n_1)_+\), plus every possible gain at the
short trailing windows. This drops the nonnegative
exit cost and relaxes disjointness. It assumes an
interior table common across positions for that base,
with the all-words correctness guarantee above.
The switch inequality alone allows position dependence.

## Measurements and limits

The [checker](gfn_prefix_conjugacy.py) verified all
4,088 arbitrary-scalar paths on four moduli including
nonunits. At 13 the Jacobi condition fails and the
binary multipliers both have positive sign. Substitution
of 03 for 11 also gives the same signs as 01, showing
why the sign permutation needs unread-only state.
Direct enumeration of 65,792 modular tables modulo
17 at h=1,2 retained only the identity at each size.
All 6,726 protected pair paths through length ten
matched the switch formula. Among 41 legal four-bit
tables, 16 tied on the uniform eight-bit cost and
the rest lost.

At the physical exponent \(2^{23}\) the new panels
use 50,688 mixed steps per family. Leading power
intervals reproduced the earlier five-chunk hashes
and all sixteen leading strings matched complete
small powers at exponent 1,024. Maximum complete
unread horizons per endpoint and SHA-256 of the new
ASCII bits in endpoint order are

~~~text
shift four  8 8 8 8 9 8 8 8
0d708e5e20e14ad1c9a5e00a58d5cab87a5d48f7036a645d39123ad9fe19db95
shift one   8 8 8 9 8 9 8 8
9648aefc13b02bcd3f3cf51fab619c86fafdbc45de2e3097bf74fb429ed6fa0c
~~~

| Shift | Rule | Nonidentity | Switches | Sum |
| ---: | --- | ---: | ---: | ---: |
| 4 | Binary | 25,214 | 25,291 | 50,505 |
| 4 | Last pair | 18,917 | 31,567 | 50,484 |
| 1 | Binary | 25,205 | 25,256 | 50,461 |
| 1 | Last pair | 18,895 | 31,444 | 50,339 |

| Shift | h=2 upper saving | h=4 | h=8 | h=10 |
| ---: | ---: | ---: | ---: | ---: |
| 4 | .387% | .798% | 2.824% | 5.473% |
| 1 | .438% | .734% | 2.888% | 5.450% |

Percentages rounded up. Every upper bound misses
15%. The raw counters do not supply a transferable
time model, as the [two T4 trials](gfn_recode.md#the-timing-model-fails)
showed. Every full-width square remains, 27 needs
its own carry and validation, and a winning proof
still requires independent replay. Preserve the
[111,472.349 T4-year conditional estimate](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
for roughly 50% odds at the same supply, timing,
higher-lift and fault assumptions. This calculation
adds 0% saving and no candidate exclusions. The
next arithmetic test would need a cheaper kernel at
the same multiplier or a genuine reduction in square
count. A fixed scalar chosen with access to the
entire past lies outside the local-state result.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_conjugacy.py
~~~

The full replay used .94 CPU / .97 wall seconds on
one low-priority M4 thread. The first pass before the
coverage check used .84 CPU / .87 wall. Peak RSS
72,712,192 bytes. No GPU, cloud or full primary test.
