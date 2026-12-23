# Ordinary 16M square with midpoint rounding

The [independent replay](prime_norm_window_reciprocal_sixteenrisk.py) covers
a single fixed random table reused at each step. This calculation rounds
the **completed signed digits** from the [local fold](prime_norm_window_reciprocal_sixteenfold.py).
A kernel rounding an earlier intermediate needs its own floor interval.

Take \(m=8{,}304{,}820\) ordinary digits, \(B=2^{40}\), a signed top
digit and \(D=2^{24}>2m+1\). The products below use the largest distinct
primes \(p\equiv1\bmod D\) in the specified widths. Trial division
found 10 narrow primes below \(2^{31}\) and 14 wide primes between
\(2^{31}\) and \(2^{32}\). Their three largest entries respectively
are 2,130,706,433, 2,113,929,217, 2,013,265,921 and 4,194,304,001,
4,076,863,489, 3,942,645,761. Write \(Q\) for the product of three.
Centered lifting uses radius \(Q/2\). Squaring gives the parity of
each coefficient directly from the recoded diagonal, permitting radius
\(Q\) if the implementation uses that additional bit.

## Threshold comparisons

Entries are the first bits per position in the sweep from 1 through 13
that meet each stated bound. The first column of results assumes
table-independent signed inputs. The next two allow prior applications
of the same table to influence the signed digits.

| Wide fields | Lift | Fixed \(h\ge125\) | Broad \(h\ge125\) | Spaced \(h\ge125\) | Spaced queue risk below \(10^{-8}\), bits | Log10 bound at those bits |
|---:|---|---:|---:|---:|---:|---:|
| 0 | centered or parity | — | — | — | — | — |
| 1 | centered | — | — | — | — | — |
| 1 | parity | — | — | — | 10 | −15.64 |
| 2 | centered | — | — | — | 10 | −12.57 |
| 2 | parity | 4 | 9 | 8 | 7 | −16.37 |
| 3 | centered | 4 | 9 | 8 | 8 | −57.67 |
| 3 | parity | 3 | 7 | 6 | 6 | −82.20 |

For \(10^{-8}\) the replay uses a sufficient rational test
\(h>31\cdot2.303\). Each failed row records the limit of this bound.
These are arithmetic range calculations only. Candidate odds, device
timings and the cost of carrying a completed digit across a boundary
require separate evidence.

## First possible error under reuse

Assume a fixed queue independent of the midpoint table. Each true
residue is fixed by its modular trajectory up to the first range
error. The unrecoded row has digits
\(-B/2-1\le d_i\le B/2\) and top \(t\in[-128,127]\).
Its possible integer values span less than
\((255+(B+2)/(B-1))B^m<257B^m\).
Since the positive reciprocal modulus exceeds \(256B^m\),
each true residue has at most two integer representatives. For each
such integer fix its unsigned low digits \(a_i\), keeping the signed
quotient above them. Unsigned normalization gives
\[
 d_i=a_i+B e_i-e_{i-1},\qquad e_{-1}=0,\quad e_i\in\{-1,0\}.
\]
The carry choices may depend on the table.

Use independent uniform \(k\)-bit \(T_i\) across positions, and reuse
\(\theta_i=(T_i+1/2)/2^k\). Put \(q_i=\lfloor d_i/B+\theta_i\rfloor\)
with \(q_{-1}=0\). Emit \(x_i=d_i-Bq_i+q_{i-1}\) and top \(t+q_{m-1}\).
The integer value telescopes exactly. Writing \(\alpha_i=a_i/B\),
\[
 h_i=q_i-e_i=\lfloor\alpha_i+\theta_i-e_{i-1}/B\rfloor\in\{0,1\},
 \qquad x_i/B=\alpha_i-h_i+h_{i-1}/B .
\]

The broad interval allows either predecessor carry. A sharper interval
comes from the fixed preceding unsigned digit. The carry \(e_{i-1}\)
can vary only for \(a_{i-1}\in[B/2-2,B/2]\) by the digit bounds.
A change of floor also needs \(a_i=B-B\theta_i-1\) for some midpoint.
The latter possibilities miss \([B/2-2,B/2]\) since
\(B/2^{k+1}\ge2\). Thus positions **capable** of ambiguity are
nonadjacent. The first digit has a fixed predecessor. In all,
at most \(m/2\) positions need two possible floors. The replay
exhausts these one-step intervals on bases 16, 32 and 64.

## Pair moments and tail

Let \(\epsilon=2^{-k-1}\), \(b=\epsilon+1/B\) and
\(\nu=1/4+b^2\). For the interval of possible \(\alpha_i-h_i\)
write \(Z_i\) for its midpoint, \(R_i\) for its radius and \(A_i\)
for the deterministic indicator of ambiguity capability. Midpoint
counting gives
\[
 |E Z_i|\le b,\qquad E R_i\le A_i\epsilon,\qquad
 E|Z_i|\le\sqrt{\nu}\le1/2+b^2 .
\]
Indeed each rounding probability differs from \(\alpha_i\)
by at most \(b\), at most one threshold can make the radius \(1/2\),
and the midpoint ranges over an interval of length one. The larger
squared endpoint uses the higher floor for \(\alpha_i\le1/2\)
and the lower floor otherwise. Its expectation is bounded by
\(\alpha_i(1-\alpha_i)+|1-2\alpha_i|b\le\nu\).

For a pair of distinct indices either product extreme differs from
\(Z_iZ_j\) by at most \(|Z_i|R_j+|Z_j|R_i+R_iR_j\). The two
intervals are independent functions of their own thresholds. Hence
the absolute mean of an extreme is bounded by
\[
 b^2+(A_i+A_j)\epsilon(1/2+b^2)+A_iA_j\epsilon^2 .
\]
Its second moment is at most \(\nu^2\). Set
\(g=2\epsilon(1/2+b^2)+\epsilon^2\). For an output coefficient
the partner map \(j=\ell-i\) pairs distinct indices disjointly.
The total ordered absolute mean is at most \(m\mu\) where
\(\mu=b^2+ag\) and \(a\) is 0, 1 or \(1/2\) in the fixed, broad
or spaced case. This uses both \(\sum A_i\le am\) and
\(\sum A_iA_j\le am\). Use \(\mu_*=b^2+g\) for the worst
single-pair mean in either redundant case and \(b^2\) for fixed inputs.

The variance sum for doubled independent extremes is at most
\(2m\nu^2\) and their centered absolute bound is \(2(1+\mu_*)\).
Allow one unit for a diagonal, \(m\delta\) for incoming corrections
with \(\delta=2/B+1/B^2\), and
\(F=(258(B+1)+129^2)/B^2\) for the entire signed top contribution.
For lift radius \(C\), use
\[
 T=C/B^2-1-F-m(\mu+\delta),\qquad
 h=\frac{T^2}{4m\nu^2+(4/3)(1+\mu_*)T}
\]
when \(T>0\). Bernstein's two one-sided inequalities give at most
\(2e^{-h}\) for a given coefficient and integer representative.
All possible history-dependent digits are covered by these same
extrema. The queue multiplier is therefore
\[
 4\cdot2{,}200{,}000\cdot332{,}192{,}807\cdot(2m+1)<10^{23}.
\]
The union bound applies across the fixed true trajectories without
step independence. Additional table draws or candidate lists consume
their own risk allowance. A randomized miss permits a possible lost
discovery. A hit still needs the independent deterministic base-six
verification.

The local low-priority standard-library replay used 0.06 CPU seconds
and 16,678,912 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_reciprocal_sixteenrisk.py
~~~
