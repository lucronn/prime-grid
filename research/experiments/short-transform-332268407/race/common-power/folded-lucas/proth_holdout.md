# Predicting the depth-one sign on unseen orbits

At \(p=45{,}569\) the eight-bit lookup table on nonsquares scored
**54.134%** when it could use every correct answer. Random signs with
the same negation and reciprocal symmetries would give **54.170%** on
average under the same fitting rule. On held-out orbits of the actual
field, expected accuracy fell to **49.948%**. The [walk model](proth_walk.md)
requires at least 60% alignment on each coset in its least demanding
alignment scenario.

The table gives percentages. Fit uses the entire field to choose the
majority at each address. Null fit uses the same addresses and flips
each orbit's signs independently with probability \(1/2\). Held out
averages accuracy over all fair two-fold splits of the actual orbits,
predicting each fold from the opposite one. Both fitting rules resolve
ties by fair coin. Null held-out accuracy is exactly 50% in every row.
[Replay](proth_holdout.py) · [Original features](proth_unit.md)

| Prime | Bits | Coset | Fit | Null fit | Held out |
|---:|---:|:---|---:|---:|---:|
| 45,569 | 6 | Square | 51.431 | 52.153 | 48.938 |
| 45,569 | 6 | Nonsquare | 52.344 | 52.068 | 50.410 |
| 45,569 | 8 | Square | 53.897 | 54.262 | 49.471 |
| 45,569 | 8 | Nonsquare | 54.134 | 54.170 | 49.948 |
| 80,897 | 6 | Square | 51.884 | 51.613 | 50.345 |
| 80,897 | 6 | Nonsquare | 51.820 | 51.559 | 50.308 |
| 80,897 | 8 | Square | 53.362 | 53.206 | 50.150 |
| 80,897 | 8 | Nonsquare | 53.051 | 53.140 | 49.871 |
| 120,833 | 6 | Square | 51.470 | 51.319 | 50.257 |
| 120,833 | 6 | Nonsquare | 51.086 | 51.277 | 49.758 |
| 120,833 | 8 | Square | 52.463 | 52.625 | 49.770 |
| 120,833 | 8 | Nonsquare | 52.572 | 52.575 | 49.988 |
| 176,129 | 6 | Square | 51.376 | 51.093 | 50.409 |
| 176,129 | 6 | Nonsquare | 50.938 | 51.056 | 49.841 |
| 176,129 | 8 | Square | 52.525 | 52.172 | 50.497 |
| 176,129 | 8 | Nonsquare | 51.996 | 52.131 | 49.834 |

Even choosing the orientation of each row after seeing its mean would
give at most 51.062%. The randomization measures fitting bias under
two symmetries. Other arithmetic identities and exact global balance
can be lost in a randomization. These results concern the four fields
and this feature family. They supply no speedup for the prize search.

## Keeping related samples together

The reference sign is positive for an even canonical residue of
\(z^{(p-1)/4}\bmod p\). Every prime here is \(65\bmod96\), so
negation preserves the sign. Negation flips the interval bit for
\(\lfloor p/12\rfloor\), the only odd interval length. It sends the
inversion count \(I\) to \((p-1)(p-2)/2-I\). Thus the two-bit tag
\(j=\lfloor I/2\rfloor\bmod4\) becomes \(-j-s\bmod4\), where \(s\)
is zero on squares and one on nonsquares. Paired addresses have
identical sign counts. Retaining one representative per opposite pair
leaves \(K=(p-1)/4\) samples per coset and 32 or 128 occupied bins.

On squares, inversion preserves the reference because \(z^{(p-1)/4}\)
is \(1\) or \(-1\). On nonsquares, it negates a square root of \(-1\),
flipping parity. Each entire orbit \(\{\pm z,\pm z^{-1}\}\) therefore
stays in one fold. Null flips also act on entire orbits.

## Exact expectation

In one bin let \(w_g\) be the sum of the reference signs contributed
by orbit \(g\), so that \(|w_g|\le 2\). Define
\[
 T(h,a,b)=\mathbb E\,\operatorname{sgn}
 \left(h+\sum_{i=1}^{a}\epsilon_i+2\sum_{i=1}^{b}\epsilon'_i\right)
\]
for independent fair signs, assigning zero to a tie. For each held-out
orbit \(g\), let \(a_g,b_g\) count the **other** orbits with absolute
weights one and two. Doubling the training vote conditional on the
fold of \(g\) gives a fixed offset \(\sum_{j\ne g}w_j\) plus the
random sum inside \(T\). The bin's expected held-out excess of correct
over incorrect predictions is therefore
\[
 \sum_g w_g T\left(\sum_{j\ne g}w_j,a_g,b_g\right).
\]
For the null fit, condition on each orbit's random sign in turn and
use \(S\operatorname{sgn}(S)=|S|\) for the bin total \(S\). Its mean
excess becomes \(\sum_g |w_g|T(|w_g|,a_g,b_g)\). The actual fit uses
\(|\sum_g w_g|\). Sum each excess over bins, divide by \(2K\) and add
\(1/2\) to obtain accuracy.

The replay uses exact rational binomial sums. It checks the sign
expectation by enumerating up to six fair coins, checks a mixed bin
against all 64 splits and sign assignments, and compares all four
first-field fits against [the original full enumeration](proth_fold.py).
