# High-order signed phases with matrix weights

## Protocol · 2026-12-19

The [free-window bound](quadratic_line_radius_strip_singular_grid_cmspinbands.md)
counts raw words. To keep track of content at an odd modulus,
replace the count by a product of unitary matrices chosen
separately at each sign. The [four-output minor](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
suggests that, at a character of exact order \(2^d,\ d\ge2\),
neighboring blocks of \(d-1\) signs have a complex Hadamard
interaction matrix. Predict that all non-neighbor interactions
vanish on taking the signed logarithm at this precision.
Require the norm of the averaged matrix at this character
to be at most \(2^{-(r-d+1)/2}\) for any \(r\ge d-1\)
free signs before a fixed nonempty suffix. Include a shorter
final block. Sum all high orders at one target, separating
the order-two sign and the untwisted matrix.

Compare direct even spins to a finite-state product using
neighbor interactions, and check every row difference of
each small interaction matrix by integer counts of exponents.
Use \(d=2,3,4\), then 5 and 6. Check all short final block
lengths. Use one higher order and an intervening block one
letter too short as controls. Compare weighted sums on the
actual normalized ternary shell at seven with at least two
other noncommuting unitary actions. Test every frequency
through \(m=4\), then 5 and 6, including orders zero and one
in the exponent. Check the weighted sum at all targets and
record what happens if the parity term is dropped. Use only
small words, integer coefficient counts and explicit norm
bounds. Reject a proposed identity on its first discrepancy.
Charge every transform needed for a full answer separately.

### Follow-up before the transform comparison

For \(k=d-1\) input signs and \(1\le j\le k\) output signs,
predict that one weighted interaction can be applied with
\(j2^{k-1}\) additions paired with subtractions, the same
number of root-of-unity rotations, and a final \(2^k-2^j\)
additions, besides input phases. Use the integral ring
\(\mathbb Z[X]/(X^{2^k}+1)\). At every stage fix a suffix
of the input and a complementary prefix of the output.
Check both the rank-one ratio and the opposite signs in
each elementary pair. Compare all outputs with direct
integer sums for all \(j\) through \(k=4\), then 5 and 6.
Include a control replacing subtraction by addition.
Price both the complex operation count and the expansion
over integers for an exact addressed count. Charge any
unfolded edge when a short input cannot fill two blocks.

## A matrix estimate for every high-order frequency

Write \(Y\) for the signed logarithm of the output \(z\), so
\(5^Y=z\) in the two-adic integers. Fix \(r\) consecutive
free signs, with any exterior signs held fixed and at least
one more sign to their right. Let \(U(w)\) be the product
of unitary matrices, one per sign in time order. The matrices
can vary by position and sign. In particular, permutation
matrices can keep track of the entire finite shell of the
[content walk](quadratic_line_radius_strip_singular_grid_cmspinwalk.md).
For \(2\le d\le r+1\), \(k=d-1\), and odd \(h\),
\[
 \boxed{\displaystyle
 \left\|\mathbb E_w \exp(2\pi_{\rm real}i hY(w)/2^d)\,U(w)\right\|
                   \le 2^{-(r-k)/2}.}                        \tag{1}
\]
The norm here is the operator norm on the common complex
Hilbert space. The product assumption matters. A phase chosen
arbitrarily from the completed word could cancel the character.

### Orthogonality of the neighboring rows

The [minor identity](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
means that, between two variable intervals with \(b\) intervening
fixed signs, the mixed difference of \(Y\) has valuation exactly
\(1+b+t+a\). Here \(t\) counts shared signs at the end of
the left words and \(a\) at the beginning of the right ones.
This follows by dividing the two products of signed outputs
and using \(v_2(5^j-1)=2+v_2(j)\). Common exterior signs
do not change either agreement length.

Partition the free signs into consecutive blocks of \(k\)
signs with a possible last block of \(j<k\). Non-neighboring
blocks have zero mixed difference modulo \(2^d\), because
they are separated by at least \(k\) signs. Consequently
\(Y\bmod2^d\) is a sum of a constant, one term for each
block and one term for each neighboring pair. For example,
start with all blocks at a reference value, then replace
them left to right. Each increment can depend only on the
preceding block and the new value. Subtracting its value with
the preceding block at reference gives the pair contribution.

Consider a pair with \(k\) left signs and \(j\) right signs,
\(1\le j\le k\). Write the interaction phase as a matrix
\(E_{b,a}\), with \(2^j\) rows and \(2^k\) columns. Taking
the full phase with both blocks varied instead multiplies
by phases on individual rows and columns. Two distinct rows
sharing \(v<j\) initial signs have inner product zero. Pair
the columns by flipping the sign leaving \(k-1-v\) signs
after it. The mixed log difference has valuation \(k\), so
the terms in each pair are opposite at every odd \(h\).
Thus
\[
                    E E^*=2^k I_{2^j}.
\]
For \(j=k\) this is a complex Hadamard matrix. In particular
the norm of \(E/\sqrt{2^{k+j}}\) is \(2^{-j/2}\).

### Summing the blocks in order

Embed an input vector in the uniform superposition of the
first block's labels. Apply the unitary for that block,
controlled by its label, together with its one-block phase.
Apply the normalized interaction matrix on the label index
and the identity on the vector space. Continue through the
blocks, ending by projection onto the last uniform label
vector. Each label normalization occurs twice with inverse
square root of its block size. The resulting operator is
exactly the uniform average in (1), up to a constant phase.
Every block after the first contributes a factor \(2^{-j/2}\)
for its length \(j\), including the short last one. Their
lengths sum to \(r-k\), proving (1).

### A single requested target

Let \(Q=2^m,\ 2\le m\le r+1\) and write \(Y_0\) for the log
at all free signs positive. Every free sign toggles \(Y\bmod2\),
by the [first-digit rule](quadratic_line_radius_strip_singular_grid_cmspinprefix.md).
With \(\sigma(w)\) the product of the free signs, Fourier
inversion therefore gives
\[
 \begin{split}
 Q\,\mathbb E[1_{Y=y\bmod Q}U(w)]
      &=\mathbb E[U(w)]
          +(-1)^{Y_0-y}\mathbb E[\sigma(w)U(w)]+\mathcal E_y,\\
 \|\mathcal E_y\|&\le\sum_{k=1}^{m-1}2^k2^{-(r-k)/2}\\
  &=2^{-r/2}\frac{2^{3m/2}-2^{3/2}}{2\sqrt2-1}
    < 2^{(3m-r)/2}.                                         \tag{2}
 \end{split}
\]
This uses \(2^k\) characters of exact order \(2^{k+1}\).
On scalar weight one the parity term is zero. With matrix
weights both global terms are needed. On the [three small
shells](quadratic_line_radius_strip_singular_grid_cmspinseven.md)
they have independent finite certificates. For a product
of shells the [common sign](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
has to be retained.

## Applying an interaction with additions and rotations

A direct rectangular matrix would use \(2^{k+j}\) entries.
There is an exact recursion. Start with input values \(x_a\)
multiplied by the column entries at the reference output
of all zeros. At stage \(h\) retain one sum for each input
tail \(I\) of length \(k-h\) and output head \(O\) of length
\(h\), namely
\[
             \sum_{a\ {\rm ending\ in}\ I} x_a E_{O0^{j-h},a}.
\]
When extending \(O\) by zero or one, remove the first bit of
\(I\). The ratio for the new one output to the zero output
is constant on the old tail, since the mixed order is at
least \(1+(k-h)+h=k+1\). The ratios on the two old tails
differ by a sign since the mixed order there is exactly \(k\).
Thus combine two old sums \(L,R\) as
\[
                      L+R,\qquad \gamma(L-R)
\]
with \(\gamma\) computed from one representative of the zero
child. After \(j\) stages sum the remaining tails for each
output. This uses \(j2^{k-1}\) such pairs and \(2^k-2^j\)
final additions, besides the \(2^k\) initial phases. All
steps work in \(\mathbb Z[X]/(X^{2^k}+1)\), with multiplying
by a power of \(X\) just a signed cyclic shift.

The cost is \(O(k2^k)\) scalar operations for a full adjacent
interaction at one complex character, per vector component.
Phases can be obtained from the three-coordinate tree steps
and a table of the signed powers of five at precision \(k+3\).
Compute forward states for each left word and backward rows
for each right word, using the fixed exterior as initial data.
Then each required full phase uses a dot product and a lookup,
with univariate corrections for the pair potential. This costs
\(O(k2^k)\) operations on \(O(k)\)-bit words after the fixed
exterior is supplied. Counting all odd characters by separate
runs adds another \(2^k\). A single exact computation in the
displayed ring also uses \(2^k\) integer coefficients per
scalar. Each intermediate coefficient can require order \(r\)
bits. A permutation action on a finite shell further charges
its state dimension. When \(r<2k\), the last edge has only
\(r-k\) output signs and the first side still has \(2^k\)
labels. At \(r\le k\) the single block gives no gain.
Near the requested \(m=166490621\), even one high character
in this representation exceeds the [answer allowance](quadratic_line_radius_strip_singular_grid_cmspinbudget.md).
The estimates in (1) and (2) use no physical enumeration.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinpanels.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinpanels.py)
counted opposite phases on 849 row pairs for every right
length through five, with 453 failures one digit later.
Of 387 intervening-gap tests, all 129 shortened ones lost
the claimed independence. All 32,256 log comparisons with
the pair decomposition agreed. The seven-shell action, two
signed permutation actions and the pure parity weight passed
496 numerical frequency checks on seed vectors and 496 exact
integer target checks. Omitting the parity term changed all
496 squared residuals and violated the bound in six cases.

The transform comparison through \(k=6\) used 1,023 elementary
pairs and matched all 10,668 integer coefficients of 240 output
polynomials. Replacing subtraction by addition changed 219
outputs. Independent review checked the short-block exponent,
locality of the controlled actions and the signed recursion.
The initial and extended runs took **.48 M4 CPU seconds**,
.54 summed wall, peak RSS 20,742,144 bytes. No production
powers or accelerator.
