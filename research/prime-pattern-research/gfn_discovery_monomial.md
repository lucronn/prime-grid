# Signed monomial shifts for the eleven-field square

The [current square](gfn_discovery_phase.md#transferring-a-witness-to-every-pair)
uses 18 binary levels each way and a twisted square on each
eight-term terminal. A Nussbaumer transform replaces scalar
twiddles by signed rotations of short polynomials. A single
full-width split with 1,024 columns and 2,048 rows increases
the 23,068,672 input field words across eleven fields to
**46,137,344 words** at the inner squares, or **46,114,816**
when one frequency is omitted in each field. These are counts
of values processed, independent of buffer reuse.

The [checker](gfn_discovery_monomial.py) compares the ordinary
prefix followed by a signed-shift stage and the cheapest
combination of ordinary layers, further shift stages and direct
terminals. Positive values mean extra work per input word.

| Cost model | First shift at depth zero | Minimum over starts 0 through 18 | First minimizing start |
| --- | ---: | ---: | ---: |
| Full radix two, products only, free conversion | +1 | −1 | 17 |
| Full radix two, arithmetic core, free conversion | +23.497070 | +1.75 | 17 |
| One frequency omitted, fused raw accumulations, input conversion | +17.952148 | +0.5625 | 15 |
| Same, grant input conversion free | +17.952148 | −2.0625 | 15 |
| Free input conversion, direct missing sample and one inverse correction row | +21.948242 | +0.75 | 16 |

The first apparent reduction needs a root absent from a required
field. The fourth assumes both free conversion and free recovery
of the missing squared frequency. Neither provides a priced
replacement. The table gives arithmetic sensitivities, with
zero elapsed credit. It excludes the costs of new shuffles,
tables, normalization at exit, control and transfers.

## Why nearly twice as many samples are needed

After k ordinary layers the local algebra is
\(\mathbb F_q[X]/(X^{LM}-\beta)\), with \(LM=2^{21-k}\),
\(L=2^\ell\ge2\), and \(\beta\) of order \(2^{k+1}\).
Write \(Y=X^L\), \(R=\mathbb F_q[Y]/(Y^M-\beta)\), and
the input as \(A(T)=\sum_{i<L}A_i(Y)T^i\). The answer is
\(A(T)^2\bmod(T^L-Y)\).

Suppose an R-linear decoder recovers this answer from squared
evaluations at s fixed signed monomials in Y. Polarization
extends the identity to products of two inputs, since 2 is a
unit. Their span contains each power through \(T^{2L-2}\).
If \(s\le2L-2\), the polynomial
\(\prod_i(T-z_i)\) would have to vanish modulo \(T^L-Y\).
Yet each \(T-z_i\) is invertible there. Indeed for
\(z_i=\pm Y^a\) the difference \(z_i^L-Y\) is Y times
\(Y^{aL-1}-1\), a unit since
\((Y^{aL-1})^M=\beta^{aL-1}\ne1\).
The same contradiction works for a zero node, and a node at
infinity leaves the polynomial of finite nodes below degree
\(2L-2\). Thus even a decoder recovering only the folded
coefficients needs **at least \(2L-1\)** samples.

For the mandatory field \(q=1{,}103{,}626{,}241\) this first
split obstruction holds for arbitrary nodes in R. Here
\(\nu_2(q-1)=19\). In each field factor of R, Y has order
\(2^{22-\ell}\), so the extension degree is
\(2^{\max(0,3-\ell)}\). This follows by successively squaring q
modulo powers of two, increasing the valuation of \(q^j-1\)
by one on each doubling of j. Every factor has multiplicative
order with 2-adic valuation \(\max(19,22-\ell)<22\).
A solution of \(z^L=Y\) would need order \(2^{22}\).
Thus \(z^L-Y\) is a unit in the square-free algebra R.
The argument concerns evaluation followed by a linear decoder.
Other quadratic circuits require separate bounds.

## Transform and conversion

At depth zero, \(\beta=-1\), and multiplication by Y is a
signed rotation. Append L zero rows, take the length-\(2L\)
transform with root \(Y^{M/L}\), square the \(2L\) polynomials
modulo \(Y^M+1\), and invert. The result before folding has
degree at most \(2L-2\). Add Y times row \(i+L\) to row i.
The root exists as a monomial for \(L\le M\), and has the
required order in every field factor. A smaller binary transform
would contradict the sample bound.

At positive starts a shift in \(Y^M=\beta\) wraps with a
nonunit factor. For a pure signed rotation use
\(Y=\gamma Z,\ Z^M=-1,\ \gamma^M=-\beta\).
The direct input map scales coefficient j of every row by
\(\gamma^j\), charging \(1-1/M\) nontrivial products per
input. The folded high row uses \(\gamma Z\). At
\(k=17,L=M=4\), the only full-radix product discount needs
\(\gamma\) of order \(2^{20}\). The mandatory field lacks this
root. The direct conversion price assumes the retained prefix
has its ordinary output scales.

## Product and addition counts

A paired forward and inverse scalar layer costs one root product
and two sums per coefficient. With volume v and remaining
logarithmic length d, a scalar layer pays v products and
decreases \(vd\) by v. A full shift stage replaces \(vd\)
by \(2v(d-\ell)\ge vd\). Thus at residual log length r,
total external products plus \(vr\) are at least 21 per original
word. The [octet code](gfn_warp_octet.py) forms 36 raw quadratic
terms and shares four wrapped factors, or 5 products per word.
The ordinary total is 23. Keeping twisted octets after any
full shift thus costs at least \(21+2v\ge25\) products. Granting
all octet wrap factors free still gives at least 24.

For each direct terminal of size \(2^r\) use
\(a=(2^r+1)/2\) raw terms and \(a-1\) additions per input,
plus half a root product per input for a nontrivial twist when
\(r>0\). The larger index in every wrapped unordered pair lies
in the upper half. Charge one per raw term or addition and
three per root product. The fused model grants all terminal
accumulation additions free. Both disregard the off-diagonal
doublings and the final reductions in both candidates.

For the ordinary suffix of \(18-k\) binary layers, the
[alternating reference](gfn_skip_layers.md#forward-and-inverse)
costs \(6(18-k)+[k<18]\) before the terminal. Each depth
costs five for roots and sums plus one for a corrected half
in one direction. Depth 17 corrects in both directions.
Grant all new layers free corrections except in the last row
of the table.

For a shift stage the forward costs \(2LM\ell\) additions
after skipping the padded layer. The inverse uses
\(2LM(\ell+1)\), granting both outputs of the last pair
free at the known zero high coefficient. Folding costs
\((L-1)M\). With \(p=1\) for a pruned forward output,
the per-input addition count is therefore
\(4\ell+3-(3+p)/L\), and the child volume is \(2-p/L\).
The recurrence minimizes over all \(\ell\le\lfloor d/2\rfloor\)
and all possible child schedules. Each child is counted as
a separate square.

For the pruned control, with \(\omega=Z^{M/L}\) and squared
samples \(E_i\), the vanishing final coefficient gives
\(E_{2L-1}=-\sum_{i<2L-1}\omega^{i+1}E_i\).
Rebuilding this sample directly costs \((2L-2)M\) additions.
In the generic signed model the previous sum radii at the
last inverse butterflies are at least \(2\lfloor q/2\rfloor\).
At least one correction per retained pair is required to fit
signed 32-bit sums. The last row charges these two costs only
at the first shift stage, adding \(4(1-1/L)\) units per input.
A decoder that fuses reconstruction, scaling or recombination
would need its own operation count.

## Short three-sample control

For a twisted octet put \(A(X)=U(Y)+XV(Y)\) with \(Y=X^2\).
Form \(u=U^2,v=V^2,w=(U+V)^2\bmod(Y^4-\beta)\).
Interleave \(u+Yv\) and \(w-u-v\).
This Karatsuba choice at zero, one and infinity meets the
three-sample floor without an FFT. It uses 30 raw terms,
six wrapped factors and one extra wrap at \(Yv\), cutting 40
products to 37. It also uses 18 accumulation additions, four
input additions and twelve recombination additions. The core
count rises from \(36+12+28=76\) to \(30+21+34=85\) per octet,
even before pricing wider inputs or an extra reduction.

## Checks

The replay uses the eleven physical primes from the
[parity restart](gfn_discovery_parity_restart.h). For
\((L,M)=(2,4),(4,8),(8,8),(16,16)\), test the negacyclic
and a converted twisted ring in each field. All 88 full and
pruned reconstructions agreed with direct polynomial squaring,
7,920 coefficients each. All 176 zeroed-sample and wrong-wrap
controls failed as intended. The three-sample octet also
agreed in each field. The main run used 0.32 CPU / 0.35 wall
seconds, peak 18,530,304 bytes on a low-priority M4 core.
Earlier counts were separate. No GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u gfn_discovery_monomial.py
~~~
