# Fast character sums across a cut, with the signed color retained

## Protocol · 2026-12-19

From the [two-end determinant](quadratic_line_radius_strip_singular_grid_middle.md),
try replacing an explicit middle table by one primitive
multiplicative character of the signed output modulo
\(2^{m+h+4}\). With \(h\) signs at either end and \(m\)
fixed intervening signs, predict \(h2^{h-1}\) butterfly
operations for the complete transform of any input vector.
Carry the full residue modulo nine through this operation,
including the sign translation, and count the additional
states. Use a finite field containing the required roots of
unity only as an exact arithmetic test of the sum. Require an
independent direct enumeration for every output coordinate
through \(h=5\) and fresh \(6,7\), including zero and
nonzero middle lengths, odd character powers, and reversal
of the sign convention. Compare the wrong power of two
on both sides and check whether the transformation covers
all conductors needed for the actual large query.

Test a second improvement on the exact hash. Append the
parity of the negative signs in odd-numbered positions to
each key. For \(h\ge2\), predict total collision mass
\(2^{h+m}+2^{2h-3}-2^{h-1}\), in both directions.
Count the actual work saved on the same five cells and
prove what information is still missing. Compare transform
and exact hash at target scale before allowing any larger
run. One low-priority thread, no full candidate powers.

## Exact transform

Let \(B\) be the fixed length-\(m\) word, and \(X,Y\)
vary over \(h\) signs each. Let \(\chi\) have conductor
\(2^e,\ e=m+h+4\). Write \(A_{XY}=\chi(w(X,B,Y))\).
A primitive character here changes sign on multiplying by
\(1+2^{e-1}\). For two prefixes sharing their last \(t\)
signs, the ratio of their signed outputs changes at
valuation \(m+4+t+u\) between two suffixes sharing their
first \(u\) signs. This follows from the [exact minor](quadratic_line_radius_strip_singular_grid_middle.md).
Thus their character ratio is constant within each of
the two children at \(u=h-t-1\), and takes opposite
values on the children. In particular \(AA^*=2^h I\)
over the complex numbers.

To multiply \(A\) by a vector \(v\), at stage \(i\)
use an \(i\)-letter prefix ending \(L\) and a
\((h-i)\)-letter suffix beginning \(R\). Maintain
\[
       f_i(L,R)=\sum_{Y\text{ starts with }R}
               \chi(w(+^{h-i}L,B,Y))v_Y.
\]
Start by multiplying all inputs by the phases for
the all-positive prefix. For \(R\) of length \(h-i-1\)
and \(a=f_i(L,R+), b=f_i(L,R-)\), use
\[
 f_{i+1}(+L,R)=a+b,\qquad f_{i+1}(-L,R)=\omega(a-b).
\]
Here \(\omega\) is the ratio for the new negative
prefix versus the positive one, at any completion of
\(R+\). These two prefixes share exactly \(i\) trailing
signs, proving the update. The final values are the
requested matrix-vector product. There are \(2^h\)
initial phases and \(h2^{h-1}\) butterflies with one
phase factor apiece. The proof counts arithmetic steps
after obtaining the phases. The replay computes each
from the actual sign words.

For conductor \(2^{m+\ell+4},\ 0\le\ell\le h\),
rows sharing their last \(\ell\) letters are proportional.
Otherwise the same opposite-child argument makes them
orthogonal. The complex rank is exactly \(2^\ell\) and
the nonzero singular values are all \(2^{h-\ell/2}\).
The constant-modulus ratios and the \(2^{h-\ell}\)
rows per proportional class give these singular values.

### Retaining the target at three

Group suffixes by \((x,y,3z)\bmod9\) for the
[dual form](quadratic_line_radius_strip_singular_grid_backforms.md). Its norm is
\(x^2+y^2+3z^2=2\cdot4^{h-1}\). Both \(x,y\) are
units modulo three. Choosing \(x\bmod9\) and \(z\bmod3\)
leaves at most two \(y\bmod9\), for at most 36 groups.
Use the preceding algorithm on each group's supported
input vector. At output \(X\), retain exactly those
groups whose form on the actual prefix after the middle
equals the prescribed target modulo nine. No character
approximation is used for the color.

At the [whole group](quadratic_line_radius_strip_singular_grid_wholeblock.md) the signed
output modulus is \(2^p,\ p=k-25\) at the root.
An indicator of one odd residue on the appropriate
coset modulo four has a Fourier expansion including
primitive characters at this full conductor. To use
the square transform on any such character with
\(2h+m=k,\ m+h+4=p\) requires \(h=29\),
\(m=166096364\). The explicit algorithm would still
visit \(2^{166096364}\) middle words and use at
least \(2^{166096393}\) initial phase applications
even for one character. Each subsequent depth reduces
\(h\) by one. At the balanced cut \(h=k/2\), the
fast transform reaches only exponent \(k/2+4\).
The rank is a complex linear-algebra statement. It
does not recover single-cell parity by rounding a
small Fourier coefficient.

## Physical-sign buckets

The [path sign](quadratic_line_radius_strip_singular_grid_fiber.md) gives
\(\chi_{\rm phys}=(-1)^{\lceil k/2\rceil+J+k+1}\)
for \(J\) the parity of all negative signs at odd
indices. Store this parity from the variable end
beside each dyadic key. The middle contribution and
the fixed sign determine which other key matches.
For \(h\ge2\) the collision sum of these refined
buckets is exactly
\[
                2^{h+m}+2^{2h-3}-2^{h-1}.
\]
As before peel off \(t\) common letters adjacent to
the middle, leaving two length-\(r=h-t\) words.
Their distinguished adjacent signs differ. The
common letters contribute no parity difference.

For clarity, modulo 16 the signed output is affine
in the path bits. All mixed monomials vanish by
their \(4^{|S|}\) divisibility, and each individual
coefficient is \(4\) times an odd number. Its sign
after dividing by four modulo four can be absorbed
by complementing that bit. To obtain equality, the
difference of the remaining bit sums must be odd.
Equality of \(J\) together with this condition
requires an odd difference on the \(a=\lfloor(r-1)/2\rfloor\)
other indices of the distinguished sign's parity class
and an even difference on the \(b=\lceil(r-1)/2\rceil\)
opposite indices. At \(r=2\) there are no matches.
For \(r\ge3\), either odd residue modulo four on
the first set occurs on \(2^{2a-2}\) ordered pairs
by reversal, and the second set permits \(2^{2b-1}\)
even pairs. Include the two orientations of the
distinguished bit. This gives \(2^{2r-4}\) eligible
ordered pairs. Multiplying by the same \(2^t\)
matching continuations and summing proves the formula.
This argument applies when peeling at either end.

## Checks and costs

The [replay](quadratic_line_radius_strip_singular_grid_foldphase.py) uses the field
of 998244353 elements and the order-\(2^{e-2}\)
root \(3^{(998244353-1)/2^{e-2}}\) to evaluate a
character on powers of five, extended evenly to
their negatives. This checks exact cancellation
without floating-point error. The initial version
omitted the reference phase on the input and failed
at width one. Including it gave exact agreement with
direct summation on all 508 output coordinates,
both before and after the color selection. At
\(h=1,\ldots,7\), zero and two intervening signs
gave 2, 4, 8, 16, 28, 32 and 36 forms. Reversing
the target sign changed 501 answers. Using one
lower or higher conductor in the same butterfly
failed on 494 coordinates each.

| \(k\) | Dyadic joined pairs | With physical sign | Signed collision sum per side |
| ---: | ---: | ---: | ---: |
| 12 | 57 | 30 | 280 |
| 15 | 217 | 102 | 1,136 |
| 18 | 1,042 | 503 | 4,576 |
| 21 | 4,081 | 1,965 | 18,368 |
| 24 | 16,678 | 8,289 | 73,600 |

The signed join checked 10,889 pairs in place of
22,075, recovering the same exact multiplicities
at all five heights. The table formation cost is
still exponential. Neither method has a measured
prime-yield advantage.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_foldphase.py
~~~

The failed run and corrected run used .07 and .34
M4 CPU seconds, .43 summed wall seconds and peak
RSS 29,229,056 bytes. An independent researcher
derived the butterfly recursion and the signed
bucket count before these checks.
