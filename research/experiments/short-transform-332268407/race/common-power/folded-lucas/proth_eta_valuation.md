# Three complete contributions to the 52-bit window

For three values of \(a=\nu_2(y)\) in \(A^2+y^2=1+2^m u\), the
combined contribution to the [window](proth_eta.md) is
**0xac1f50cfb4344**. All three contributing labels have a known
factor or are set aside. The calculation includes every term at
these valuations. It overlaps the [binary paths](proth_eta_paths.md).

Keeping only the first few odd parts of a path index gives 6,561
apparent hits on clean labels after taking the XOR across these
three valuations. All 6,561 disappear when the remaining terms
at the same valuations are included. This is cancellation within
a calculation. A label can still be prime via a different value of
\(a\). The count of 5,826,647 clean candidates therefore still applies.
[Replay](proth_eta_valuation.py)

| \(a\) | Partial labels | Partial clean labels | Complete list of multipliers \(u\) |
|---:|---:|---:|---:|
| 83,048,207 | 58,838 | 5,283 | 524,288 |
| 83,048,208 | 13,188 | 966 | 8,388,608 |
| 83,048,209 | 4,661 | 324 | 134,217,728 |
| Combined XOR | 76,491 | 6,561 | All three |

## An exact check using one modular square root

Take \(m=332192807,\ u=2+3t,\ 0\le t<2^{26}\). Write
\(y=2^a b\) with \(b>0\) odd. Choose the sign of the odd coordinate
so that \(A=1\bmod4\). For \(2\le a,\ 2a<m\), the congruence
\(A^2=1\bmod 2^{2a}\) gives \(A=1+2^{2a-1}d\) for a signed integer
\(d\). The equation for the circle becomes
\[
 b^2=2^{m-2a}u-2^{2a-2}d^2-d.                                      \tag{1}
\]
In particular \(d\) is odd. For the three rows, \(d=7\bmod 8\).
Also \(d\ne1\bmod3\) since \(A=1-d\bmod3\) and the number is
2 modulo 3. With \(k=4a-2-m\) one has \(u>2^k(d^2-1)\) for the
three rows. This follows from (1) and \(|d|<2^{2a-2}\), the latter
from \(|A|<2^{(m+28)/2}\). Consequently \(d\) must be \(-1\) in
the last two rows. The first row allows \(-9,-1,15\).

For \(d=-c^2\) with \(c=1,3\), (1) implies
\(b^2=c^2\bmod 2^{m-2a}\). Thus \(b=\pm c\bmod 2^{m-2a-1}\)
by factoring the difference of squares of odd numbers. Both are
positive and their sum is smaller than this modulus. Hence \(b=c\),
giving \(u=2^k c^4\). The choice \(c=3\) violates the residue of
\(u\) modulo 3. The solutions for \(c=1\) indeed satisfy (1).

For **every** \(83040000\le a\le83048209\), the following certificate
rules out \(d=15c^2\) for every positive odd \(c\), including 1.
Use
\[
 B=83056418,\quad C=8210,\quad E=B+C+64=83064692,\quad M=2^E.
\]
From (1), \(0<b<2^B,\ 0<c<2^C\), using \(u<2^{28}\).
Both \(m-2a\) and \(2a-2\) are at least \(E+1\).
Compute a root \(r^2=-15\bmod 2M\) in \([0,M)\).
The replay uses the inverse square root iteration
\(v\mapsto v+v(1+15v^2)/2\) from \(v=1\) and takes \(r=-15v\bmod M\).
An input correct through \(l\) bits gives at least \(2l-2\) correct
bits by expansion. The code checks the final square and independently
lifts the first 512 bits by single steps.

Equation (1) now requires \(b=\pm rc\bmod M\). Use a rational
approximation to \(r/M\) to find coprime integers \(p,q\) such that
\[
 q\ge2^C,\qquad 2^C|qr-pM|+2^B q < M.                               \tag{2}
\]
Only the top \(2C+64\) bits of \(r\) are needed to find a witness.
The replay checks (2) with the entire root. It found a denominator
of 8,240 bits. If \(rc-jM=\pm b\), then
\[
 |jq-pc|M\le q b+c|qr-pM|<M.
\]
This forces \(jq=pc\) and \(q\mid c\), contradicting \(0<c<2^C\).
The certificate handles a single square class across 8,210
valuations. The number of different \(d\) allowed by the size
bound grows by a factor of about four with each decrease in \(a\).

For \(83048209<a<m/2\), the smallest possible \(|A|\) with \(d\ne0\)
is \(2^{2a-1}-1\), already too large. If \(2a\ge m\), the corresponding
congruence modulo \(2^m\) forces \(A=1\), giving only squares for
\(2^m u\). These have already been set aside or factored.

## Checking a truncation of the path formula

In the [path recurrence](proth_eta_split.md) put \(x=2^h n>0\) with
\(n\) odd. Each of the first \(h\) applications to \(D_x\) has a
particularly short description. For \(n_0=n\), choose
\(d_i\subseteq n_i\) and \(n_{i+1}=n_i-2d_i\ge0\) at \(0\le i<h\).
Here the subset symbol refers to binary digits. Then
\[
 D_{2^h n}(z)=
 \sum z^{\,2^{h+1}\sum_{i<h}2^i d_i}\, D_{n_h}(z)^{4^h}.             \tag{3}
\]
Indeed, at a step with \(h-i>0\) the even choice in the original
recurrence has to be \(2^{h-i+1}d_i\) by the subset condition.
The \(i\) preceding fourth powers give precisely the weight in (3).

For a weight \(w\) in \(D_x\), \(16w-8x\) has valuation \(h+3\)
by (3), also true for \(h=0\) directly. At a fixed shift \(2^{2a}\)
with \(2a<m\), divisibility of \(16w-8x+2^{2a}\) by \(2^m\)
therefore forces \(h=2a-3\). In the three rows \(m\ge h+5\), so
\(n=1\bmod4\). The transformed degree \(v\) satisfies
\[
 2^{m-h-5}v+(n-1)/4
   = \sum_{i<h}2^i d_i + 2^{h-1}w',\qquad [z^{w'}]D_{n_h}=1.        \tag{4}
\]

Keep every path with \(n\le5\). The case \(n=1\) gives \(v=2^k\).
For \(n=5\), \(d_0=1\) by parity, leaving 3. Either every remaining
choice is zero and \(D_3=z^3+z^5\), or a single later choice of 1
leaves \(D_1=z\). Thus the powers of the partial answer are precisely
\[
 2^k,\quad 3\cdot2^k,\quad 5\cdot2^k,\quad
 2^k+2^j\quad(0\le j\le k).
\]
Substitute \(z=\sum_{b>0,\ b\ {\rm odd}}q^{b^2}\), then retain
degrees \(u=2+3t\). This requires at most two odd squares per
power by Frobenius. At \(k=27\) the nonsingleton terms that survive
are exactly \(u=2^{27}+2^j b^2\) with \(b\) an odd multiple of 3
and \(0\le j<27\) within the size bound. The replay regenerates
this list independently and checks the same trial mask and
proper-power exclusions used in the full batch.

## How far a small odd part can reach

Every exponent in \(D_x\) is at most \(x^2\). Indeed for choices
\(r_i\ge0\) the leading sum \(\sum 4^i r_i\) is bounded by
\((\sum 2^i r_i)^2\). Since \(8x=2^{2a}n\) when \(2a<m\),
a selected term necessarily satisfies
\[
 2^m v\le16x^2,\qquad n^2\ge2^{m+2-4a}v.
\]
An exact upper edge improves this bound. Carrying two copies of
\(2^i\) into one \(2^{i+1}\) preserves \(x\) and strictly increases
the leading weight by \(2\cdot4^i\). The fully carried binary path
is legal, so the maximum for \(x=2^h n\) is
\(4^h\sum_i4^i\,\operatorname{bit}_i(n)\), attained uniquely.
For odd \(n\le2^{64}\), this gives
\[
 v\le 2^{4a-m-2}(4^{64}-1)/3.
\]
At \(a=83048171\) this is below 3. The power \(v=1\) yields only odd
squares, excluded modulo 3. The power \(v=2\) gives twice an odd
square, making \(2^m u\) itself a square. After the complete
exclusions above, at most **35** values of \(a\) from 83,048,172
through 83,048,206 are left for a clean contribution under the
cutoff. All lower valuations require larger odd parts for such a
contribution. At \(a=2\) the bound is
\(n\ge2^{(m-6)/2}\). This is a constraint on this expansion.
It gives no probability estimate for the unknown prime coordinates.

The replay compared (3) with 64 full polynomials computed from the
original recursion. It also checked (1) against explicit circles
and factorization for 210 small inputs, including 49 primes, and
verified the complete packed value by arithmetic in two binary fields.
It took about half a CPU second on a low-priority Mac process.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_valuation.py
~~~
