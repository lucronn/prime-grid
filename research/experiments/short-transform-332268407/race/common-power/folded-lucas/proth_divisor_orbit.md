# An exact 115-bit XOR using one square per term

Take the first **5,900,000** [sieve survivors](proth_divisor_band.md),
ending at label 34,147,818. Assign positions \(j=1,\ldots,5900000\)
in increasing order, and write \(n(j)\) for the candidate at that
position. One XOR can recover all the prime positions whenever
there are at most five. Every composite cancels **unconditionally**.
The [replay](proth_divisor_orbit.py) checked the arithmetic on small
families and verified decoding with supplied positions on the actual
mask. The full sum is still expensive.

## The exact equation

Regard the 23 binary digits of \(j\) as the polynomial coefficients
of a nonzero element \(a_j\) of \(\mathbf F_2[u]/(u^{23}+u^5+1)\).
Set \(T_j=(a_j,a_j^3,a_j^5,a_j^7,a_j^9)\). Concatenate all five
23-bit coordinates. Compute the following bitwise XOR
\[
   S=\bigoplus_{j}\ \bigoplus_{\substack{0<x<n(j)/2\\
                     x^2\equiv -1\pmod {n(j)}}} T_j.
\]

Each [candidate](proth_divisor_order.md) is \(n=1+2^m h\),
\(m=332192816,\ h<2^m\) odd, \(n\equiv17\bmod24\).
A square cannot be 2 modulo 3. In a proper odd power \(n=r^b\),
the quotient \((r^b-1)/(r-1)\) would be odd, giving \(2^m\mid r-1\)
and \(r^b>n\). This excludes all proper powers.

A prime power of odd prime base \(r\) has exactly two square roots
of minus one if \(r\equiv1\bmod4\), zero otherwise. CRT and pairing
\(x\) with \(n-x\) give either zero or \(2^{\omega(n)-1}\) roots
in the half interval, where \(\omega\) counts distinct prime factors.
The count is odd precisely at primes in this family.

Equivalently XOR the tag once for every point
\[
   A^2+v^2=n,\qquad A\equiv1\bmod4,\quad v>0,\quad \gcd(A,v)=1.
\]
In the Gaussian integers a prime \(3\bmod4\) cannot divide a
primitive norm. For each split prime choose one of the two conjugate
factors with its full multiplicity. Splitting its multiplicity between
the two factors violates coprimality. Rotating by a unit fixes the
odd coordinate and its sign. Conjugation then fixes the sign of the
even coordinate, giving the same \(2^{\omega(n)-1}\) points. This
is one route to [recovering the points from partial bits](proth_divisor_quarter.md).

## Reading five positions

Let \(s_i\) be the sum of \(i\)-th powers of all contributing field
elements. The five coordinates supply the odd \(s_i\) through 9.
Using \(s_{2i}=s_i^2\) supplies every \(s_i\) through 10. For \(d\)
distinct nonzero elements, \(1\le d\le5\), the leading \(d\) by \(d\)
matrix \(H_{ab}=s_{1+a+b}\), indexed from zero, factors as
\(V\operatorname{diag}(a_j)V^\mathsf T\) with square Vandermonde \(V\).
It is invertible and every larger such matrix is singular. The zero
word represents an empty set. Otherwise take the largest invertible
size and solve
\[
  Hc=(s_{d+1+a})_{0\le a<d}.
\]
The monic polynomial \(X^d+\sum_{i<d}c_i X^i\) has exactly the
contributing elements as roots. Check range, distinctness and the
original XOR. This binary power-sum decoder extends the
[two-label decoder](proth_divisor_dilation.md). More than five hits
can alias another answer. Every returned position requires its own
Proth proof and independent verification before claiming a prime.

The [shared-residue probability model](proth_divisor_band.md) gives
\(\Pr(X\ge1)\ge0.5013876393\) and
\(\Pr(X>5)\le\mathbb E\binom X6 <0.0001578877\)
for the prime count \(X\) on this prefix. The resulting lower bound
for one through five is **50.12297%**, conditional on the model.
This estimate concerns what a supplied XOR can recover. Obtaining it
has a selection allowance of 4.58 seconds per included label.

## An integer count with independently selectable parity bits

An alternative to XOR uses \(1\le s<m\) successive squarings of
\(x\bmod n\), ending at \(-1\). Prescribe the parity immediately
before each square, with any fixed string of \(s\) bits.
Roots exist exactly when every prime factor is 1 modulo \(2^{s+1}\).
In that case the reverse square-root tree from \(-1\) has
\(2^{\omega(n)}\) children at every step through depth \(s\) by the
cyclic local unit groups. Global negation pairs the children and
retains half at each step. The surviving count is
\(2^{s(\omega(n)-1)}\), thus **one for a prime, zero modulo \(2^s\)
for a composite**. For a uniformly chosen parity string the expected
number of squarings in a direct short-circuit test of any fixed
starting \(x\) is \(1-2^{-s}\), by summing \(2^{-i}\) for \(i=1,\ldots,s\).
There are still \(n\) possible starting residues.

At \(s=125\) a single weighted count modulo \(2^{125}\) suffices.
Use \(r=5900047\) prime and \(g=5(r-1)+1=29500231\). Give each
accepted starting point at position \(j\) weight
\(\sum_{i=1}^5g^{i-1}[j^i]_r\). For up to five prime positions the
total is below \(g^5<2^{125}\), and each digit contains a sum with
no carry. Reduce the digits modulo \(r\). Newton identities recover
the monic degree-five polynomial on these indices padded with zeroes.

## A limit on summing from the low bits first

In the quadratic version put \(x^2+1=kn\). Write
\(Y=2^s,\ X=Y^2,\ s\ge5,\ 4s\le m\).
Modulo \(X^2\) the equation is \(x^2+1=k\). With
\(x=u+XA,\ k=w+XB\) in this window, \(0\le u,w,A,B<X\), summing
out \(u,w\) first leaves the binary matrix
\[
 M(A,B)=\bigoplus_{u<X}
 [B\equiv\lfloor(u^2+1)/X\rfloor+2uA\bmod X].
\]
Fix \(A=X/2\) and split \(B\) into low and high \(s\)-bit halves.
Set \(l=2^{\lfloor(s-2)/3\rfloor}\), so \(4l^3\le Y\). On the
rows and columns with \(B=X/4+iY+j^2-1\), \(1\le i,j\le l\),
the result is one precisely when \(i\ne j\).

Indeed these target values exceed \(X/4\), so only \(u>X/2\)
matters and the floor increases strictly there. Write
\(u=X/2+iY+w'\). For \(|w'|\le l^2\) the floor is
\[
 X/4+iY+w'+i^2-[w'<0].
\]
This follows by bounding \((2iYw'+w'^2+1)/Y^2\) between minus
one and one and checking its sign. For \(j>i\) take \(w'=j^2-i^2-1\).
For \(j<i\) take \(w'=j^2-i^2\). For \(j=i\) the target is skipped
at the jump from minus one to zero. This off-diagonal matrix is
invertible in characteristic two because \(l\) is even.

With \(s=83048204\), any linear representation retaining this
low-window function across the indicated bit cut needs rank at least
\(2^{27682734}\). The bound applies after summing the first block
of digits, even when the next digits of \(x\) are fixed. A direct
calculation combining high constraints and low constraints before
this step is outside its scope.

## Checks

The replay matched 416 direct circle and root counts, including a
proper prime power outside the family. It checked 1,230 parity masks,
15 small group sums with 15 instances of composites having roots,
524,284 entries of the bit-cut calculation and 505 supplied sets of
positions on the real mask. An independent implementation checked
198 binary decodings, 774 integer decodings and 2,774 mask cases.
The replay used about 0.7 low-priority CPU seconds.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_divisor_orbit.py
