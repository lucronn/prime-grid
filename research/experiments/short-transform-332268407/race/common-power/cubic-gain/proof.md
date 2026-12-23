# How much can the continued-fraction sieve save?

**Extending the cutoff from \(2^{36}\) to \(2^{46}\) eliminated 16 of 94 candidates.** The 17 factor hits all have witnesses among the previously unresolved convergent pairs. Beyond this cutoff, every pair combined has a local-density multiplier below **12.696**. That bound concerns the complete-residue model. The discovery odds and the behavior of a short interval of inputs require additional assumptions.

## Factor checks

Use the [cubic family](../leading-sparse/proof.md), with \(D=2^{19}\), \(M=12D\),
\(X=(3^{149}w^2)^D\) and \(N=X^2-X+1\). Every prime divisor satisfies \(q\equiv1\bmod M\).

The [progression sieve](band.cpp) generated 1,086,247 eligible primes in the new band. It evaluated \(X\) as \(3^{149D}w^{2D}\) in Montgomery coordinates. The [driver](band.py) verified each hit modulo \(q^2\) using the original expression. All 17 divide exactly once. One input had two hits. The [factor record](band.json) lists the remaining 78 inputs.

The [independent replay](verify.py) generated the full progression through \(2^{46}\) and verified each new prime with FLINT. The [second evaluator](recheck.cpp) used \(X^3=-1,\ X\ne-1\) for all 102,107,218 input–prime pairs. It computed the powers from \(3^{149}w^2\) by 19 squarings. Binary64 products were corrected by fused multiply-add. The initial \(w<2^{41}\) and \(q>2^{36}\) give \(w^2/q<2^{46}\). Subsequent arguments are smaller than \(q<2^{46}\). Thus rounding the product, reciprocal and quotient perturbs the quotient by less than 0.024. After rounding to an integer multiple, the exact remainder has size below \(0.524q\). Both the product-rounding error and the difference between the rounded product and that multiple of \(q\) are integers of fewer than 53 bits, so the two fused operations and final addition are exact. The output is congruent to the product and strictly smaller than \(q\) in absolute value. Both evaluators returned the same ordered list. [Verification](verify.json)

## Recovering the factors from convergents

Retain the [three columns](../cubic-period/proof.md) \(A_j,B_j,C_j\). Put \(\lambda=2X-1\), so \(\lambda^2=-3\bmod N\), and \(s=2\cdot3^i-1,\ d_i=1+s\lambda\). For each certified \(q\) we located a collision by solving
\[
 j=i-1/d_i\ \text{or}\ j=i-1/d_i+X/2 \pmod q
\]
with the respective index bounds for \(C_j\) or \(A_j\). The search for these indices used the factor.

Given only \(w,i,j\) and the choice of column, put \(r=i-j\). The determinant is proportional by a power of 2 to \(a+b\lambda\), with
\[
 (a,b)=(r-1,rs)\quad\text{or}\quad (4r-3-3s,(4r+1)s+1).
\]
Every common divisor with \(N\) divides \(H=a^2+3b^2\). Thus the exact gcd is recovered from
\(\gcd(H,N\bmod H,(a+b\lambda)\bmod H)\)
using the small modulus \(H\) alone. The [largest witness](witness.json) required a 3,652,561-bit norm. For \(w=1374619004207\), the pair \(B_{290},A_{69043960}\) gives the factor 83,814,776,833 using a 979-bit norm. [Recovery](witness.py) reproduced all 17 divisors and [matrix replay](verify.py) checked the original columns at each divisor.

## A bound on the entire sieve

Let \(w\) range over positive odd integers with \(27w^4<3^{149}\). Then \(v_3(w)\le36\), so the number of triples is at most \(L=221D=115,867,648\). Formally use \(X=(1+\sqrt{-3})/2\). Take every determinant of distinct columns from
\[
 A_j=(2(j+1)-X,2),\quad B_j=((j+1)d_j-1,d_j),\quad C_j=(j+1,1)
\]
up to \(j=L\) for \(A\) and \(j=L-1\) for \(B,C\). Their squared complex absolute values are integer norms. None vanishes. The affine coordinates of \(A,C,B\) have respectively negative, zero and positive imaginary parts. Within \(B\) the real part \(j+1-1/(1+3(2\cdot3^j-1)^2)\) increases strictly. The other two lists are injective.

Write \(P\) for the product of these norms. Every prime detectable by **any pair** divides the same positive integer \(P\), independent of \(w\). Indeed reduction at either choice of \(X\) modulo that prime sends the determinant to zero and therefore kills its norm. This covers adaptive choices among these pairs as well as the [product tree](../cubic-product/proof.md).

Each coordinate has size at most \(4(L+2)3^L\). Bounding the determinant by twice the squared maximum gives
\[
 \log_2 P\le W=
 \left\lceil {3L+1\choose2}\left(10+4\log_2(L+2)+4L\log_2 3\right)\right\rceil
 <2^{86}.
\]
This argument needs only the support and size of \(P\), even if its evaluation were free.

## Converting a common divisor list into a density multiplier

Write \(d=\varphi(M)=4D\). At \(q=1\bmod M\) there are exactly \(d\) roots in \(w\bmod q\). Both primitive sixth roots are \(2D\)-th powers since \(12D\mid q-1\). The factor \(3^{149D}\) is a \(2D\)-th power since 3 is a square modulo \(q\). Each target has \(2D\) preimages. This count is unchanged for an odd \(w\) progression.

For the actual band the complete-residue multiplier
\(\prod_q(1-d/q)^{-1}\)
lies between 1.277232025 and 1.277232026. The replay uses integer enclosures for
\(z+z^2/2\le-\log(1-z)\le z+z^2/(2(1-z))\), followed by interval exponentiation. The observed reduction of 94 inputs to 78 gives a different, finite-sample ratio.

Beyond \(B=2^{46}\), let \(G\) be the corresponding multiplier using all eligible prime divisors of \(P\). This grants the sieve every root, including those where only a conjugate orientation hits. Let \(\Pi(y)=\pi(y;M,1)\). The Montgomery–Vaughan Brun–Titchmarsh inequality gives
\(\Pi(y)\le 2y/(d\log(y/M))\) for \(y>M\). [Montgomery and Vaughan, *The large sieve*, Mathematika 20 (1973)](https://doi.org/10.1112/S0025579300004708)

For \(B<q\le T\), partial summation of \(d/q\) gives an endpoint contribution \(d\Pi(T)/T-d\Pi(B)/B\) and an integral of \(d\Pi(y)/y^2\). For \(q>T\), at most \(W/\log_2 T\) distinct primes can divide \(P\). Using \(-\log(1-z)\le z/(1-z)\),
\[
 \log G \le
 \frac{2/\log(T/M)-d\Pi(B)/B+
       2\log\left(\log(T/M)/\log(B/M)\right)+
       dW/(T\log_2 T)}
      {1-d/B}.
\]
At \(T=2^{105}\), \(\Pi(B)=1,087,525\), this gives **\(G<12.695272\)**. Even granting an arbitrary fixed shared integer of up to \(2^{7000}\) bits in place of \(P\), using \(T=2^{7020}\) bounds this multiplier by 86,520. The latter statement concerns screens looking for common prime divisors of that fixed integer in this family. Candidate-dependent tests outside this fixed support require separate analysis.

## Discovery model

Starting with the rough-number heuristic \(p_0=e^\gamma\log B/\log(10^{100000000})\), assume independent trials and use \(p_0G\) as the optimistic post-screen probability. The conditional median drops from 2,810,453 tests to **at least 221,378** even at the upper bound. That allows at most 142.454 seconds each over 365 days. A binary cubic test with 332,192,807 squarings would require at least 2,331,944 squarings per second, before accounting for the sieve, proof checks or retries. No such throughput was measured. The rigorous part is the residue multiplier bound. The median uses heuristic density, unlimited similarly sized candidates and independence. [Interval calculation](ceiling.py) · [Numbers](ceiling.json)

## Replay

Run these scripts from this directory with Python 3.12, python-flint, RTK and a C++17 compiler. Both native executables use temporary directories.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B band.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B witness.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B verify.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B ceiling.py
~~~
