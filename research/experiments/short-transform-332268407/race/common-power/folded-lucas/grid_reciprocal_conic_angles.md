# Does a diagonal sweep reduce the square search?

Take any primitive integer direction \((a,b)\) and scan lines
\[
 t=ax+by,\qquad x^2+c y^2=n .
\]
For each [strip row](grid_reciprocal_strip_bounds.md), choose any one of the following column types from the [square rule](grid_reciprocal_conic_columns.md). Since \(R=qW\) is twice an odd number, each of the four odd residue classes occurs in exactly 1,250 columns.

| c | \(n\bmod8\) | Real arc |
|---:|---:|---|
| 4 | 1 or 5 | \(x,y>0\) |
| 2 | 3 | \(x,y>0\) |
| −2 | 7 | \(x>2y>0\) |

**For each such fixed n, more than \(2^{157248075}\) different integers t** lie in the real projection and admit solutions modulo every power of every prime dividing R. They admit the required coordinate parities at 2. This is a lower bound for enumerating lines after these local tests. The exact real and integral conditions on a common pair remain to be checked. The statement covers even a direction chosen separately after seeing n. [Replay](grid_reciprocal_conic_angles.py)

## The real range

Put \(z=y/\sqrt n\). The normalized projection is
\(g(z)=a\sqrt{1-cz^2}+bz\). Use \(0<z<1/2\) for the positive forms and \(0<z<1/\sqrt2\) for the negative one. The latter implies \(x>2y\). Take the second difference at the endpoints and midpoint, allowing limits. Its absolute value divided by two is a lower bound on the range. At \(a\ne0\) the respective bounds are at least
\[
 |1-\sqrt3|/2,\qquad
 |1-\sqrt{7/2}+\sqrt{1/2}|/2,\qquad
 |1-\sqrt5+\sqrt2|/2 .
\]
All exceed \(1/16\). At \(a=0\) we have \(|b|=1\) and interval length at least \(1/2\).

## Local lifts

Write \(h=ca^2+b^2\), \(m=cay-bx\). Then
\[
 ct^2+m^2=hn,\qquad
 hx=cat-bm,\qquad hy=bt+am .
\]
At any odd prime \(p\mid R\), n and c are units. If h is a unit, every t for which \(hn-ct^2\) is a **nonzero** square modulo p admits m by lifting a simple root, hence a pair at every precision.

If \(p\mid h\), both a and b are units modulo p since they are relatively prime. Modulo p the form splits as
\((ax+by)(ax-by)=a^2n\).
Every nonzero t works, and the complementary value determines a pair since \(2ab\) is invertible. At that pair \(m=-(b/a)t\bmod p\) is a unit. To keep t fixed, vary the pair along \((-b,a)\). The derivative of the form in this direction is \(2m\), which is invertible. Thus every higher digit of t is permitted by Hensel lifting. This argument does not require h to vanish at the higher precisions.

At 3, if h is a unit and no nonzero square occurs, some t has \(hn-ct^2=0\bmod3\), by the square count including zero. Such a t is nonzero and the root is simple. Choose a lift with \(hn-ct^2=9\bmod27\). Every t in that class has a square complement over the 3-adic integers, since dividing the complement by 9 gives a unit congruent to 1 modulo 3. In every case one class modulo 27 suffices.

At 2, when \(n\ne1\bmod8\), start with \(y=1,\ x=\pm\sqrt{n-c}\) in the 2-adic integers, which exists since \(n-c=1\bmod8\). Choose the sign so \(m=ca-bx\) is nonzero modulo 16. If both signs vanished then \(8\mid b\) and \(8\mid ca\), impossible since a would be odd and \(v_2(c)\le2\). When \(n=1\bmod8\), take \(c=4\) and \(y=2\) unless \(b=8\bmod16\), in which case take \(y=4\). Either choice gives an odd \(x=\sqrt{n-4y^2}\) with \(4ay-bx\ne0\bmod16\).

Thus \(v_2(2m)\le4\). Keep the class of t modulo 512. Changing t by a multiple of 512 can be realized by changing the pair by multiples of 512 since a or b is odd. The form error now has valuation at least 9. Hensel's inequality in direction \((-b,a)\) holds since \(9>2\cdot4\). The lifted pair retains both coordinate parities.

## Uniform lower bound in every direction

Combine the two special classes into one progression of step \(512\cdot27=13824\). The real interval contains at least \(L=2^{166096380}\) consecutive terms because \(n>2^{332192810}\). Restrict to those L terms.

For \(p\ge5\) dividing R with h a unit, the local indicator for our sufficient condition is
\[
 \frac{1+\chi_p(hn-ct^2)-[p\mid hn-ct^2]}2 .
\]
Its numerator has mean at least \(1-3/p\). For primes dividing h use \(1-[p\mid t]\) with mean \(1-1/p\). In the [uniform counting proof](grid_reciprocal_conic_bounds.md), changing the sign of the zero term leaves every absolute error estimate valid. Each prime dividing h has only a constant term and a one-root condition. It contributes no character and uses at most the same root count in the expansion. All other character polynomials have unit coefficients and simple roots as required.

Since \((1-1/p)^5\le 1-3/p\) for \(p\ge5\) by binomial expansion, the unnormalized product of means exceeds \(34^{-5}>2^{-26}\) using the [wheel estimate](grid_reciprocal_flat.md) and \(q/\varphi(q)<1+2^{-492}\). The numerical error proof at the shorter length still has over 21,105,432 bits of margin in its largest term. Even losing a factor of two, there are more than
\[
 L\,2^{-27-(8631583-2+216697)}=2^{157248075}
\]
eligible projections. At singular primes no division by two was needed, so charging it there only weakens the bound.

The replay compared 24,672 local projections with explicit point sets, including 2,136 singular cases. All 3,760 first-digit tests allowed every next digit. The special-prime checks covered 34,992 cases at 3 and 49,152 at 2. The count concerns individual line enumeration with the specified wheel tests. A calculation summing many lines without listing them could have a different cost.
