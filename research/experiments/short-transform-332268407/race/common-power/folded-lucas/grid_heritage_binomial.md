# A Gaussian seed that saves 29 squarings

For \(P=2^s-1\) prime, \(G=vP,\ I=2^h G,\ n=1+I^2\), take
odd \(v>0,\ h\ge4,\ 2^h v<P\). In the proposed family below the
power producing an order-\(P^2\) witness can be shortened by
**29 squares**. The [replay](grid_heritage_binomial.py) certified
all 251 primes among 7,790 reduced inputs and rejected every composite.
On 59 of the primes the shortened exponent attains a depth bound
for products and ratios built from \(G,2,I,1+I,1-I\). The comparison
is with the direct power of G by \(2^{2h}v^2\). The saving is under
one ten-millionth of the full test.

## Why the exponent shortens

At a prime n,
\[
                        2^{(n-1)/8}=1\bmod n.
\]
To see this in the Gaussian integers, use \(\pi=1+iI\) of norm n.
Reduction at \(\pi\) sends i to I. The element \(\pi\) is a fourth
power locally at \(1+i\). Indeed \((\pi-1)/16\) is integral, and
\[
       (1+4x)^4=1+16(x+6x^2+16x^3+16x^4).
\]
The expression in parentheses reduces to x modulo \(1+i\) with
derivative one, giving a solution by Hensel's lemma. Apply the
quartic Hilbert product formula to \(1+i,\pi\).
The factor at \(1+i\) is trivial, and away from \(1+i,\pi\) the
finite arguments are units at odd residue characteristic.
Consequently \((1+i)^{(n-1)/4}=1\bmod\pi\). Now
\(2=-i(1+i)^2\) gives the claim since \(32\mid n-1\).
[Hilbert reciprocity, Milne VIII §§5.8–5.10](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

Let \(b=\nu_2(h)\) and put
\[
       m=2^{2h-5-b}v^2,\qquad y=G^m\bmod n.
\]
Since \(G=I2^{-h}\) and \(I^4=1\bmod n\), one has
\(y^{4P^2}=2^{-4hmP^2}=1\) at a prime, because
\(4hmP^2=(h/2^b)(n-1)/8\). Hence \(y^{P^2}\) is among
\(1,-1,I,-I\). The valuation of h saves b squares, the eighth-power
law saves three and the four allowable units save two more.

## Verification without division

From the supplied y compute \(A=y^{2^s}, B=A^{2^s}\), retaining
\(A^2\) along the same chain. Accept if some \(t\in\{1,-1,I,-I\}\)
satisfies
\[
                 By=t A^2,\qquad A^2(A-t^{-1}y)\ne0\bmod n.
\]
Choose a prime power \(q^a\parallel n\) where the inequality holds.
As \(By=A^2 y^{P^2}\), if q divided y, then \(y^{P^2}-t\)
would be a unit there and the equality would force \(A^2=0\),
impossible. Thus \(y^{P^2}=t\) and \(y^P\ne t^{-1}\) there.
Since \(P=3\bmod4\), \(y/t\) has order \(P^2\) on this component.
As \(q\ne P\), \(q=1\bmod P^2\). The complement is 1 modulo
\(P^2\) as well, forcing \(q=n\) since \(n<P^4\).
Verification costs \(2s\) squares and a few products.

At a prime the seed succeeds exactly when the order of two is
divisible by \(P^2\). Indeed raising 2 to the exponent \(-4hm\)
preserves its P-part as \(P\nmid hv\). A short order can require
another base. The [ordinary projection](grid_record_linear.md)
provides a fallback.

## When these binomials cannot give a shorter power

Consider multiplicative expressions whose leaves are
\(2,G,I,1+I,1-I,\pm1\), allowing free inversions. The input
\(1-I=-I(1+I)\), so every such expression of binary product depth d
has the form
\[
 X=2^a G^b I^c(1+I)^f,\qquad |a|+|b|+|f|\le 2^d .
\]
This also covers taking the ratio of conjugate binomials or expanding
their powers by a Lucas recurrence when the result is the same
product. Arbitrary additions or separate access to P and v enlarge
the model.

Assume n prime and let O denote the order of 2. Suppose \(8\mid O\)
and \(X^{4P^2}=1,\ X^{4P}\ne1\), necessary for a successful proposal.
We have
\[
           X^4=(-1)^f2^{4a-4hb+2f}.
\]
Odd f is impossible. Its exponent after multiplication by \(P^2\)
has valuation one, hence the corresponding power of two has order
divisible by four and cannot equal \(-1\). Put \(j=a-hb+f/2\).
It is nonzero, \(O\mid 4jP^2\), and \(|j|\le h2^d\). Therefore
\[
                 2^d\ge \frac{O}{h\gcd(O,4P^2)}.
\]
When \(O=(n-1)/8\), this is \(2^d\ge 2^{2h-5}v^2/h\).
If h is a power of two this last quantity is exactly m. The proposed
power attains the minimum depth \(\lceil\log_2 m\rceil\), for example
by a balanced tree computing \(G^m\). Sharing equal subtrees needs
at most two products per level, since subtree sizes differ by at
most one at a given level. The efficient sequential implementation
below separately counts its squares and products.

The ordinary panel used all eligible odd \(v<256\) for
\(s=5,7,13,17,19,31,61,89,107,127\) and
\(h=4,5,6,8,12,16,24,32,64\). On 102 of its 228 primes the
order of 2 attained \((n-1)/8\), including 48 with h a power of two.
Two exact examples with \(v=1\) were \((s,h)=(5,4),(89,8)\).
The second panel used \(v=a(2^r-1)\) with all odd \(1\le a<512\)
and \((s,h,r)=(31,4,7),(61,8,13),(89,16,23),(107,32,27)\).
Eleven of its 23 primes attained the same order and depth bound.
FLINT checked primality independently, and direct powers checked
the order conditions. The frequencies describe these finite panels.

## A sparse family at the requested size

Use the [published Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)
at \(s=136279841\) and choose
\[
 h=2^{24},\quad r=13039323,\quad V=2^r-1,\quad
 v=aV,\qquad 2^{26}\le a<2^{27},\quad a\ {\rm odd}.
\]
Then \(2^{332192811}<n<2^{332192814}\), using
\((1-2^{-s})^2(1-2^{-r})^2>1/2\) for the lower bound.
These labels have 100,000,001 or 100,000,002 digits.
Only interval and operation counts were run at this size.

Compute \(G^{a^2}\) with at most 53 squares and 53 products.
For a base x, exploit \(V^2=(2^{r-1}-1)2^{r+1}+1\).
Build the repunit of length \(r-1\) in the exponent, using
\(2^{2j}-1=(2^j-1)(2^j+1)\) to double lengths and
\(2^{j+1}-1=2(2^j-1)+1\) to append a bit. Including the last
\(r+1\) squares and multiplication by x, this takes \(2r-1\)
squares and 38 products. Finish with \(2h-29\) squares.
The upper count is **59,633,101 producer squares and 91 products**,
then **272,559,682 verifier squares**. The theorem gives a
conditional limit for this multiplicative seed family. The actual
orders and prime status at this scale remain unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_binomial.py
~~~
