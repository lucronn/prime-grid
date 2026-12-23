# An exact quarter-length check for \(3\cdot2^m+1\)

For \(m\ge9\) let \(s=\lceil m/4\rceil\) and \(N=1+3\cdot2^m\).
An arbitrary seed x proves primality if \(x^{2^{s-1}}=-1\bmod N\).
This needs no extra test for odd order, and includes the endpoint \(4s=m\).

At \(m=332192808\) the [general binary schedule](suffix.md) requires
83,052,759 verification squarings. The new length is **83,048,201**,
saving 4,558, or 0.00549%. Producing the seed by ordinary powering
adds the same number of operations to the prefix. The [verifier](suffix.py)
accepts the improved length when passed the explicit order argument s.

[Experiments](principal_quarterthree.py) · [Earlier mixed order method](mixed_suffix.md)

## Divisors

More generally, take \(A\ge3,\ A\le m\le4A,\ R=2^A\).
A prime divisor \(q\equiv1\bmod R\) must be N itself. Indeed
\(-3\equiv 2^{-m}\bmod q\) is a square since q is 1 modulo eight.
Quadratic reciprocity gives \(q=1\bmod3\). Thus a proper q gives
two factors \(1+3Ru,\ 1+3Rv\) with \(1\le u\le v\).
This is too large if \(m<2A\). Otherwise put
\[
 b=3\cdot2^{4A-m},\qquad u+v=wR,\qquad 3uv+w=2^{m-2A}.
\]
Here w is a positive integer by expansion of N. Consequently
\[
 u^2-wRu+R^2/b=w/3 .
\]

Define \(E_0=R,\ E_1=u,\ E_{i+1}=wE_i-E_{i-1}/b\) and
\(H_i=b^{\lfloor i/2\rfloor}E_i\). For \(x=H_{i-1},h=H_i,y=H_{i+1}\)
put \(d=b^{i\bmod2},c=b/d\). The recurrence and its determinant give
\[
 x+y=dwh,\qquad xy=(d/c)h^2-dw/3,\qquad
 (3hx+1)(3hy+1)=1+9(d/c)h^4.
\]
The first identity makes every H integral. The second follows since
\(E_i^2-E_{i-1}E_{i+1}=w/(3b^{i-1})\).

Every even term is \(\pm R\bmod3\). An odd zero at \(i\ge3\)
would give \(y=-x\) and \(x^2=bw/3\).
Reversing the recurrence from this zero gives
\(R=x U_i(\sqrt b\,w)\), where \(U_0=0,U_1=1,U_{j+1}(z)=zU_j(z)-U_{j-1}(z)\).
Indeed \(b^{j/2}E_j\) obeys this constant-coefficient recurrence
with parameter \(\sqrt b\,w\) and equals \(H_j\) at even indices.
For odd i, \(U_i\) is an integer polynomial in \(bw^2\) with
constant coefficient \(\pm1\). If b or w is even it is odd and
greater than one, since \(bw^2\ge6\) gives strictly increasing
positive terms. It cannot divide R. Otherwise \(b=3\) and w is an
odd square dividing \(R^2\), hence \(w=1\). Then \(u+v=R\) and
\(uv=(R^2-1)/3>R^2/4\), impossible.

With no zero, the third identity forces all H positive. At the
first change of sign the two integral factors would have opposite
signs. However \(z_i=E_i/E_{i-1}\) starts at \(z_1\le w/2\) and
\[
 z_{i+1}-z_i=-f(z_i)/z_i,\qquad f(z)=z^2-wz+1/b,
 \qquad f(z_1)=w/(3R^2)>0.
\]
While positive the ratios therefore decrease by at least
\(f(z_1)/z_1\), a contradiction. This proves the divisor claim.
A seed reaching minus one forces order exactly \(2^s\) at each prime
factor, so the claim with \(A=s\) proves the certificate.

## Shared calculation

For exponents \(m\equiv1,2\bmod4\) in \([A,4A]\), each prime label
is 2 or 3 modulo five. Hence 5 is a nonsquare there. For a nonempty
subset with product P and maximum exponent T, the prime product is
\[
 \frac{\gcd(P,5^{3\cdot2^T}-1)}
      {\gcd(P,5^{3\cdot2^{A-1}}-1)}.
\]
The intervening factors \(5^{3\cdot2^{j-1}}+1\) require order divisible
by \(2^j\) at odd prime divisors. None can come from a composite label
by the divisor claim. At a prime label the factor at \(j=m\) vanishes
by Euler's criterion. Odd divisors in the lower GCD retain their
multiplicities because subsequent doublings add factors congruent to
two there. The formula does not need pairwise coprimality.

The replay checked 952 proper divisors of 86 composites in 92 complete
factorizations. On 504 values of m it tested both signs of each
constructed seed, a unit control and rejection of a too-short check.
All 13 primes supplied successful seeds. On 47 batches the shared
formula matched individual base-five powers and FLINT primality
across 1,833 label occurrences including 110 prime occurrences.
All 47 required cancellation. The existing check_suffix.py replay
also passed its stored controls, including 2,279 seed trials.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_quarterthree.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B check_suffix.py
~~~
