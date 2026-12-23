# One shared power and an exact prime coefficient

Use the [known prime](https://www.mersenne.org/primes/?press=M136279841)
\(P=2^p-1,\ p=136279841\). Take
\[
 s=59633129,\quad L=2^s P^2,\quad J=2^{26},\qquad
 N_j=1+(3j+2)L,\quad 0\le j<J .
\]
All 67,108,864 numbers exceed \(10^{100000000}\). Small factors
eliminate 58,954,855 of them, leaving **8,154,009**. Each remaining
number has an exact primality bit in the primitive Gaussian theta
series. The entire list's prime parity is a single coefficient.
Computing that coefficient efficiently remains open. A separate
certificate uses a single shared generating power across the labels.
The size of the shared modulus makes direct evaluation impractical.

[Replay](grid_record_linear.py) · [Divisor residues](grid_record_divisors.md) ·
[Earlier cubic grid](grid_seven_record.md) · [Its two generating powers](grid_record_powers.md)

## Trial screen

Write \(k=3j+2,\ B=2^s k\), so \(N_j=1+BP^2\).
Since \(s\) is odd, \(P^2=1\bmod3\) and \(k=2\bmod3\),
each \(N_j=17\bmod24\). Using \(2\le k<2^{28}\) and
\(P=2^p-1\) gives
\[
             2^{332192810}<N_j<2^{332192839}.
\]
For every prime \(3<q<P\), the rejected labels form a single strip
\(j=(-2-L^{-1})/3\bmod q\). The replay verifies each strip by
expanding \(L=2^{s+2p}-2^{s+p+1}+2^s\) independently and counts
survivors in blocks of \(2^{23}\) labels.

| Cutoff | Remaining |
|---:|---:|
| 13 | 38,616,088 |
| 32,767 | 10,868,338 |
| 1,048,575 | 8,154,009 |

The SHA-256 of the final mask with surviving labels marked one,
packed low bit first in increasing label order, is
**4a1db2196712d78572166fa3b28afd626ee6f91173f62a8c0393870c154bc2ac**.

## No proper powers on the grid

Suppose \(N_j=z^a\), \(a\ge2,\ z>1\). The residue modulo three
forces \(a\) odd, hence \(a\ge3\). We have \(B<P-1\), so
\(N_j<P^3\) and \(z<P\). Thus \(z-1\) is coprime to \(P\)
and divides \(B\). Since \(1+z+\cdots+z^{a-1}\) is odd, the entire
two-part of \(B\) divides \(z-1\). Consequently
\[
             2^s<z\le 1+B<2^{s+29}.
\]
This forces \(a>5\) from \(5(s+29)<332192810\) and \(a<7\)
from \(7s>332192839\), impossible.

## Reading the prime parity

In characteristic two set
\[
 \Theta_{\mathrm{prim}}(u)=
  \sum_{\substack{x,y>0,\ x\ \mathrm{odd},\ y\ \mathrm{even}\\
                   \gcd(x,y)=1}}u^{x^2+y^2}.
\]
For odd \(N>1\), an inert Gaussian prime divisor prevents a primitive
representation. Otherwise a primitive representation takes each split
prime power entirely on one side or its conjugate. Units fix the sign
and order convention, and conjugation pairs the possible choices.
The number of pairs is \(2^{\omega(N)-1}\). Thus a coefficient is
odd exactly for a power of a single split prime. Every prime on this
grid splits, and the power exclusion gives
\[
                  [u^{N_j}]\Theta_{\mathrm{prim}}=[N_j\text{ prime}].
\]

For \(0\le a<h\), let \(b\) be the final label below \(J\)
congruent to \(a\bmod h\), assuming such a label exists. Then
\[
 \boxed{\quad
 [u^{N_b}]\frac{\Theta_{\mathrm{prim}}(u)}{1+u^{3Lh}}
       =\bigoplus_{\substack{0\le j<J\\j=a\bmod h}}[N_j\text{ prime}].
 \quad}
\]
The previous term before \(a\) would have negative index. Taking
\(h=1\) gives the full query. A one followed by 26 child queries
at doubling \(h\) would identify a prime. A zero can hide an even
number of primes.

Direct evaluation still faces an enormous index. If \(\Theta\)
drops the gcd condition, Möbius inversion gives
\[
 \Theta_{\rm prim}(u)=
 \sum_{d>0\ {\rm odd\ squarefree}}\Theta(u^{d^2}).
\]
The raw expansion through \(N_b\) allows \(d\le\sqrt{N_b/5}\).
Only \(d\) coprime to \(3L\) can contribute on this grid. For each
such \(d\), \(d^2\mid N_j\) requires one residue of \(j\bmod d^2\).
Once \(d>8192\) it can affect at most one of the \(J\) labels.
This limits sharing by listing the square corrections. The
coefficient identity alone supplies no fast way to compute them.

## Shared generating power

For **any** \(0<B<P-1\) even, no proper divisor of \(N=1+BP^2\)
greater than one is \(\varepsilon=\pm1\bmod P\). Otherwise
\(N=(uP+\varepsilon)(vP+\varepsilon)\) for positive even \(u,v\).
Then \(P\mid u+v\), so \(u+v\ge2P\). But
\[
     B=uv+\varepsilon(u+v)/P
           \ge(2-1/P)(u+v)-4\ge4P-6 .
\]
The [stronger exclusion](grid_record_divisors.md) handles all
signed powers of two for the smaller multipliers used here.

For a unit \(w\ne1\bmod N\), the single congruence
\(w^{2^p}=w\bmod N\) proves primality. In fact \(w^P=1\).
Some prime divisor \(q\mid N\) sees a nontrivial \(P\)-th root,
since if \(w=1\bmod q\) the geometric quotient
\((w^P-1)/(w-1)\) is \(P\bmod q\), a unit. Then \(q=1\bmod P\),
forcing \(q=N\). Conversely, for prime \(N\) such roots exist by
cyclicity.

For a batch put \(M=\operatorname{lcm}_j N_j\) and choose a common
unit \(g\bmod M\). Three is always a unit. Compute
\[
 G=g^{2^sP}\bmod M,\qquad Y=G^{2^p}\bmod M .
\]
Reduce these two residues separately at each label. The proposed
root \(G^k=g^{(N_j-1)/P}\bmod N_j\) passes exactly when
\(G^k\ne1\) and \(Y^k=G^k\bmod N_j\).
For prime \(N_j\) the trivial-root probability with a uniform unit
is \(1/P\). A trivial root from a fixed base is inconclusive.

Starting with \(g^{2^s}\), take \(p\) squarings and divide by
that starting residue to obtain \(G\). The check needs another
\(p\) squarings for \(Y\). This is \(s+2p=332192811\) squarings
modulo \(M\), plus an inversion and small powers per label.
One saved root can be verified independently in \(p\) squarings
and a gcd.

For a set of \(H\) labels,
\[
                 M\ \ge\ \prod_j N_j/(J-1)! .
\]
For each prime \(q\) in the product choose a label \(i\) maximizing
its valuation. As \(q\nmid3L\), every other valuation is at most
\(v_q(j-i)\). The product of those absolute differences divides
\(i!(J-1-i)!\), proving the bound. For all screened survivors the
modulus needs more than
\[
 8154009\cdot332192810-26(J-1)=2708701417644852
\]
bits. One full-width residue alone takes over **338 terabytes**.
Batching reduces peak space while repeating the generating chain.

## Smaller shifts down to the scale of \(P^2\)

At this particular record prime the power exclusion holds for
**every** \(N=1+BP^2=2\bmod3\) with \(B=2^s k<P-1,\ s\ge3\)
and \(1\le k<2^{28}\). In fact for \(B<2^{657}\) it suffices
that \(B>0\) be divisible by eight, without restricting its odd part.

As above, if \(N=z^a\) take \(a\) to be an odd prime by absorbing
any remaining exponent into \(z\). Then \(z<P,\ z-1\mid B\) and
\(2^s\mid z-1\).

**Small multipliers.** For \(B<2^{657}\) we have \(9\le z\le2^{657}\)
and \(2^{2p-2}<N<2^{2p+657}\). In particular
\(414721<a<(2p+657)/3\). Since \(z^a=1\bmod P\) and \(1<z<P\),
the order of \(z\) modulo \(P\) is \(a\). Hence \(a\mid P-1\)
and \(2^{p-1}=1\bmod a\).

Now \(p-1=160\cdot851749\) with 851749 prime. The order of two
modulo \(a\) either divides 160 or is divisible by 851749. The
first case is excluded by the following checked factorization,
whose primes all lie outside the interval.
\[
 2^{160}-1=3\cdot5^2\cdot11\cdot17\cdot31\cdot41\cdot257
 \cdot65537\cdot61681\cdot414721\cdot4278255361\cdot44479210368001 .
\]
In the second case \(a=1\bmod(2\cdot851749)\). Testing those
integers for primality and \(2^{p-1}=1\bmod a\) leaves only
23,848,973 and 74,953,913. The replay encloses
\(2^{(2p-2)/a}<z<2^{(2p+657)/a}\) using real balls. The first
interval lies strictly between 2756 and 2757, the second strictly
between 12 and 13.

**Remaining shifts.** It suffices to consider \(s\ge29\) since
\(k<2^{28}\). Put \(h=B/(z-1)\le k\). We have
\[
              1+z+\cdots+z^{a-1}=hP^2 .
\]
Reducing modulo \(2^s\) gives \(a=h\bmod2^s\). Both are below
\(2^s\), since \(a<3p<2^{29}\). Thus \(a=h\).
Put \(v=v_2(z-1)\). Expanding in \(z-1\) gives
\[
 v_2(1+z+\cdots+z^{a-1}-a)=v+v_2(a-1)-1.
\]
The linear term has this valuation. For degree \(i\ge2\) use
\(\binom a{i+1}=a(a-1)\binom{a-2}{i-1}/(i(i+1))\) and
\(v_2(i(i+1))\le i\). The higher terms have strictly larger
valuation as \(v\ge3\). But \(v_2(a(P^2-1))=p+1\).
For \(a=3\) the left side is \(v<p\). For \(a\ge5\),
\(v<3p/5\) and \(v_2(a-1)<29\), again impossible.

## Checks

The replay compared shared powers with direct exponentiation and
FLINT primality on 518 scaled labels at seven Mersenne exponents
through 89. Base three certified all 35 primes. At \(p=13,\ s=3\)
it enumerated primitive Gaussian pairs for all 64 labels and
checked 127 subcolumn parities. The ordinary count marked seven
labels, the primitive count six. The extra label at \(j=26\) was
\(42939187841=11^2\cdot354869321\). The prime-count parity
at the record size and individual primality decisions remain open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_linear.py
~~~
