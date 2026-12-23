# A shared line calculation for Mersenne candidates

For integer \(h\ge0\), put \(p=2h+3,\ B=2^h,\ M=2^p-1\) and \(T_a=a(a+1)/2\). Then
\[
 \boxed{M\text{ is prime}\quad\Longleftrightarrow\quad
 b^2-T_a=B^2,\quad 0\le a<b
 \quad\text{has only }(a,b)=(0,B).}
\]
A single line calculation covers many exponents. It compressed 1,710,194 offset checks into 65,536 lines on a small range. This still leaves \(2^{166666668}\) lines for the full exponent range 335,544,235 through 500,000,000. The simpler shared root calculation was faster in the measured small cases.

The short form of the calculation produced **22,894 additional verified composite inputs**, leaving **7,499,997** on the [previous Mersenne list](principal_mersenne_nine.md). Each has a second solution with a compact description. Direct modular powers found the same inputs faster. These small divisors fall inside the sieve depth already credited in the discovery estimate.

[Exact decision and compression controls](principal_triangular.py) · [Shared lines](principal_triangular_lines.py) · [Prize-size witnesses](principal_triangular_rotations.py) · [Independent archive transfer check](principal_archive_crt.md)

## Why the count works

Set \(x=2a+1,\ y=2b\). The equation becomes
\[
 x^2-2y^2=-M,\qquad 0<x<y.
\]
Conversely reduction modulo eight forces x odd and y even. Each prime divisor q of M splits in \(\mathbb Z[\sqrt2]\) since two has odd order modulo q. The ring is norm-Euclidean by rounding the rational coefficients of a quotient to the nearest integers. The unit \(1+\sqrt2\) has norm −1 and generates the units up to sign. Indeed for a unit in the open interval from 1 to \(1+\sqrt2\), the difference of the two embeddings would have magnitude less than \(2\sqrt2\), forcing the irrational coefficient to vanish.

For \(q^e\parallel M\) distribute the e copies between the two conjugate prime ideals, giving \(e+1\) choices. A generator of norm −M can be taken positive at the first real embedding. Multiplying it by \(3+2\sqrt2\) translates
\[
 s=\log((x+y\sqrt2)/\sqrt M)
\]
by \(2\log(1+\sqrt2)\), and negative conjugation reflects s. Thus each conjugate pair has one representative with \(0<s<\log(1+\sqrt2)\), equivalently \(0<x<y\). The endpoints would give \(x=0\) or \(x=y\), impossible as \(M=7\bmod8\). There are \(\tau(M)/2\) solutions.

The primitive solutions with \(\gcd(x,y)=1\) put every prime power entirely on one side. They number \(2^{\omega(M)-1}\) for \(\omega\) distinct prime factors. Their **parity** is also an exact prime indicator because M cannot be a higher prime power. An even power fails modulo eight, and for odd \(d>1\) and odd \(v>1\), the quotient \((v^d+1)/(v+1)\) is odd and greater than one.

The same fixed series therefore tests every exponent. Sum \(z^{b^2-T_a}\) over integers \(0\le a<b\) with \(\gcd(2a+1,b)=1\), reducing coefficients modulo two. The coefficient at \(4^h\) is the answer bit. Every coefficient is finite because \(b^2-T_a>b^2/2\).

## One 2-adic expansion for all heights

Put \(c=b-B\), so \(0\le c<(\sqrt2-1)B\). Let \(g(c)\) be the unique even 2-adic solution of \(g(g+1)=2c^2\). The derivative is odd. For \(c>0\) let \(v=v_2(c)\). Every solution has
\[
 a(a+1)=2c^2+4Bc,\qquad
 a\equiv g(c)\ \text{or}\ -1-g(c)\pmod{2^{h+v+2}} .
\]
At most one nonnegative representative lies below b since the two least residues sum to \(2^{h+v+2}-1\). Taking the smaller and checking the integer equation suffices. One expansion through the largest \(h+2\) works for every height by using \(4B\) as the modulus. The final check matters. At \(p=7,\ B=4,\ (a,b)=(1,5)\), checking \(a(a+1)=2c^2+4Bc\) only modulo \(B^2\) would wrongly admit the point.

One can also extract a possible height directly. For a fixed positive c with j bits, any admissible height has \(h\ge j+1\) and \(h\ge2v+1\), since the even member of \(a,a+1\) has valuation \(2v+1\) and \(a+1\le b<2^{h+1}\). Starting at such a lower bound L, consider the interval
\[
 L\le h\le 2(L+v)-j-1.
\]
Throughout it \(a^2\le 2c^2+4Bc<2^{2(L+v)+2}\), so the same smaller representative modulo \(2^{L+v+2}\) applies to every h. Test whether \(T_a-c^2=2^{h+1}c\) and read h from the bit lengths. Advance past the interval.

On heights 1 through 20 the direct integer square test, shared root table, and interval extraction gave identical sets. All 66 solutions, including 64 primitive ones, matched the factorization counts. All 20 decisions agreed with FLINT and Lucas–Lehmer, with six prime inputs. For \(p=11\), the extra point is \(a=14,\ b=19\). The 868,659 positive offset visits reduced to 434,334 roots and 618,782 interval probes. Direct enumeration, vectorized shared roots and scalar interval extraction used 0.098, 0.018 and 0.306 CPU seconds respectively. The implementations differ in vectorization.

### Why two simple compressions fail

Take \(h\ge3\). For \(0\le a<B\), \(T_a\bmod B\) is a permutation. A collision would imply \(2B\mid(a-a')(a+a'+1)\), where just one factor is even and both have magnitude below \(2B\). Thus every c survives the first h bits. Over any field, the matrix \([T_a=c^2\bmod B]\) on these columns and all admissible offsets has rank
\[
 1+\sum_{0\le 2j<h}2^{\max(h-2j-3,0)} .
\]
Each row is a unit vector. Every square has a representative between 0 and \(B/4\) by sign and translation by \(B/2\) for \(h\ge3\). Count nonzero squares by their even valuation and the odd squares modulo the remaining power of two. At three or more bits the odd squares are precisely 1 modulo eight. In particular the odd offsets below \(B/4\) alone give an identity minor of size \(B/8\). A separable sum of a-only and c-only products needs that many terms for the full low-bit test.

Even reading the bits of a and c together from low to high, a deterministic device testing \(T_a=c^2\bmod B/2\) on even a needs at least \(2^j\) states after \(j=\lfloor h/2\rfloor-1\) bits for \(h\ge5\). Use prefixes \(d,\,g(d)\bmod2^j\) with \(0\le d<2^j\). For either continuation \(c=d\) or \(d+2^j\), the accepted even a below B is unique modulo B. Put \(u=1+2g(d)\) and \(\Delta=g(d+2^j)-g(d)\). Then
\[
 \Delta(u+\Delta)=2^{j+2}d+2^{2j+1},\qquad
 \Delta=2^{j+2}d/u+2^{2j+1}\pmod{2^{2j+2}} .
\]
Here \(2^{j+2}\mid\Delta\), and \(d\mapsto d/u(d)\) preserves the valuation of differences because \(u(d)-u(e)\) is divisible by \(4(d-e)\) in the 2-adics. The deltas are all distinct modulo \(2^{2j+2}\). Merged states would force the same pair of accepted high words and therefore the same delta. These bounds apply to intermediate compatibility tests. They leave open a direct way to compute the single coefficient.

## One line per low word

For heights \(L\le h\le H\) put \(s=2\lceil(H+3)/3\rceil\), requiring \(s\le L\), and \(D=2^{s/2}\). Choose the sign of x so that \(x=1\bmod4\), retaining \(0<|x|<2b\). Fix \(r=b\bmod 2^s\) and set \(\xi=1+2g(r)\). Since \(x^2=1+8b^2-8B^2\),
\[
 x=\xi+8r\,\xi^{-1}(b-r)\pmod{2^{2s+2}}.
\]
Squaring the right side gives the same square modulo \(2^{2s+3}\). The sum of the two signed roots is twice an odd number, giving the stated modulus.

Find \(1\le u\le D,\ |v|\le4D\) such that \(8ur/\xi+v=0\bmod 4D^2\). The Euclidean algorithm on the slope modulo \(4D^2\) stops at the first remainder at most \(4D\). Its absolute slope coefficient is at most D since its product with the preceding remainder is at most \(4D^2\). Then
\[
 ux+vb=C,\qquad C=\operatorname{center}_{2^{2s+2}}(u\xi+vr).
\]
This is an exact integer line because \(|ux+vb|<6\sqrt2 D\,2^H<2^{2s+1}\). All heights in the interval use the same line. Write \(N=8u^2-v^2\ne0,\ W=vx+8ub\). The only possible points satisfy
\[
 W^2=8C^2-N+N2^{2h+3},\qquad x=(8uC-vW)/N,\quad b=(uW-vC)/N .
\]
Check both signs, integrality, the low word, and the original inequalities.

Six overlapping ranges agreed with full enumeration. At \(16\le h\le21\), 49,585 of 65,536 lines fell outside the size bound. The remaining lines recovered 56 points. The 105 lines with \(8C^2=N\) supplied 16 points. The other 15,846 supplied 40. Line construction and checking took 0.089 CPU seconds, compared with 0.033 seconds for the vectorized root method through height 21. At the narrow prize interval 332,192,807 through 332,268,407 the line bound still needs 110,756,138 prefix bits. The [higher-degree method for a different representation](principal_eta_seven.md) also faces an exponential number of prefixes.

## Testing the special lines at prize size

When \(8C^2=N\), divide out the common gcd and change the overall sign so that \(u>0\). Then \(4\mid v\) and \(u^2-2(v/4)^2=C^2\). The primitive triple has u and C odd and \(\gcd(u,v/4)=1\). Substitution of \(W=\pm 8CB\) into the point formula shows that \(|C|\mid M\). Indeed integrality of \(2b\) gives \(|C|\mid v/4\pm 2uB\), and squaring gives \(|C|\mid u^2(1-8B^2)\). If \(|C|=1\), the transformation is by a norm-one unit and possibly reflection, yielding only the original point in the fundamental domain.

For a direct prize-size test choose \(q=22p+1\) prime. The necessary condition \(q=\pm1\bmod8\) and avoiding multiples of three require \(p=1\bmod12\). The joint sieve gave 264,597 prime pairs. Each q has exactly one representation \(q=2v_0^2-u_0^2\), \(0<u_0<v_0\), by the same norm argument. The enumeration uses even \(v_0\), odd \(u_0\) and \(2v_0^2-u_0^2=23\bmod264\), which depends only on the residues of both coordinates modulo 66 with these parities.

Set \(t=2B\). Test \(tu_0+\epsilon v_0=0\bmod q\) for either sign. Squaring shows that a sign exists exactly when \(2t^2=1\bmod q\), since \(2v_0^2=u_0^2\bmod q\). For a hit form
\[
 U=u_0^2+2v_0^2,\quad V=2\epsilon u_0v_0.
\]
If \(2|V|>U\), replace the pair by \((3U-4\epsilon V,3V-2\epsilon U)\). This multiplies by a norm-one unit and gives \(0<2|V|<U\). The original ratio \(|V|/U\) is below \(2/3\), so one adjustment suffices. The hit congruence makes the two coordinates of \((1+t\sqrt2)(u_0+\epsilon v_0\sqrt2)\) divisible by q. Squaring only the second factor preserves this divisibility. Thus
\[
 x'=(U+2Vt)/q,\quad y=(V+Ut)/q,\qquad U^2-2V^2=q^2 .
\]
Since \(U>q,\ U>2|V|,\ t>4q\), one has \(y>t\) and \(0<|x'|<y\). This proves the extra point with \(a=(|x'|-1)/2,\ b=y/2\) using only small coefficients and a power of two. The replay expanded 17 small controls across both signs and both unit choices.

There were 23,970 hits and 22,894 new exclusions. Every prime pair agreed with independent FLINT powering. Every hit passed an independent trace recurrence, primality tests for p and q, and symbolic divisibility checks. For instance \(p=335551441,\ q=7382131703,\ U=7841479753,\ V=-1869884520\). Enumerating the norms and matching the signs took 0.190 CPU seconds versus 0.078 seconds for ordinary powers after the common sieve.

### Recovering the line from low digits

Each hit has \(c=b-B=V/(2q)\bmod 2^{70}\). The code checked two recoveries from these supplied digits.

* From 67 bits, let r be the residue and \(R=2^{67}\). For some integer z,
  \(\left|r/R-z/q\right|=|V|/(2Rq)<1/(2\sqrt2 R)<1/(2Q^2)\)
  with \(Q=11000000001\). Here \(\gcd(V/2,q)=1\). Thus \(z/q\) is a convergent and the next denominator exceeds Q by the lower error bound \(1/(q(q+q_{\rm next}))\). Euclidean division recovers q and V, then \(U=\sqrt{q^2+2V^2}\) and \(p=(q-1)/22\).
* From 70 bits, use the short line calculation directly. Put \(\eta=\pm1\) so that \(\eta U/q=1\bmod4\). The low-word slope is \(4\eta V/U\) modulo \(2^{72}\). Thus \(4\eta Vu+Uv\) is divisible by \(2^{72}\). Its magnitude is at most \(4\cdot 2^{35}(U+|V|)<2^{72}\), so the slopes are identical. Dividing out the content returns \((U,-4\eta V,\eta q)\). Here the low word and the supplied factor guarantee the small constant in this line, even though 70 bits are far below the width required for arbitrary inputs.

All 22,894 triples were recovered by both routes. In 11,401 cases c was odd, and the largest \(v_2(c)\) was 13. These low words came from actual hits. Finding the words cheaply without prior knowledge of hits is the unresolved part.

The remaining exponents sum to 3,131,495,270,140,753 and have no possible prime divisor of their Mersenne numbers below \(24p+1\). The replay checks the following SHA-256 values.

| Data | SHA-256 |
| --- | --- |
| Sorted rows p U V, space-separated with LF | ea902293fb6a5b5feb25e1b744584a369de5d8105eb8803f9af0abf08860ced2 |
| New exponents, little-endian uint32 | a5cfbb8da891c9afea5a0aedd7f5ce590a62059030522e8ccbfc650290f249a8 |
| Remaining exponents, little-endian uint32 | 9beec3e5cd64b7f58915b5c007226ac6cbfd62ba63d026075c6c20542a1923b7 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_triangular.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_triangular_lines.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_triangular_rotations.py
~~~
