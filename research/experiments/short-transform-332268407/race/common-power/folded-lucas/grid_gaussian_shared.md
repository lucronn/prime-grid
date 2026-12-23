# One elliptic sequence for 8,388,608 possible primes

I constructed a family of **8,388,608 distinct 100,000,002-digit integers**. Each avoids all prime divisors through 33,554,432. One elliptic sequence supplies an integer V independent of the label and of the subset being searched. For any subset, the gcd of V and the product of the selected labels equals **exactly the product of the primes in that subset**. A 213-bit window of the gcd gives the count and locates up to two primes. [Replay](grid_gaussian_shared.py)

A direct implementation recovered all eight primes in 17 reduced batches. A full-width implementation at prize scale needs at least 324.99 decimal TB of aggregate residue storage for the entire family, even with maximal modulus sharing. Computing just the window cheaply remains open. The ordinary smaller-modulus Euler test is faster in the reduced runs.

## Candidate construction

Put \(r=23,\ k=3r+2=71,\ B=2^k,\ K=15B\), and define
\[
 W=\prod_{5<p\le 2^{25}}p,\quad s=117691511,\quad F=2^s,\quad L=FW,\quad
 C=901\prod_{j=0}^{r-1}(1+K^2 4^j).
\]
The product for W ranges over primes. For index \(0\le t<2^r\), let \(\epsilon_j=1\) for a set bit j of t and \(-1\) otherwise. Form
\[
 \alpha_t=a_t+b_t i=(30+i)\prod_j(1+iK2^j\epsilon_j),\qquad
 \pi_t=1+L\alpha_t,\qquad N_t=1+2La_t+L^2 C .
\]
Here \(i^2=-1,\ |\alpha_t|^2=C,\ N_t=|\pi_t|^2\). Every orientation has the same norm C. This avoids building a large least common multiple of varying order factors as in the [Pell batch](grid_pell_sharedexp.md).

The replay checks \(F>16W^2C,\ s\ge3k+1,\ L^2=1\bmod15\) and that W is coprime to 30. Since \(a_t=0,\ b_t=1\bmod15\), every label is 2 modulo 15. Each is one modulo \(FW\). Thus none has a prime divisor at most \(2^{25}\). W has 48,402,915 bits and C has 3,962. Interval arithmetic gives \(\log_{10}(L^2 C)=100000001.08503610897\ldots\). The other terms change this by less than \(2^{-90}\). All labels exceed \(2^{332192813}\). The position decoding below proves distinctness.

For scale only, the generic rough-number estimate \(e^\gamma\log(2^{25})/\log N\) gives one prime per 7.46 million trials or about 5.17 million independent tests for 50%. It would take 6.10 seconds per test on average over one year. This estimate does not model correlations between the rotations or the fixed norm. The full-size prime count is unknown.

## Why a single divisor would prove primality

Drop the subscript t and let \(G=F/2\). A proper factor of N congruent to 1 modulo G gives \(N=(1+Gx)(1+Gy)\) with positive x and y. Equating coefficients gives
\[
 x+y=4Wa+Gv,\qquad xy=4W^2C-v .
\]
Since \(|4Wa|<4W\sqrt C\) and \(G>8W^2 C\), positivity excludes \(v<0\). For \(v\ge1\), \(x+y\le xy+1\) contradicts these bounds. For \(v=0\), \(x+y=4Wa<4W\sqrt C=2\sqrt{xy}\), also impossible.

As an independent check, a prime N satisfies \(3^{(N-1)/2}=-1\bmod N\) by quadratic reciprocity. Conversely this equality forces every prime divisor to be one modulo the two-part of \(N-1\), hence one modulo G. The exclusion proves the equivalence.

## The elliptic test

Use the rational point \(P=(60,450)\) on
\[
 E:\quad y^2=x^3-225x,\quad T=(0,0),\quad
 [i](x,y)=(-x,iy).
\]
For every prime q dividing a label,
\[
                  [FWC/2]P=T\bmod q\quad\Longleftrightarrow\quad q=N .
\]

### Forward construction at a prime label

Suppose N is prime. Choose the orientation of i in the residue field such that \(1+L(a+bi)=0\). This is possible by the norm identity and \(0<|b|\le\sqrt C\). The endomorphism \([\pi]\) has degree N by composition with its conjugate and zero differential. Thus it is Frobenius times an automorphism fixing the origin. Only the units \(\pm1,\pm i\) occur here. Since \(\pi\equiv1\bmod4\), it fixes the four-torsion. Frobenius fixes the two-torsion and this excludes \(\pm i\), which exchange the points at \(x=\pm15\). It fixes a point of order four at \(x=15i\) since \(-2i=(1-i)^2\) and 15 is a square. This excludes \(-1\).

It follows that \([L\alpha]=\mathrm{Frob}-1\). All the F-torsion is rational, and the entire rational group is killed by \([LC]\) after composing with \([\bar\alpha]\). Its two-primary subgroup is exactly \(E[F]\) since W and C are odd. At these primes 3 and 5 are both nonsquares, so 15 is a square. P cannot be twice a rational point, as \(x(P)-15=45\) is a nonsquare. For any double of a finite point \((x,y)\) with \(y\ne0\), its abscissa minus 15 is \(((x^2-30x-225)/(2y))^2\). Thus the two-part of the order of P equals F.

To identify the final point, P is in the image of \([1+i]\). Indeed take \(r_0^2=x(P)=60,\ t_0=i(x(P)+y(P)/r_0)\). Then \(t_0^2-2i x(P)t_0-225=0\) and \(Q=(t_0,(1+i)r_0 t_0)\) is on E. The abscissa of \([1+i]Q\) is \((t_0^2-225)/(2it_0)=x(P)\). Choose the sign of Q to obtain P. Consequently \([LC/2]P\) lies in \([1+i]E[2]=\{O,T\}\) and is nonzero.

### Converse at any prime divisor

If the terminal equality holds modulo q, then \(H=[WC]P\) has exact order F. The point T is a double. Its zero abscissa and the duplication formula force \(-1\) to be a square modulo q. Thus \([i]\) is available over that field. In a relation \([u+iv]H=O\), write \((u,v)=2^d(u_0,v_0)\) with at least one odd component. Applying \([u_0-iv_0]\) gives \(F\mid 2^d(u_0^2+v_0^2)\), so \(d\ge s-1\). Hence \(2H,2iH\) generate the full \(G\)-torsion. The Weil pairing gives \(q=1\bmod G\), and the proper-factor exclusion finishes the proof.

## Computing the common integer

Normalize the abscissa by \(x/15=X/Z\). The initial ratio is 4. An ordinary differential ladder first computes \([WC]P\). Doubling and adding two points whose difference is P use
\[
 (X:Z)\longmapsto ((X^2+Z^2)^2:4XZ(X^2-Z^2)),\qquad
 (X:Z),(Y:D)\longmapsto ((XY+ZD)^2:4(XD-YZ)^2).
\]
The doubling coordinates cannot vanish together over any of the residue fields. Simultaneous vanishing in the addition would require equal abscissas with normalized square −1. The difference would then be O or T, contrary to its being P.

Set \(U_0=X^2-Z^2,\ V_0=X^2+Z^2\) and iterate
\[
            (U_{j+1},V_{j+1})=(V_j^2,\,2U_j^2-V_j^2).
\]
Direct substitution shows that two steps act on \(U/V\) as one abscissa doubling. With \(V=V_{2s-4}\), its vanishing is equivalent to \(x([FWC/4]P)^2+225=0\), which doubles to T. Each recurrence step is well-defined projectively in odd characteristic. All denominators can be avoided throughout. For any subset I,
\[
 \boxed{\gcd\left(V,\prod_{t\in I}N_t\right)=
              \prod_{\substack{t\in I\\N_t\ {\rm prime}}}N_t.}
\]
Each prime in the latter product divides only its own label by the exclusion, so the multiplicities are exact. The same formula works with the lcm as modulus.

## Reading a count and two positions

Let D be that gcd. The 213 bits starting at bit \(s+1\), with bit zero least significant, give
\[
             W^{-1}\left\lfloor D/2^{s+1}\right\rfloor
             =\sum_{N_t\ {\rm prime},\,t\in I}a_t \pmod{B^3}.
\]
Here \(W^{-1}\) is taken modulo \(B^3\), and the quadratic terms vanish by \(s\ge3k+1\). Put \(d_t=2t-(2^r-1),\ J=(4^r-1)/3\). Expanding the signed Gaussian product through degree two gives
\[
             a_t=30-15B d_t-15^3 B^2(d_t^2-J)\pmod{B^3}.
\]
For a single label this recovers \(d_t\) and hence t. For the sum, first divide by two and undo 15 modulo \(B/2\) to recover the prime count. Subtract 30 times this count and divide by B. Undo −15 modulo B and center to recover \(\sum d_t\). Subtract this contribution too, and undo the last coefficient to recover \(\sum d_t^2\). There is room since the three magnitudes are bounded by \(2^r,2^{2r},2^{3r}\). For two primes the squared difference is \(2\sum d_t^2-(\sum d_t)^2\). A larger count permits subdivision.

## Checks and the cost of the shared calculation

For the reduced experiment use \(r=4,\ W=7\cdot11\cdot13\cdot17\cdot19=323323\) from the [viewer](<../../../../../../Explore Prime Grid.html>). For each odd s from 207 through 237 and for 375, I used all 16 labels. The gcd and independent base-three criterion agreed on all 272 decisions.

| Prime positions | Values |
|---|---|
| Singleton batches \((s,t)\) | (209,13), (211,1), (215,15), (225,8), (227,13), (229,11) |
| Two-prime batch | (375,6), (375,7) |
| Empty batches | 10 |

An independent run checked the positive labels with FLINT primality and direct affine point arithmetic. The last two are 952-bit primes. Their gcd readout was \((2,-4,10)\), decoding to 6 and 7. All 65,536 possible subset readouts for the reduced s=209 labels were also checked independently, treating each subset as a supplied product. At full parameters the replay verifies the size inequalities and 57 synthetic readout cases. It does not compute the full-size gcd.

In one run the shared test took 0.832 CPU seconds, versus 0.0256 for the individual Euler tests. These timings compare implementations on small inputs. The full-size calculation would start with a 48,406,877-bit scalar followed by **235,383,018** recurrence steps. Two separate barriers apply.

### A raw low-word shortcut fails

At \(s=209\), the two subsets \(\{2,4,11,13\}\) and \(\{1,7,8,14\}\) have equal sums of a and equal sizes. They are the positive and negative parts of \((\epsilon_0\epsilon_3-\epsilon_1\epsilon_2)/2\). The two associated sign products pick the same coefficient because \(0+3=1+2\). Hence the two products of labels are equal modulo \(2^{2s}\). They use the same V. One gcd is the prime at 13 and the other is one. The bottom 418 bits of both inputs cannot determine the decisions.

The denominator itself also has predictable low bits. In the initial ladder cancel a common four after each addition. Adjacent odd and even multiples have respectively \(v_2(X)=2,\ Z\) odd and \(X\) odd, \(16\mid Z\), starting with P and O. The formulas preserve this by induction and each addition has exactly a common factor four at two. Thus \(U_0,V_0\) are odd, \(U_0=-1,\ V_0=1\bmod8\). After one step both are one modulo 16. Each further step raises the guaranteed precision by a bit, so \(V_{2s-4}=1\bmod2^{2s-1}\). The replay checks the normalized value at s=209. Omitting the normalization multiplies by powers of two, harmless for the odd gcd.

### How much modulus sharing is possible?

The full product exceeds 348.32 decimal TB. For any representation storing ordinary residues that determine the remainder of an arbitrary integer at every label, the lcm of its moduli must be divisible by the lcm of the labels. Otherwise adding the former lcm preserves the representation while changing a required remainder.

Here is a bound that accounts for overlaps even between millions of labels. For each odd prime p choose an anchor h maximizing \(v_p(N_h)\). For any other t with \(p^e\mid N_t\), \(e=v_p(N_t)>0\), one has \(p^e\mid a_t-a_h\) and \(p^e\mid b_t^2-b_h^2\). The smaller of the valuations of \(b_t\pm b_h\) is at most \(v_p(b_t)\). Consequently \(\alpha_t\) agrees with \(\alpha_h\) or \(\bar\alpha_h\) modulo at least \(p^{\max(0,e-v_p(b_t))}\).

For agreement with \(\alpha_h\), cancel the common factors to charge this power to
\[
 \operatorname{Im}\prod_{j\in D}(1+iK2^j\epsilon_{h,j}),
\]
where D is the nonempty set of differing bits. For agreement with \(\bar\alpha_h\), charge it to
\[
 \operatorname{Im}\left[(30+i)\prod_{j\in S}(1+iK2^j\epsilon_{t,j})\right],
\]
where S is the set of equal bits. Indeed the difference factors as the common Gaussian multiplier times twice i times the indicated integer, up to sign. The common multiplier cannot have both components divisible by p, since that would make \(N_t=1\bmod p\). The first integer is nonzero by its lowest binary term and the second is odd. For fixed p each set D or S identifies t from h, so each indexed product is charged at most once at that prime. The first family can identify globally opposite signs since they just negate the integer.

Write \(H=2\cdot3^{r-1}\sum_{j=0}^{r-1}(k+4+j)\). Each rotation factor has log magnitude below \(k+4+j\), and each bit is present with either sign in \(2\cdot3^{r-1}\) subproducts. The loss in bits from product to lcm is therefore below
\[
 H/2 + H + 5\cdot3^r + 1981\cdot2^r
       =186702541446389 .
\]
The last term covers every \(|b_t|<2^{1981}\). Thus the lcm needs over **324.99 decimal TB**. Even one full residue write at each recurrence step at 320 GB/s would take over **7,580 device-years**, omitting the initial scalar, reads and arithmetic. This traffic estimate applies to that implementation. A direct way to compute the 213 bits of the gcd without reconstructing the full sequence of residues would bypass it.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_shared.py
~~~
