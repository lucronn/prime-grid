# One denominator for overlapping labels

Take any subset \(I\) of the \(N=2^{26}\) labels and put
\[
 M=332192807,\quad B=2^M,\quad k_i=29(3073+6i)^2,\quad
 L_i=Bk_i,\quad n_i=1+L_i,\quad A=\prod_{i\in I}n_i,\quad U=\varphi(A).
\]
A single ratio of integer counts returns the
[143-bit weighted readout](proth_cm58renew.md) with the exact
prime count and all positions when there are at most four.
The same denominator works for a count defined solely by
modular multiplication. The proofs allow shared and repeated
factors. An extension returns the entire prime vector in 8 MiB.

These are identities for the output. The integer counts remain
expensive. In particular the real counterpart of the full-vector
probe can omit every prime label with no effect on its first
\(2^{M+24}\) normalized terms. [Checks and timings](proth_cm58poleprobe.py)

## Affine perturbations of one global unit test

Write \(I_+\) for the prime labels. Every prime label \(n_i\) is
private. If it divided another label, their quotient would be one
modulo \(B\) and below \(2^{35}\), forcing equality. For \(J\subseteq I\)
write \(n_J=\prod_{i\in J}n_i\). For arbitrary integer \(a_i\) consider
\[
 {\cal P}(a)=
   \sum_{x\bmod A}\prod_{i\in I}\big([\gcd(x,n_i)=1]+a_i L_i\big).
\]
Then \({\cal P}(0)=U\). In the term choosing the second summand
on \(J\), the other tests require \(x\) coprime to \(A/n_J\).
The exact normalized expansion is
\[
 \frac{{\cal P}(a)}U=
 \sum_{J\subseteq I}\left(\prod_{i\in J}a_iL_i\right)
 \frac{n_J\varphi(A/n_J)}U,\qquad
 \frac{n_J\varphi(A/n_J)}U
   =\prod_{\substack{p\mid A\\p\nmid A/n_J}}\frac p{p-1}.
\]
Only primes whose entire support lies in \(J\) enter that product.
The denominator costs at most
\(\sum_{i\in J}\nu_2\varphi(n_i)\) powers of two.
The [valuation gap](proth_cm58gap.md) thus gives at least
51,353 powers of two per marked composite, at every term.
By privacy the prime factors split off exactly, giving
\[
 \frac{{\cal P}(a)}U=
       \prod_{i\in I_+}(1+a_i n_i)\,(1+2^{51353}\epsilon),
       \qquad \epsilon\in\mathbf Z_2.                         \tag{1}
\]

### A coefficient and an exact gcd version

Set \(a_i=z w_i\) with integer weights. The coefficient of \(z\)
in \({\cal P}\) and a second, simpler count are
\[
 V_1=\sum_i w_iL_i n_i\varphi(A/n_i),\qquad
 V_0=\sum_{\substack{x\bmod A\\\gcd(x,A)=n_i,\ i\in I}}w_iL_i
    =\sum_i w_iL_i\varphi(A/n_i).
\]
Each \(n_i\) is odd and is one modulo \(B\). Consequently
\[
              V_1/U\equiv V_0/U\equiv
               \sum_{i\in I_+}w_i\pmod {2^{51353}}.
\]
The exact gcd version can recognize an index from
\((\gcd(x,A)-1)/(29B)\) by an integer square test, the given
progression and membership in \(I\).

With \(q=67108879\), choose
\(w_i=1+2^{27}\sum_{j=1}^4 2^{29(j-1)}(i^j\bmod q)\).
The low 27 bits give the count. For up to four hits the remaining
four 29-bit fields give power sums without carries. Newton's
identities over \(\mathbf F_q\) recover the polynomial of their
indices, as in the [renewal decoder](proth_cm58renew.md).

### A product of small prime tags

Alternatively let \(q_i\) be distinct odd primes below \(2^{31}\),
assigned in order. With \(a_i=2q_i-1\) equation (1) gives
\[
 h=\nu_2{\cal P}(a)-\nu_2 U=|I_+|,\qquad
 \frac{\operatorname{odd}({\cal P}(a))}{\operatorname{odd}(U)}
          \equiv\prod_{i\in I_+}q_i\pmod{2^{124}}.
\]
Indeed \((1+a_i n_i)/2\equiv q_i\bmod2^{M-1}\).
Here \(\operatorname{odd}(v)=v/2^{\nu_2v}\).
At \(h\le4\) the product fits in 124 bits and its factors give
the positions. For 13,876,596 [screened labels](proth_cm58lowpart.md)
the first that many odd primes fit in 28 bits, so 112 bits suffice.
Both tag supplies follow from the Rosser–Schoenfeld upper bound
\(p_j<j(\log j+\log\log j)\) for \(j\ge6\). The valuation
difference is additional information in this version.

## A bilinear count and a real gap

Let \(B_A(y)=\#\{(x,z)\bmod A:xz=y\bmod A\}\). Then
\(B_A(1)=U\). For \(g=\gcd(x,A)\) there are \(g\) solutions
in \(z\) when \(g\mid y\), zero otherwise. Thus
\[
 B_A(y)=\sum_{g\mid(A,y)}g\varphi(A/g),\qquad
 \boxed{\ \frac1U\sum_{i\in I}w_i L_i B_A(n_i)
              \equiv\sum_{i\in I_+} w_i\pmod {2^{51353}}.\ }      \tag{2}
\]
For \(g\mid n_i\), the normalized summand \(g\varphi(A/g)/U\)
costs at most \(\nu_2\varphi(n_i)\) powers of two, as before.
A prime contributes \(L_i(1+n_i/L_i)=2L_i+1\).
This extends the [single-label product count](proth_diffusion_fareyheat.md)
to one modulus and a common denominator.

There is a separate exact real separation. For \(p^a\parallel A\)
and \(p^e\parallel n_i\), the local ratio of the bilinear count to
the unit count is
\[
       \begin{cases}
         e+1 & e<a,\\
         e+p/(p-1)& e=a .
       \end{cases}
\]
Indeed every gcd \(1,p,\ldots,p^{a-1}\) within the allowed powers
contributes \(\varphi(p^a)\) locally, and the full power contributes
\(p^a\). Thus \(J_i=B_A(n_i)/U\) equals \(2+1/L_i\) for a prime,
and is at least \(\tau(n_i)\ge4\) for a composite since proper
powers are [excluded](proth_diffusion_fareyfirst.md).
Consequently \(\sum_i w_i(2/J_i)^{173}\) rounds to the ordinary
integer sum over primes. The composite error is less than
\(2^{26+143-173}=1/16\). The prime deficit is bounded by
\(2^{26+143}\cdot173/(2\min L_i)\) from Bernoulli's inequality.

A uniform sample conditional on \(xz=n_i\bmod A\) would often
factor a composite. At each \(p^e\parallel n_i\) the probabilities
of \(\nu_p(x)=0\) and \(p^e\mid x\) are respectively
\(1/(e+c)\) and \(c/(e+c)\), with \(c=1\) or \(p/(p-1)\).
On any two distinct primes, the chance of a global trivial gcd
with \(n_i\) is at most
\((1+c_1 c_2)/((1+c_1)(1+c_2))\le41/81\)
since \(1\le c_i\le5/4\). Thus the proper-factor probability
is at least \(40/81\). Drawing unrestricted pairs and keeping
only hits has probability \(B_A(n_i)/A^2\le\tau(n_i)/A
\le 2\sqrt{n_i}/A\) per trial.

## A periodic probe giving every bit

Extend \(k_t=29(3073+6t)^2,\ y(t)=1+Bk_t\) to all integers.
Use the \(A\)-periodic sequence \(F(t)=B_A(y(t))/U\).
Let \(\pi^{1309}=2\) and work in \(\mathbf Z_2[\pi]\), a totally
ramified extension by Eisenstein. The following exact congruences
hold in its fraction field, and both left sides are integral.
\[
 \begin{aligned}
 B\sum_{t\ge0}\pi^t F(t)&\equiv\sum_{i\in I_+}\pi^i/k_i
                                            &&\pmod{\pi^N},\\
 B\sum_{t\ge0}k_t\pi^t F(t)&\equiv\sum_{i\in I_+}\pi^i
                                            &&\pmod{\pi^N}.
 \end{aligned}                                                    \tag{3}
\]
The second expression is a direct packed vector. The first permits
greedy decoding. At each successive position reduce the remainder
after division by \(\pi^i\) modulo \(\pi\). Subtract \(\pi^i/k_i\)
if that bit is one. Each \(k_i\) is odd. In ordinary integer
arithmetic, group \(t=j+1309l\) by \(j\) and use powers \(2^l\)
inside each group. The 1,309 groups need at most 51,268 bits
each, 8 MiB in total when packed to their required widths.

To prove (3), \(\nu_2 U<2^{55}\) by \(A<2^{(M+63)N}\),
so \(t\ge2^{66}\) contributes zero at the required precision
even after paying for \(U\). For smaller nonnegative \(t\),
\(y(t)<2^{M+143}\). A prime label \(n_i\mid y(t)\) would
divide \((3073+6t)^2-(3073+6i)^2\). The two linear factors are
smaller in absolute value than \(n_i\), forcing \(t=i\).

Otherwise every prime of \(g\mid(A,y(t))\) is a proper factor
of some composite label. The individual-prime estimate from the
[gap certificate](proth_cm58gap.md) applies to these primes
regardless of which labels contain them. Writing
\(v=\nu_2\varphi(g)\), it gives
\[
 v\le31+6460\log_2(\varphi(g)/2^v),\qquad
 M-v>\frac{M-31-6460\cdot143}{6461}>51272.
\]
Each normalized term of \(BF(t)\) is then divisible by
\(2^{51273}\), and \(1309\cdot51273>N\). When \(t=i\in I_+\),
\(BF(t)=2B+1/k_i\). These cases prove both congruences.
With \(\pi=2\) instead, the same reasoning gives a scalar probe
for the first 51,273 bits. Offsetting the progression is valid
on any block inside the label range.

### The real evaluation loses the visible terms

The formal series \(\sum_{t\ge0}F(t)Z^t\) has numerator
\(\sum_{t=0}^{A-1}F(t)Z^t\) and denominator \(1-Z^A\).
The second series in (3) applies \(29(3073+6Z\partial_Z)^2\).
At the positive real root \(\rho=2^{1/1309}\) the first rational
function equals
\[
                   -\sum_{t\ge1}\rho^{-t} F(-t).
\]
This follows by reversing a period and expanding at infinity.
Multiplying the negative sum by \(-(\rho-1)\) gives the mean
under a geometric law of mean \(\rho/(\rho-1)\), about 1,889.

Remove all prime labels and form \(F_-\) with the smaller
modulus. Then \(F(-t)=F_-(-t)\) **exactly** through
\(1\le t\le T=2^{M+24}\). Indeed the linear factors
\((3073-6t)\pm(3073+6i)\) are both nonzero, the sum by reduction
modulo six. Both have magnitude below \(2^{M+27}<n_i\).
Thus every removed prime has local normalized count one.
The omitted tail in the geometric law has probability
\(\rho^{-T}\), and the two real means differ by at most
\(2A^2\rho^{-T}\) using the trivial bounds on the counts.
This concerns access via the reverse values of \(F\). The dyadic
and real evaluations put their useful precision at different ends.

## Input cost and checks

A dense full product \(A\) needs about 2.79 decimal petabytes.
If a prime is present, even the first \(M\) ordinary low bits of
\(U\) vanish. The exact gcd readout can only see a prime label
on a uniform draw when the draw is divisible by that prime,
of probability at most \(N2^{-(M+28)}\) across the pool.
The finite proof of (3) bounds the required visits by
\(N+1309\nu_2 U\), still potentially above \(10^{19}\).
These output identities supply no measured full-size acceleration.

* Scanning all \(27,625=17\cdot65\cdot25\) residues verified
  the affine expansion, its tangent and the exact gcd count
  with overlapping factors. Direct enumeration of modular
  products at \(A=45,105,225,233\) verified all 608 targets.
  At 233 the two expansions of the periodic function agreed
  as exact rational numbers.
* At \(M=295\) the five prime indices were \(73,89,167,168,173\)
  and four composite controls were \(773,789,958,17819131\).
  The indices 773 and 958 share 37. All 511 nonempty subsets
  matched the three 143-bit ratios, the tag products and decoding.
  The full real score rounded correctly. This used verified
  factorizations and precomputed counts.
* The 2,950-bit control product had \(\nu_2 U=1487\).
  The replay used five groups and 8,460 visits to compute the
  first 1,024 bits both ways in (3). Both recovered exactly the
  five indices. The final replay took 0.455 internal CPU seconds,
  0.56 elapsed seconds and 33,423,360 peak resident bytes on
  one thread. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58poleprobe.py
~~~
