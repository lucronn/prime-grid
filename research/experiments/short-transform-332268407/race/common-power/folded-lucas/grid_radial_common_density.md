# A 96-bit common multiple for 920,562 candidate positions

Each position has the form \(n_a=1+2qka\), where a single certified
prime \(q\) and a single random integer \(k\) serve every position.
The scales \(a\) divide a 96-bit number \(W\), so all \(n_a-1\)
divide \(2qkW\). With one draw of \(q\) and **62 independent draws of
\(k\)**, the probability of at least one prime among the batches
exceeds **50.2857114%**. Every label has between 100,000,001 and
100,000,014 decimal digits.

The [replay](grid_radial_common_density.py) checks the finite counts
and probability bounds. The 62 batches comprise 57,074,844 positions
before removing repetitions or composites. The bound is for existence.
The [order calculation](grid_radial_common.md) gives a one-base
procedure for locating and proving a prime, along with its costs.

## Sampling rule

Set \(N=332192810,\ X=2^N,\ H=2^{44}X,\ s=110731752,\ D=2^s\).
Use the recursive distribution below to draw one prime \(D\le q<2D\).
Put
\[
 W=\operatorname{lcm}(1,\ldots,70)=79211881234889091923261227200,
 \qquad \mathcal A=\{a:a\mid W,\ 1\le a\le2^{35}\}.
\]
There are 920,562 choices. For \(K=\lceil X/(2q)\rceil\), draw \(k\)
uniformly from \(K\le k<256K\), retrying multiples of \(q\).
All labels satisfy \(X<n_a<H\), since \(X\le2qK<X+2q<2X\).
Also \(q^3\ge2^{2446}X\). No independence between positions in
one batch is assumed.

The interval contains \(R=255K\) integers before the retry. We first
work with this full interval. Write \(Y\) for the number of prime
labels, and \(w=(N-1)\log2,\ v=\log H\). All unmarked logs are natural.

## Drawing the prime step

Use levels 1 through 11 of the [recursive prime generator](grid_circle_recursive.md),
starting at \(s\) and replacing each exponent \(b\) by
\(\lfloor b/3\rfloor+1\). The resulting exponents are

~~~text
110731752, 36910585, 12303529, 4101177, 1367060, 455687,
151896, 50633, 16878, 5627, 1876.
~~~

The last level draws a uniform prime by rejection from the odd numbers
in its dyadic interval. The modulus-120 estimate used in the recursive
proof gives more than \(2^{1876-12}\) primes there. At the other ten
levels take modulus 120, group size \(\lfloor b/128\rfloor\), and 31
groups. Use the two exact circle-mark reads, independent witnesses
and at most 64 attempts per child before regenerating the child.
The [integer and interval checks](grid_radial_common_density.py)
verify the space, discrepancy and success inequalities at these
exponents. The smallest intermediate lower bound exceeds 0.49097
conditional on a good child. The probability of a bad child is below
\(2^{-32}\), and \(2^{-32}+0.51^{64}<2^{-31}\) bounds a failed block.

The [output-bias argument](grid_circle_recursive.md#success-retries-and-the-output-distribution)
adds at most 44 bits to the bound on a single output probability at
each level. In brief, at most two candidate child primes divide the
output minus one. The chance of seeing that output on a grid of length
\(L<2^{25}\) and index period \(M\) is at most \(L/M\), with
\(1/M<4\cdot120\cdot2^{b_{\rm child}-b}\). Sum over 64 attempts and
the geometric series of blocks. The resulting multiplier is at most
\(2\cdot64\cdot4\cdot120\cdot2^{25}/(1-2^{-31})<2^{44}\).
Thus each individual top step has probability at most \(2^{452}/D\).
The proof permits computing the exact reads by direct enumeration.
Generating such a step efficiently is a separate cost.

## Prime probability for one scale

For \(m=2a\) and the usual sum of prime logs \(\theta(y;m,c)\), put
\[
 E_m(q)=H^{-1}\sup_{y\le3H}
 |\varphi(mq)\theta(y;mq,1)-\varphi(m)\theta(y;m,1)|.
\]
All possible \(q\) are prime and lie in a single dyadic interval.
Use the [maximal character estimate](grid_circle_vaughan.md#a-maximal-estimate-on-one-scale)
at scale \(H\). A fixed twist modulo \(m\le2^{36}\) in place of 120
enlarges the short complete-period estimates by at most \(2^{30}\).
There are at most \(2^{36}\) twists. The large-sieve bound is unchanged
since the twist has magnitude at most one, and \(q>m\).
The nonprincipal characters modulo \(q\) are primitive. Weighting
their sum by the bound on one step probability, as in the
[single-scale argument](grid_circle_recursive.md#bound-the-bias-of-a-recursively-chosen-q),
gives, with \(\ell=2+\log(4H)<2^{28}\),
\[
 \mathbb E E_m(q)
 \le 2^{452+36+12+30}\ell^6
 (D^2H^{-5/6}+D^{-1}+H^{-1/24}+DH^{-1/2})
 +2^{36}H^{-0.65}\log H < 2^{-2000}.
\]
Indeed each term in parentheses is at most \(H^{-1/24}\), and
\(2D<H^{0.35}\). Markov's inequality and a union bound over fewer
than \(2^{20}\) scales give \(E_{2a}(q)\le2^{-200}\) for all scales
except on a set of steps of probability below \(2^{-1000}\).
Fix such a good step.

For \(a>1\), the relevant interval of the class 1 modulo \(mq\) is
\((y_0,y_1]\), where
\[
 y_0=1+mq(K-1),\qquad y_1=1+mq(256K-1).
\]
Its length is \(mqR\ge255X\), with \(y_0>X/2,\ y_1<H\) and
\((y_0+y_1)/(y_1-y_0)\le257/255\). The explicit small-modulus bound
at both endpoints is
\[
 |\theta(y;m,1)-y/\varphi(m)|<y/(160\log y).
\]
Here \(4\le m\le2^{36}\), and \(w\) exceeds both \(\log(8\cdot10^9)\)
and \(0.03\sqrt{2^{36}}(\log 2^{36})^3\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=4)

The two \(E_m\) errors divided by interval length total below
\(2H2^{-200}/(255X)<2^{-150}\). Divide the log-weighted lower bound by
\(vR\) and use \(q/\varphi(q)>1\). With \(C(a)=2a/\varphi(2a)\),
\[
 \Pr(n_a\text{ prime}\mid q)\ge
 \frac{C(a)(1-2^{-150})-(257/255)\,2a/(160w)}{v}.
\]
The numerator is positive since \(\varphi(2a)\le a\le2^{35}\).
Omit \(a=1\) from this lower bound to stay in the cited theorem's
modulus range. The exact divisor enumeration gives
\[
 S=\sum_{\mathcal A} C(a)=3587255.403571496\ldots,\quad
 T=\sum_{\mathcal A} a=6270607477592862.
\]
Consequently
\[
 \mathbb E Y\ge
 \mu=\frac{(S-2)(1-2^{-150})-(257/255)\,2(T-1)/(160w)}v
 >0.0140892591 .
\]

## Correlation between two scales

Take \(z=R^{0.499}<q\), using \(R<2^{N-s+8}\). For \(a\ne b\)
let \(\nu(p)\) count the forbidden residues of \(k\bmod p\) for
the product \(n_a n_b\). At 2 it is zero. At odd \(p\le z\)
it is zero when \(p\mid a,b\), one when \(p\) divides exactly one
of \(a,b\) or when \(p\nmid ab,\ p\mid a-b\), and two otherwise.
Set
\[
 G=\sum_{\substack{d\le z\\d\ \mathrm{squarefree}}}
             \prod_{p\mid d}\frac{\nu(p)}{p-\nu(p)} .
\]
The [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
on primes with \(\nu(p)>0\) give
\[
 \Pr(n_a,n_b\text{ both prime}\mid q)
 \le G^{-1}+z^2(1+\log z)^2/R.
\]
Both labels exceed \(z\). As in the [window proof](grid_circle_windows.md#probability-that-a-window-works),
the rounding error at a pair \(d,e\) of squarefree sieve indices
is at most \(\tau(d)\tau(e)\) by the number of forbidden residue
classes modulo their least common multiple. The weights are bounded
by one and \(\sum_{d\le z}\tau(d)\le z(1+\log z)\).

Let \(F\) be the product of odd primes dividing \(a-b\) and coprime
to \(ab\), and put \(J(a,b)=F/\varphi(F)\). Sum \(1/(uv)\) over
\(uv\le z,\ (u,2aF)=(v,2b)=1\), grouping terms by the radical of
\(uv\). Dropping the size cutoff within each group bounds its local
factor by zero, \(1/(p-1)\) or
\((1-1/p)^{-2}-1\le2/(p-2)\) according to \(\nu(p)\).
Hence \(G\) dominates this harmonic sum. Restoring the excluded
prime powers in each variable costs at most \(C(a)C(b)J(a,b)\).
The unrestricted sum is at least \((\log z)^2/2\) by integration.
It follows that
\[
             G^{-1}\le\frac{2C(a)C(b)J(a,b)}{(\log z)^2}.
\]

## Bounding all pairs without a quadratic scan

Use the nine odd primes through 29 and the period \(P=3\cdot5\cdot7\cdot11\).
For any ordered pair form a mask \(M\) of those nine primes satisfying
\[
 p\nmid ab,\qquad p\nmid P\ \text{or}\ a\equiv b\bmod p .
\]
Every prime of \(F\) below 31 belongs to \(M\). Let \(U(M)\) be the
product of \(p/(p-1)\) taken in increasing prime order from the
allowed set \(M\cup\{p\ge31\}\) until the next prime would put the
product of the primes above \(2^{35}\). Since \(F\le |a-b|<2^{35}\),
replacing its sorted primes by the earliest allowed primes can only
increase the weight and decrease the size. Thus \(J(a,b)\le U(M)\).
Primes through 67 suffice even for the empty mask.

Write \(U(M)=\sum_{B\subseteq M}u_B\) by subset inversion. For each
\(B\), set \(d_B=\prod_{p\in B}p\) and \(l_B=\gcd(d_B,P)\).
The condition \(B\subseteq M\) is exactly \((ab,d_B)=1\) and
\(a\equiv b\bmod l_B\). Including the diagonal with its positive
upper weight therefore gives
\[
 \begin{aligned}
 \sum_{a\ne b} C(a)C(b)J(a,b)
 &\le \sum_{a,b} C(a)C(b)U(M(a,b))\\
 &=\sum_B u_B\sum_{r\bmod l_B}
 \left(\sum_{\substack{a\in\mathcal A,\ (a,d_B)=1\\a\equiv r\bmod l_B}}
                    C(a)\right)^2\\
 &=16900089223687.6206643\ldots = V .
 \end{aligned}
\]
The replay uses integer arithmetic scaled by
\(\prod_{3\le p\le67}(p-1)\) per weight and a histogram of 512 masks
by 1,155 residues. The signed subset coefficients enter an exact
identity after taking the pointwise upper bound. A separate check at
cap 256 and period 105 compared the calculation with all 38,025
ordered pairs and checked the upper weight at each distinct pair.

## Probability of finding a prime in the batches

Since \(R>2^{N-s-2}\), summing the Selberg rounding terms over the
ordered pairs costs less than \(2^{-400000}\). Thus
\[
 \mathbb E[Y(Y-1)]\le
 B=\frac{2V}{(0.499(N-s-2)\log2)^2}+2^{-400000}
 <0.0057606601 .
\]
For integer \(Y\ge0\), the indicator of \(Y>0\) is at least
\(Y-Y(Y-1)/2\). This counts a single hit or a pair exactly and
contributes at most zero with three or more hits.
Removing multiples of \(q\) from the draw costs at most
\(1/q+1/R<2^{-1000}\). For each good step this gives
\[
 p_*=\mu-\frac B2-2^{-1000}>0.01120892907
\]
as a lower bound on a nonempty batch. With a fixed good \(q\),
the 62 multipliers are independent. Allowing for a bad step once,
the probability of at least one prime is at least
\[
 (1-2^{-1000})\big(1-(1-p_*)^{62}\big)>0.50285711401 .
\]
These bounds use the specified distribution of \(q\). For an
individually prescribed prime step the discrepancy estimate would
need separate justification.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_radial_common_density.py
~~~
