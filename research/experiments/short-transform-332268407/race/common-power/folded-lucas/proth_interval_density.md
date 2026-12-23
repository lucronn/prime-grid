# How much can the square in the interval improve selection?

Across the [8,388,608 Proth candidates](proth_binary_interval.md), the
largest full quadratic local-density correction divided by the smallest
is **below 391**. Under GRH the ratio is **below 1.01383** even for
finite cutoff intervals. These bounds on the Euler factors fall short
of the 110,000-fold target. Translating them into discovery probabilities
requires a model for primality at the fixed input.

[Replay](proth_interval_density.py)

## The omitted square constraint

Write \(A=6j+5\le N=50331647\) and \(Y=2V^2\), where
\(V=2^{(m-1)/2}L\). For \(p>N\), \(V\) is a unit. Give \(V\bmod p\)
a uniform nonzero value shared across labels. If \(a\) is the squarefree
kernel of \(A\), put \(D=-8a\) and let \(\chi\) be its primitive quadratic
character. Here \(a\equiv5\bmod6\), and \(D\) is a fundamental discriminant.
The equation \(2V^2=-A\bmod p\) forbids \(1+\chi(p)\) residues.
The forbidden sets for distinct labels are disjoint.

Relative to a uniform nonzero \(Y\bmod p\), the survival ratio through
\(T\) and its full prime-order limit are
\[
 S_A(T)=\prod_{N<p\le T}(1-\chi(p)/(p-2)),\qquad S_A=S_A(\infty).
\]
Define \(H(x)=\prod_{p\le x}(1-\chi(p)/p)^{-1}\) and
\(M(x)=\prod_{p\le x}(1-1/p)^{-1}\). Replacing \(1/(p-2)\) by
\(1/p\) in the log factors costs less than \(4/(p-2)^2\) each by
the mean value theorem. The ordinary Euler product at 1 for a
nonprincipal Dirichlet character gives
\[
 |\log S_A-\log(H(N)/L(1,\chi))|<4/(N-2).
\]
The direct sieve finds 3,019,815 primes through \(N\). It bounds
\(M(N)<31.590<32\) by interval products below 1000 and a sum of
upward-rounded \(1/(p-1)\) for the remaining log factors.

## Unconditional upper bound

Since \(\chi(2)=0,\ \chi(3)=-1\), \(H(N)\le M(N)/4<8\).
Put \(U=\sqrt{2a}\), and let \(s\) count odd split primes below \(U\).
The imaginary quadratic class number \(h_D\) satisfies \(h_D\ge2+2s\).
Indeed, take the ideal over 2 and the two ideals over each split prime.
They are nonprincipal since an element of norm below \(2a\) in
\(\mathbb Z[\sqrt{-2a}]\) must be a rational integer. Two such ideals
in the same class would give a principal product of the first with
the conjugate of the second, of norm \(pp'<U^2\). Its generator must
again be an integer. This forces \(p=p'\) and the two ideals to
coincide. Include the principal class to obtain the bound.

The replay checks \(U/(1+s)\le101/5\) over a superset of all kernels.
For integer blocks \(x\le U<y\), enumerate every \(a=6j+5\) with
\(x^2\le12j+10<y^2\). Start at 2 and advance by
\(\max(1,\lfloor x/12\rfloor)\), ending at 10034. Count only split
primes \(5\le p\le x\), incrementing \(j=-(r^2+10)/12\bmod p\)
for \(1\le r\le(p-1)/2\). These are exactly the split positions
because \(-2a=-12j-10\). Each block minimum is cross-checked at its
attaining offset by Euler's criterion. The largest upper bound uses
\(94\le U<101\), with four counted primes at 4655 in the superset.
The class number formula gives
\[
 H(N)/L(1,\chi)=2U H(N)/(\pi h_D)\le 8\cdot101/(5\pi).
\]

## Unconditional lower bound

Every interval sum of \(\chi\) has magnitude at most
\(B=417651>\sqrt{8N}(1+\log(8N))\). Indeed the primitive Fourier
coefficients have magnitude at most \(1/\sqrt{|D|}\) and zero mean.
Pairing opposite frequencies \(k\), each geometric sum has magnitude
at most \(|D|/(2k)\) for \(1\le k\le|D|/2\), giving the harmonic bound.

Let \(r(n)=\sum_{d\mid n}\chi(d)\ge0\) and \(R(t)=\sum_{n\le t}r(n)\).
For \(t\ge N/25\), split \(\sum_d\chi(d)\lfloor t/d\rfloor\) at
\(u=\sqrt{2Bt}<t\). Replacing floors through \(u\) costs at most \(u\).
The remaining sum costs at most \(Bt/u\) by summing over the other
coordinate. The discarded tail of \(tL(1,\chi)\) costs at most \(Bt/u\)
by partial summation. Thus \(R(t)\ge tL(1,\chi)-2\sqrt{2Bt}\).

The finite Euler product \(M(N)H(N)\) majorizes
\(\sum_{n\le N}r(n)/n=R(N)/N+\int_1^N R(t)t^{-2}dt\).
Through \(N/25\), count just \(n=2^j k^2\), \(0\le j\le7\), odd
\(1\le k\le63\). These 256 distinct terms have \(r(n)\ge1\),
and their reciprocals sum to more than 2.44. The integral over that
range exceeds \(2.44-256\cdot25/N\). The remaining terms give
\[
 M(N)H(N)>(1+\log25)L(1,\chi)+2.44-256\cdot25/N
                   -18\sqrt{2B/N}>(1+\log25)L(1,\chi).
\]
Together with the log error this yields **\(0.13183<S_A<51.44\)**.

## Conditional bound for each cutoff

Assume GRH for \(\mathbb Q\) and \(\mathbb Q(\sqrt D)\).
Apply the explicit prime-ideal count to both fields on \((N,x]\).
Split primes contribute two prime ideals and inert primes contribute
at most \(\sqrt x\) prime squares in total. Dropping negative terms
and using \(\pi>3\) gives
\[
 \left|\sum_{N<p\le x}\chi(p)\right|\le\sqrt x(C+\log x/8),\qquad
 C=(1/6+5.8/\log N)\log(8N)+10.6+26.6/\log N.
\]
[Grenié and Molteni, Corollary 1.4, p. 3](https://arxiv.org/pdf/1312.4463#page=3)

Partial summation of \(\chi(p)/p\) through \(T\) costs at most
\(2(C+(\log N+2)/8)/\sqrt N\), since the integral of the majorant
from \(T\) to infinity covers the upper boundary. Expanding
\(\log(1-\chi(p)/(p-2))\) adds at most \(4/(N-2)\) in total.
Hence \(|\log S_A(T)|<0.006865\), giving
\(0.99315<S_A(T)<1.00690\) and a maximum ratio below 1.01383.

## One or two hits under the model

Use independent draws across primes and \(\lambda=1.20\cdot10^{-7}\).
In the equal-rate version, choose a finite cutoff leaving every
marginal at least \(\lambda\), then independently thin each label to
\(\lambda\). In the varying-rate version, choose a cutoff leaving
\(\rho=\prod_{N<p\le T}(1-1/(p-1))\ge\lambda\) and independently
keep each survivor with probability \(\lambda/\rho\). The modeled
rates are then \(\lambda S_A(T)\).

For \(j\le7\) labels put \(b=\binom j2\). At each prime the joint
survival is one minus the sum of the forbidden fractions, each at
most \(2/(p-1)\). The product of the marginals exceeds one half
and exceeds joint survival by at most \(4b/(p-1)^2\) by the two-term
union bound. Thus joint survival divided by the product of marginals
lies in \([1-8b/(N-1),1]\) after multiplication and thinning.
Apply the [seven-term inequality](proth_binary_syndrome.md#modeled-coverage)
with the lower rates on positive terms and upper rates on negative
terms. The probability of one or two primes is at least **0.5525737** in the
equal-rate model and **0.5341664** with varying rates under GRH.
The actual prime count for the fixed \(V\) remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_interval_density.py
~~~
