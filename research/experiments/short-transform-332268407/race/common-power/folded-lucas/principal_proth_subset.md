# A shared coefficient from the first occupied subset size

One uniformly sampled 128-bit prime suffices for all **4,798,678** labels at the [34-bit sieve](proth_eta_band34.md). Reduce the same ordinary series modulo that prime and read one coefficient per label. Every candidate prime passes. The chance of retaining any composite is below \(2^{-80}\) over the shared draw. The numerator of the generating function for the allowed divisor sizes has just two terms. Extracting the requested coefficients quickly at prize size remains open.

[Replay](principal_proth_subset.py) · [Earlier dyadic subset counts](proth_cm58wrapfirst.md) · [Modular binomial comparison](proth_eta_one.md)

## Parameters and unweighted form

Write \(m=332192807,\ n=1+2^m(2+3t)\) for \(0\le t<2^{26}\), \(a=34,\ B=166096418,\ Z=2^a,\ K=2^B\). The selected labels have no prime divisor through Z and
\[
 K<n<2^{m+28}<K^2.
\]
Choose a uniform prime q in \((2^{127},2^{128})\) independently of the fixed list. Read the coefficient at n of
\[
 \mathcal L(X)=\sum_{s\ge1}H(X^s),\qquad
 H(T)=\frac{T^{Z+1}-T^{K+1}}{1-T}.
\]
The integer coefficient is \(C(n)=\#\{d\mid n:Z<d\le K\}\). It vanishes on every prime. On every composite it counts at least the least prime factor, even when that factor occurs repeatedly. Both complementary divisors can lie below K, which does not affect positivity. Retain zero residues modulo q.

Writing \(\Omega(n)\) for total prime multiplicity gives
\[
 C(n)\le\tau(n)\le2^{\Omega(n)},\qquad \Omega(n)<(m+28)/a,\qquad
 \Omega(n)\le9,770,377.
\]
For the stated batch the probability that q divides any positive count is at most
\[
 4,798,678\cdot9,770,377\cdot\frac{4\cdot128}{127\cdot2^{128}}
   <5.555\cdot10^{-25}.
\]
A candidate selected from the zero residues still requires the [Proth proof and independent check](proth_eta.md).

**Prime sampling bound.** Put \(x=2^{128}\). The central binomial \(\binom{x}{x/2}\) has binary logarithm at least \(x-\log_2(x+1)\). Primes through \(\sqrt x\) contribute at most \(128\sqrt x\), since each prime power contributes at most one carry. Larger primes through \(x/3\) contribute at most \(2x/3\) by the [least common multiple bound](proth_eta_binomial.md) \(\mathrm{lcm}(1,\ldots,j)\le4^j\). The interval \((x/3,x/2]\) contributes zero. Thus primes above \(x/2\) contribute more than \(x/4\), giving more than \(x/(4\cdot128)\) choices. A positive integer at most \(2^L\) has at most \(L/127\) such prime divisors. This proves the bound by a union over the fixed inputs.

## Recovering the first band from cyclic subsets

In the integer ring with \(X^n=1\), set
\[
 D_{n,k}=([X^0]-[X^1])[w^k]\prod_{i=0}^{n-1}(1+wX^i).
\]
Adding the index zero to the [earlier subset product](proth_cm58wrapfirst.md) takes a Pascal sum of adjacent coefficients. At an n-th root of order d, the product is \((1+w^d)^{n/d}\) since d is odd. Root filtering, using the sum \(\mu(d)\) of primitive roots, gives the integer identity
\[
 nD_{n,k}=\sum_{\substack{d\mid(n,k)\\ d>1}}
    (\varphi(d)-\mu(d))\binom{n/d}{k/d}.
\]
The term at 1 cancels. This identity can be reduced after computing integer coefficients even when the output characteristic divides n.

For a prime n every \(D_{n,k}\) vanishes at \(0<k<n\). For a composite let p be the least prime divisor and take the first band \((2^{j-1},2^j]\) containing p. Through \(2^j<2p\), any term in the sum requires \(k=d\) prime. Its contribution to \(nD_{n,k}\) is \(d(n/d)=n\). Thus the first occupied band contains a one exactly at each distinct prime divisor there. An integer sum over the band counts them. This is also the first occupied band for the simpler divisor indicator \([k\mid n]\). The later bands may differ.

With a fixed field \(\mathbb F_\ell,\ \ell=2^{127}-1\), take one uniform \(\alpha\) shared across inputs and read
\[
 \sum_{j=a+1}^{B}\alpha^{j-a-1}
       \sum_{2^{j-1}<k\le2^j}D_{n,k}.
\]
For a composite the first occupied coefficient lies between 1 and \(9,770,377<\ell\). The degree is at most \(B-a-1\), so the probability that any composite gives zero is below \(4.685\cdot10^{-24}<2^{-77}\). Replacing \(D_{n,k}\) by \([k\mid n]\) gives the same guarantee. This replacement uses a shared Lambert series with marker
\[
 H_\alpha(T)=\sum_{j=a+1}^B\alpha^{j-a-1}
       \frac{T^{2^{j-1}+1}-T^{2^j+1}}{1-T}.
\]
Choosing all weights one and randomizing the output modulus instead gives the two-term numerator above. Positivity is needed only for that unweighted divisor form.

## Binary Lucas version

For a binary subset computation, the transfer from a divisor d to all labels is exact. Reducing the trace modulo two removes n and every \(\varphi(d)\) for odd \(d>1\). Only squarefree d remain. For \(d\mid n\) put \(v_d=d^{-1}\bmod2^{B+1}\). Then \(n/d\equiv v_d\bmod2^{B+1}\) since \(B+1\le m\). By Lucas's theorem,
\[
 D_{n,k}\bmod2=
 \sum_{\substack{d\mid(n,k),\,d>1\\d\ \text{squarefree}}}
      [\text{every set bit of }k/d\text{ is set in }v_d]\bmod2,\qquad 1\le k\le K.
\]
An even number of primes in the first occupied band could cancel if only the band parity were read. Use the same draw of q as above and an independent uniform u in \(\mathbb F_{2^{256}}\). In band j weight k by
\[
 W_k=u^{q(j-a-1)+(k\bmod q)} .
\]
The degree ranges of different bands are disjoint. In the first occupied band, p stays isolated unless q divides the product of \(p'-p\) over larger prime factors in that band. This product is smaller than n. Conditional on isolation, \(\sum_{Z<k\le K}W_kD_{n,k}\) is a nonzero polynomial of degree below \((B-a)2^{128}\). The probability of any composite giving zero is bounded by
\[
 4,798,678\left((m+28)\frac{4\cdot128}{127\cdot2^{128}}
        +\frac{(B-a)2^{128}}{2^{256}}\right)
 <2.123\cdot10^{-23}<2^{-75}.
\]

Even this marker has a short exact description. For \(r=s\bmod q\), geometric summation gives
\[
 (1+uT)(1+T^q)\sum_{k\ge s}u^{k\bmod q}T^k
  = T^s\left(u^r(1+T^q)+(1+u^q)T^{q-r}\right).
\]
Use the starts \(s=2^j+1\), \(a\le j\le B\). Add the two tails for each band, scaled by \(u^{q(j-a-1)}\) for band j. Combining common boundaries leaves at most \(3(B-a+1)=498,289,155\) numerator terms for \(\sum W_kT^k\), against \(K-Z\) entries in the dense marker. The exponents can be specified by j and at most 128-bit offsets. Successive residues at the starts obey \(r_{j+1}=2r_j-1\bmod q\).

## Costs and checks

The direct Lambert sum \(\sum_{Z<d\le K} X^d/(1-X^d)\) has \(K-Z\) rows. Even after skipping even d there are more than \(2^{166096416}\) rows. Expanding the cyclic subset method explicitly also costs at least n bits for a single full binary vector. The compression concerns the weight specification, the common series and the number of output bits. No timing for extracting these coefficients at target size follows from the formulas.

The replay used 56 odd inputs with \(K=32,\ Z=2\), including 34 composites and 13 inputs with repeated factors. Direct cyclic subset counts matched all 1,792 integer traces. The low-bit transfer matched 128 coefficients on inputs congruent to 1 modulo 64. Both weighted integer versions passed exhaustive field checks at \(\ell=257\). Formal binary polynomials verified the sparse numerator at \(q=3,7,17,31\). For \(391=17\cdot23\), both primes lie in the same band and collide modulo three, giving an identically zero binary polynomial at that toy modulus. The distinction between isolation and a random field evaluation matters.

Run with assertions enabled, Python 3.12 and python-flint 0.9.0 from this directory. The run took 0.29 user CPU seconds and 30.0 MB peak resident memory.
