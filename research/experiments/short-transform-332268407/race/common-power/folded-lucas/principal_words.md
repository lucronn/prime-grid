# Finding the prime bit in primitive binary words

For the [Proth list](principal_euler.md), the parity of the number of primitive binary words of a given length, starting with one and having no adjacent ones on the circle, is the exact prime indicator. A primitive word consists of a single copy of its shortest period.

I computed a common portion of the parity calculation across all candidates. The new prime-indexed columns reduce to ordinary trial factors and exclude **21 more eligible inputs**. The prime cutoff is now **17,186,254,301**. Of 67,108,864 original labels, 62,309,871 have verified composite status, 440 special cases are set aside and **4,798,553 remain eligible**.

On the surviving list a two-state recurrence counted 181,811,317,217 nonzero coefficients in a region of 82,469,152,134,826,453 positions in 0.110 CPU seconds. The parity in that region is one for every survivor. The entire distinction between primes and composites lies in the uncomputed complement. A full test would need a way to sum that complement directly.

[Code, all 21 factors and checks](principal_words.py) · [Separate limits on skipping modular powers](principal_checkpoints.md)

## The prime bit

Let \(W=2^{332192807},\ k=2+3t,\ 0\le t<2^{26},\ n=1+kW\). Split a word at each one. This bijects the words with ordered compositions of n into parts of size at least two. The number of ones is the number of parts j. Periodic repetition of the word is equivalent to repetition of the ordered tuple of parts.

Use polynomials over the binary field. Let \(A_n(X)\) count all such words, and \(B_n(X)\) the primitive ones, weighted by \(X^j\). The two-state recurrence and the unique primitive period give
\[
 F_0=0,\quad F_1=1,\quad F_{a+1}=F_a+XF_{a-1},\qquad
 A_n=XF_{n-1}=\sum_{j\ge1}\binom{n-j-1}{j-1}X^j,
\]
\[
 A_n(X)=\sum_{d\mid n}B_{n/d}(X^d),\qquad
 B_n(X)=\sum_{d\mid n}\mu(d)A_{n/d}(X^d).
\]
Binomials are zero outside the valid range \(2j\le n\). Since \(F_a(1)\) repeats 0, 1, 1, for \(q\) coprime to six we have \(A_q(1)=[q=2\bmod3]\). This is the parity of the number of prime factors of q congruent to 2 modulo three, counted with multiplicity. Equivalently it is the divisor sum of the indicator of powers of those primes. Möbius inversion therefore gives \(B_n(1)=1\) precisely at such prime powers. Even powers are impossible at \(n=2\bmod3\). If \(n=a^e\) for odd \(e>1\), the odd geometric quotient forces \(W\mid a-1\), so \(a^e>n\). Thus on this list \(B_n(1)=[n\text{ prime}]\).

## A large region with exactly known coefficients

In characteristic two \(F_{2a}=F_a^2\) and \(F_{2a+1}=F_{a+1}^2+XF_a^2\). In particular \(A_n=XF_k(X^W)\). All its nonzero positions have \(j=1+uW\), so \(kj\equiv k-u\bmod n\) with \(1\le k-u\le k\).

Use as the index \(r=\min(kj\bmod n,-kj\bmod n)\), a permutation of \(1,\ldots,(n-1)/2\) because k is a unit. For \(r\le D=17186254301\) the sieve guarantees \(\gcd(n,j)=\gcd(n,r)=1\). There is no contribution from a repetition count \(d>1\) in \(B_n\). This region includes the full support of \(A_n\). Its parity is \(A_n(1)=1\). In the complement any individual nonzero coefficient gives a factor by gcd. Its total parity is exactly the composite indicator.

The number of nonzero coefficients of \(F_a\) is Stern's sequence \(s(0)=0,s(1)=1,s(2a)=s(a),s(2a+1)=s(a)+s(a+1)\). The odd case follows from the disjoint even and odd degree supports. For \(R=2^{14}\), write \(k=Rh+b,\ 0\le b<R\). Repeated application of the recurrence gives
\[
 s(k)=s(R-b)s(h)+s(b)s(h+1).
\]
A table through R thus handles every k. On the updated mask the largest individual weight was 418,765. Every weight was odd. The reported 0.110 seconds covers this step given the mask. The 82 quadrillion positions are a compressed count, with zero contribution from all but the stated support.

## Finding and testing nonzero corrections

For a prime index j in \(17184157149<j\le D\) the only possible repetition count beyond one is j itself. As \(j<W\), the raw term is zero. If j divides n then \([X^1]A_{n/j}=1\), so the primitive coefficient is exactly \([j\mid n]\). A composite index in this interval cannot share a factor with an input surviving the previous cutoff, since twice that cutoff exceeds D.

A segmented sieve supplied 89,082 primes. For each, \(k=-2^{-m}\bmod j\) with \(m=332192807\) is the only possible multiplier. This gave 336 hits on the original labels. Independent FLINT primality decisions and positive powers \(j-2^{j-1-m}\bmod j\) reproduced the entire list. None of the hits was a special label. The 21 fresh hits have 21 distinct labels and all had prime multiplicity one by independent reduction modulo \(j^2\). The function word_mask() reconstructs the survivor mask and verifies the SHA-256 digest
~~~text
1defea7f5648020b2aea1c546de03da68df258c6444f245a628362137ece6851
~~~

At each new least factor p consider all \(j=p\ell,\ 1\le\ell\le R=2^{34}\). Since \(\ell\) is below the previous cutoff, \(\gcd(n,j)=p\), and \(1<j<W\). The desired count of nonzero primitive coefficients is the weight of \(F_{n/p-1}\) below degree R. This needs only
\[
 b=(p^{-1}\bmod R)-1,\qquad s(b)+s(R-b).
\]
To see it, let \(U=1+X+X^2+X^4+\cdots\) and \(V=1+U\). They solve \(Y^2+Y=X\), so \(F_a=U^a+V^a\). Modulo \(X^R\), \(V^R=0,\ U^R=1\). Here \(a=n/p-1\ge R\) and \(a=b\bmod R\). The weights of \(U^b\bmod X^R\) follow the same even/odd rule as Stern's sequence with both endpoint weights one, by \(U^{2i+1}=U^{2i+2}+XU^{2i}\). This gives the formula by induction.

The 21 blocks contained **14,452,199 nonzero coefficients**, ranging from 144,692 to 2,731,958 per block. The calculation took 0.053 CPU ms after the factors were known. A separate four-state binary calculation matched each full block in 0.340 ms. It applies Lucas' theorem to \((\ell-1)\mathbin{\&}(n/p-2\ell)=0\), tracking the previous digit of \(\ell-1\) and the borrow. Direct checks on the first \(2^{15}\) entries of each block also agreed. The factors supply the locations for these blocks.

## Two limits on finding the complement

**Uniform positions.** At every surviving label the fraction of nonzero coefficients in the full primitive polynomial is below \(2^{-101503352}\). The bound also applies to the uncomputed positions when sampling uniformly over the full index set and checking for a nonzero outside the known region.

Indeed with \(\phi=(1+\sqrt5)/2\), the two entries \(s(a),s(a+1)\) update by adding one to the other on each binary digit. After b digits the larger is at most the ordinary Fibonacci number of index \(b+1\), at most \(\phi^b\). Since \(\phi^{36}<33554432\) by the 36th Lucas number, \(s(a)<2a^{25/36}\) for \(a\ge1\). Therefore
\[
 \mathrm{wt}(B_n)\le\sum_{d\mid n}|\mu(d)|s(n/d-1)
 < 2n^{25/36}\prod_{p\mid n}(1+p^{-25/36}) <8n^{25/36}.
\]
There are fewer than \((m+28)/34\) distinct primes and each exceeds \(2^{34}\), so the log of the product is below \(4/3<\log 4\). There are at least \(n/3\) possible indices. This gives density below \(24n^{-11/36}\). Uniform sampling misses the correction at any affordable budget.

**Recognizing each primitive word before summing.** A one-pass linear reader over the binary field that decides primitivity of individual words must have width at least \(2^{(q-3)/2}\) at a composite \(n=pq\) with least factor p and \(q>3\). Construct length-q blocks by taking 10, then \((q-3)/2\) freely chosen pairs 00 or 10, then a zero. For two such blocks x,y, the word \(xy^{p-1}\) is primitive precisely when \(x\ne y\). In fact every proper period dividing n is at most q. A period d of that size would carry each position of x into the second block by some multiple of d. Applying the same shift to the corresponding position in the second block lands in the third, forcing the two original symbols to agree.

The prefix-by-suffix answer matrix is the all-ones matrix plus the identity. Its square is the identity in characteristic two because its side is even. Thus its rank is its full side, which bounds the linear reader's width from below at that cut. For any composite in the present list \(q\ge\sqrt n\ge2^{166096404}\). The bound concerns a recognizer for individual words. A method for computing the parity of the entire collection can avoid recognition.

## Controls

Literal enumeration at lengths 2 through 25 reproduced the ordinary and primitive polynomials. The prime-power identity passed 500 inputs congruent to 5 modulo 6, including 40 with repeated factors. At 17 small Proth inputs with least factor greater than k, the primitive parity matched both direct Proth testing and FLINT, with 10 primes and seven composites. At each composite the first difference from the raw polynomial was its least prime factor. Five explicit prefix-by-suffix matrices squared to the identity. The replay including mask reconstruction and independent prime enumeration took 2.15 seconds elapsed with peak memory below 128 MB on a low-priority CPU thread.
