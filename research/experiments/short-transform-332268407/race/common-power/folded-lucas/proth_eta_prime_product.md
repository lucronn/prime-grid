# Extracting the product of the prime candidates

For the [sieved batch](proth_eta_band34.md), one signed binomial residue, two gcds and 24 modular squarings recover the product of every prime input with probability of error below \(2^{-73}\). This targets **all** prime powers of every composite input. The [shorter comparison](proth_eta_one.md) needs to catch just one per composite. The cost of obtaining the residue dominates both proposals. [Exact bounds and controls](proth_eta_prime_product.py)

## Construction

Write \(W=2^{332192807}\). Let \(P\) be the product of any nonempty, predetermined subset of the 4,798,678 eligible \(n_j=1+(2+3j)W\). Their prime divisors exceed \(2^{34}\). The [proper-power argument](proth_eta_one.md) shows that each full prime power of a composite label is below \(W/64\), since the complementary factor exceeds \(2^{34}\) while \(n_j<2^{28}W\). All labels are pairwise coprime.

Take independent uniform integers \(1\le t\le2^{48000}\) and \(W/2\le k<W\). Form
\[
 A=(-1)^k\binom{tP-1}{k}\bmod P,\qquad
 D=\gcd(P,A-1),\qquad R=P/D,\qquad
 G=\frac{P}{\gcd(P,R^{2^{24}}\bmod P)}.
\]
Every prime label passes since \(k\) is smaller than that prime. Thus it divides \(D\) and \(G\). If \(p^e\parallel P\) belongs to a composite, \(A\ne1\bmod p^e\) suffices to ensure \(p\mid R\). Then \(p^e\mid R^{2^{24}}\) since \(34e<332192835\). This removes the entire prime power from \(G\). Every error is on the side of retaining extra factors.

For perspective there is an exact deterministic formula
\[
 G_{\rm true}=P/\gcd(P,(W-1)!).
\]
Each composite divides the factorial because each of its distinct full prime powers occurs among the factorial terms, and every prime input exceeds \(W\). The binomial offers another route to this same output. Neither direct expansion fits the search budget.

## Error at a fixed prime power of a composite

Put \(u=P/p^e\) and \(A_N(j)=(-1)^j\binom{N-1}{j}\). A pass here means \(A=1\bmod p^e\).

**Small prime, \(p<2^{360},\ e\le12\).** Lucas' theorem requires the lowest 120 base-\(p\) digits of \(tu-1\) to dominate those of \(\lfloor k/p^e\rfloor\) individually. Counting periods of \(p^{120}\) and \(p^{120+e}\) in the two draw intervals gives an upper bound
\[
 \left(\frac{p+1}{2p}\right)^{120}+2^{-4800}+2^{47521}/W<2^{-119}.
\]

**Small prime, \(p<2^{360},\ e\ge13\).** Write \(v=v_p(t)\). Charge \(v\ge4\) at probability at most \(p^{-4}\). For \(v\le3\), and each \(s=v+1,\ldots,v+13\), put \(M_s=tP/p^s,\ K_s=\lfloor k/p^s\rfloor\). Omit from the signed binomial product all denominators with \(p\)-valuation below \(s\). Each omitted term is one modulo \(p^{e+v-s+1}\) in the local ring. The retained product is integral. Since \(1\le e+v-s+1\le e\), a pass requires
\[
 A_{M_s}(K_s)=1\bmod p^{e+v-s+1}.
\]
Fix \(K_{s+1}\). Its \(p\) child values of \(K_s\) are consecutive. The [gap lemma](proth_eta_wide.md) applies with \(v_p(M_s)=e+v-s\). Divide the children into blocks of length at most \(H=2048\). Each block has at most one pass plus its count of passing pairs. At distance \(h<H\) there are at most \(h-1\) pairs over the full set of children. At most
\[
 \lceil p/H\rceil+(H-1)(H-2)/2 < p/1024
\]
children pass. Descend from \(s=v+13\) to \(s=v+1\). In each aligned interval of \(p^{v+14}\) successive indices this leaves a fraction at most \(2^{-130}\). The two partial endpoint blocks contribute at most \(4p^{v+14}/W\). Adding the charge for \(v\ge4\) gives less than \(2^{-119}\).

**Middle range, \(2^{360}\le p\le W/2^{384}\).** Charge \(p\mid t\) at probability at most \(1/p\). For the other multipliers the [single-comparison argument](proth_eta_one.md) applies with \(K=\lfloor k/p\rfloor\), \(M=tP/p\) and blocks of \(H=2^{120}\) quotients. There are \(J\le L+2\) possible consecutive quotients for \(L=W/(2p)\ge2^{383}\). Each has probability at most \(1/L\). Including the charge, the bound is
\[
 \frac1p+\frac{\lceil J/H\rceil+\lceil J/p\rceil(H-1)(H-2)/2}{L}<2^{-119}.
\]

**Large prime, \(p>W/2^{384}\).** Here \(e=1\) and \(1\le K=\lfloor k/p\rfloor<2^{384}<p\). Fix \(k\). By cancellation of denominators prime to \(p\), \(A-1\) reduces to
\[
 \prod_{i=1}^{K}(1-tu/i)-1\bmod p.
\]
This polynomial in \(t\) has degree \(K\) with a nonzero leading coefficient. The \(2^{48000}\) choices are distinct modulo \(p\). The probability of a root is below \(2^{-47616}\).

Across all labels fewer than \(4798678\cdot332192835/34<2^{46}\) distinct prime powers need protection. The union bound gives total error below \(7.06\cdot10^{-23}<2^{-73}\). This is a probability over the screen's randomness. The chance that the input batch contains a prime is a separate modeling question.

## Small output and full cost

If \(G\) is the correct product and there are at most four primes, reduce \(G\) modulo \(2^{587}-1\). Since \(332192807\bmod587=115\), the result is
\[
 1+e_1 2^{115}+e_2 2^{230}+e_3 2^{345}+e_4 2^{460},
\]
where \(e_i\) are elementary symmetric functions of the winning multipliers \(h_j=2+3j\). The first three fit in 115 bits each by the binomial coefficient bounds on their term counts. The fourth is below \(2^{112}\). Factoring the resulting monic polynomial over the integers yields the multipliers. More than four may cause wrapping. The full gcd result can instead be read without this restriction. A candidate needs its own Proth proof and independent verification.

The 587-bit readout describes only the last step. Materializing \(P\) for all eligible labels costs about 199 TB. The index \(k\) has 332,192,807 bits. Neither the small output nor the success bound supplies a way to compute the coefficient within the [one-year budget](proth_eta_one.md).

## Checks

The replay checks the numerical ceilings with exact rational arithmetic. It verifies 14,525 stripped binomials and 227 child windows. On 2,592 small examples it compares the result with direct factorization and the factorial identity. There are 134 cases where saturation repairs an incomplete gcd and 799 cases where even the saturated result keeps an unwanted factor. These tiny examples lie outside the large-factor hypotheses. All 99 trials of the 587-bit decoder recover their original multipliers.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_prime_product.py
~~~
