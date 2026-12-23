# Common factors of repunits with variable exponents

Taking a gcd of two short expressions can both identify and certify a prime. For example, with homogeneous cyclotomic polynomials,

\[
\begin{aligned}
 \Phi_{14}(25,-1)&=254313151=13021\cdot19531,\\
 \Phi_{15}(8,3)&=11152201=571\cdot19531.
\end{aligned}
\]

Their gcd is \(N=19531\), coprime to 210. At every prime divisor of \(N\), the residues \(-25\) and \(8/3\) have orders 14 and 15 respectively. Indeed the roots of \(\Phi_m\) in characteristic coprime to \(m\) have exact order \(m\). Every prime divisor is thus 1 modulo 210. Since \(210^2>N\), this proves primality. Each individual order is less than \(N^{1/3}\).

**At prize size the combined orders stay below \(N^{1/3}\) even with arbitrarily many expressions of up to 1,550,000,000 bits each.** The bound allows the base, denominator and exponent to change every time. It applies when the desired prime is only a factor of each expression. It gives a limit on this source of order information. Using larger expressions, extra witnesses or a different proof would require further analysis. [Offline controls](construction_variable.py) · [Earlier bound for whole norms](proth_eta_linear_norm.md) · [Fixed polynomial density model](construction_short.md)

## Scope

Fix any prime \(q\). For every pair of coprime nonzero integers \(a_i,b_i\) with \(q\nmid a_i b_i\) and positive integer \(m_i\) such that

\[
 q\mid \Phi_{m_i}(a_i,b_i),\qquad
 0<|\Phi_{m_i}(a_i,b_i)|<2^B,
\]

let \(r_i=\operatorname{ord}_q(a_i/b_i)\) and put \(L=\operatorname{lcm}(2,r_1,r_2,\ldots)\). Always \(r_i\mid m_i\), including when \(q\mid m_i\). Products, inverses and integer powers of the available residues still have orders dividing \(L\). The bound covers any finite collection, so also the combined order of all available residues in the finite group.

It includes nonzero \(a^j-b^j,\ a^j+b^j\) and generalized repunits \((a^j-b^j)/(a-b)\) with the same bit cap. They factor into complete integer cyclotomic values. Any prime divisor occurs in at least one such value, whose magnitude is bounded by the magnitude of the product. The cap can also apply after removing complete cyclotomic factors.

| Bit cap \(B\) per value | Upper bound on \(\log_2 L\) | For \(N\ge10^{99999999}\) |
|---:|---:|---:|
| 332,200,000 | 26,631,008 | \(L<N^{1/12}\) |
| 500,000,000 | 38,867,764 | \(L<N^{1/8}\) |
| 1,110,000,000 | 80,894,153 | \(L<N^{1/4}\) |
| 1,550,000,000 | 110,367,805 | \(L<N^{1/3}\) |

These are unconditional upper bounds. They also limit any common modulus obtained this way for all prime factors of a candidate, by applying the bound at each factor. The [quadratic split calculation](proth_eta_linear_norm.md) requires \(L>N^{1/3}\) for its stated sufficient size guarantee.

## Size of an individual expression

Discard orders at most two, already included in \(L\). Change both signs or invert the fraction to put \(A=\max(|a|,|b|)\) first and positive. Then \(1\le |b|<A\) and \(m\ge3\). Each primitive \(m\)-th root \(\zeta\) satisfies

\[
 |A-b\zeta|^2=(A-|b|)^2+A|b|\,|1-\operatorname{sgn}(b)\zeta|^2.
\]

Multiplication gives \(|\Phi_m(A,b)|^2\ge A^{\varphi(m)}\) since \(|\Phi_m(\pm1)|\ge1\). Thus \(\varphi(m)\log_2 A<2B\). In particular, every prime power \(p^e\mid m\) is at most \(2\varphi(p^e)\le2\varphi(m)<4B<2^{33}\).

This also limits direct use of the [record Mersenne prime](https://www.mersenne.org/primes/?press=M136279841). If every reduced fraction has at least one coordinate of magnitude at least \(2^{136279841}-1\), then at \(B=332200000\) we have \(\varphi(m)\le4\). All such indices together have lcm 120. It suffices to check \(m\le32\) since \(m\le2\varphi(m)^2\), by multiplying the prime-power bounds for \(m/\varphi(m)^2\).

## Large primes in the orders

Split the primes dividing \(L\) at \(X\) from the table below. The inequalities \(X>80000\) and \(X^2>2B\) ensure that any \(m\) contains at most one prime above \(X\), and to the first power. For each distinct \(p>X\) dividing \(L\), select one fraction whose order is divisible by \(p\). Write its index as \(m=pu\) with \(p\nmid u\). Then

\[
 |\Phi_m(A,b)|=
 \left|\frac{\Phi_u(A^p,b^p)}{\Phi_u(A,b)}\right|
 >\left(\frac{A^{p-2}}{2}\right)^{\varphi(u)}.
\]

Each numerator factor has magnitude at least \(A^p-|b|^p\ge A^{p-1}\), and each denominator factor is below \(2A\). Consequently \((p-2)\log_2 A < B+1\). In every row \((X-1)\log_2 H>B+1\), so \(A<H<2^{22}\) and \(p\log_2 A<B+45\).

| \(B\) | \(X\) | \(H\) | \(\pi(H)\) | Upper bound on \(\sum_{p\le X}\log_2 p\) |
|---:|---:|---:|---:|---:|
| 332,200,000 | 17,000,000 | 800,000 | 63,951 | 24,550,212 |
| 500,000,000 | 24,500,000 | 1,500,000 | 114,155 | 35,381,256 |
| 1,110,000,000 | 52,000,000 | 2,700,000 | 196,645 | 75,097,925 |
| 1,550,000,000 | 71,500,000 | 3,400,000 | 243,539 | 103,258,545 |

## Combining the fractions

For each selected fraction form the integer row \((v_\ell(A)-v_\ell(|b|))_{\ell\le H}\), with one column for each rational prime. Choose a maximal independent subset of rows \(I\), of size \(k\le\pi(H)\), and a nonzero \(k\times k\) minor of those rows with determinant \(\Delta\). For an empty set the determinant and products below are one.

For each omitted row, Cramer's rule makes \(\Delta\) times the row an integer combination of the basis rows. The same identity on all columns follows because the restriction to the minor is injective on the row span. By unique factorization the corresponding fraction to the power \(\Delta\) is a signed product of integer powers of the basis fractions. Reduction modulo \(q\) is legal because the fractions are units. Thus its order divides \(2|\Delta|\operatorname{lcm}_{i\in I}r_i\). Its assigned large prime cannot occur in a basis order, since each basis index has its own distinct large prime. All omitted large primes therefore divide \(\Delta\), giving

\[
              \prod_{\substack{p\mid L\\p>X}}p
                    \le |\Delta|\prod_{i\in I}p_i.
\]

The determinant matters. Modulo 7, \(4/3\) and \(6\) both have order 2. Their valuation rows on \(2,3\) have determinant 3. Including the dependent row for \(2\) raises the combined order to 6.

Scale each column of the minor by \(\log_2\ell\). In row \(i\) the positive coordinates sum to at most \(\log_2 A_i\), as do the absolute negative coordinates. The Euclidean norm is at most \(\sqrt2\log_2 A_i\). Hadamard's inequality gives

\[
 |\Delta|\prod_{i\in I}p_i
 \le\frac{\prod_{i\in I}\sqrt2\,p_i\log_2 A_i}
          {\prod_{\ell\ {\rm selected}}\log_2\ell}
 \le 2^{28k+4\cdot6542}.
\]

Indeed \(\sqrt2(B+45)<2^{32}\), and only 6,542 primes are below \(2^{16}\). Every other selected column contributes at least \(2^4\) to the denominator. For the small-prime part of \(L\), the first copy of each prime costs at most the last column of the table. Additional powers require \(p^2<4B<80000^2\). There are 7,837 primes through 80,000, so charging 33 extra bits to 8,000 primes suffices. Adding these bounds yields the four ceilings.

## Numerical checks

The replay computes prime counts and sums at the distinct integers \(\lfloor X/j\rfloor\). Starting with all integers from 2 through each endpoint \(x\), remove multiples \(p y\) with \(y\ge p\) and no smaller prime factor, processing endpoints in decreasing order. The count removed is the current count through \(\lfloor x/p\rfloor\) minus the count through \(p-1\). The sum removed uses the same difference of sums multiplied by \(p\). The required quotient is another stored endpoint. On each dyadic interval with \(c\) primes and sum \(S\), AM–GM bounds the product by \((S/c)^c\). Ball arithmetic checks the log bounds at 144-bit precision.

The exact counts and sums agreed with direct enumeration at 270 small endpoints. The replay checks 1,664 orders including 1,322 proper factors and 138 cases where the prime divides the exponent. Of 204 independent-subset comparisons, six needed more order than the selected subset alone supplied. The small common-factor example also passed direct trial division. A single low-priority CPU replay took about 0.52 seconds.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B construction_variable.py
~~~
