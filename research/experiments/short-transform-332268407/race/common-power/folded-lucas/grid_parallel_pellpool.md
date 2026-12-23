# Testing 8,388,608 candidates with one common power

The pooled test identified both primes in a 16-number control. Computing the result took **4.9 to 6.7 times as long** as checking those numbers individually across two runs. At prize size a single residue would occupy **348.33 TB**. Writing one full residue after each binary squaring at 320 GB/s would take **11,467 years** before arithmetic or reads. This rules out the dense implementation for the one-year target. The full-size computation here covers sizes and operation counts only. [Offline replay](grid_parallel_pellpool.py)

## Candidate family

Take \(P=2^{13466917}-1\), a [confirmed Mersenne prime](https://www.mersenne.org/primes/?press=M13466917). Use the product \(c\) of the 43,044 odd primes through 519,793. It has 748,936 bits and equals five modulo eight. Put \(t=cP^2\), \(A=n(t)-1\) using the [diagonal polynomial](grid_parallel_pelldiagonal.md#a-power-of-five-in-the-order), and
\[
 N_h=1+hA,\qquad
 4A=t^4(t^4D+E),\quad
 D=9t^4+216t^3+1902t^2+6744t+5009,\quad
 E=-12288t^3+3068t^2+1360t-516 .
\]
Use the first \(2^{23}\) positive odd \(h\) with every prime divisor at most \(2^{14}\). Of 12,306,712 choices through \(2^{26}\), the selected ones end at 42,843,325. Their least common multiple \(S\) has 33,377 bits. The replay counts rejected multipliers by their unique prime divisor above \(2^{14}\), then counts multiples of each retained prime power to compute the logarithm of the product of the selected multipliers.

Every \(N_h\) equals one modulo every prime through 519,793. In particular \(A\) is even. Since \(P\nmid516c\), the exponent of \(P\) in \(A\) is exactly eight. The smallest and largest candidates have 100,000,129 and 100,000,136 decimal digits respectively. The construction needs no assumption that \(N_h\) has the original two representations for \(h>1\).

## A certificate for each member

For this family a prime divisor equal to one modulo \(F=P^8\) forces \(N_h\) to be prime. Set \(r=c^4,\ J=t/r^2=P^2/c^7\). Both the reduced and the full parameters satisfy
\[
 P^2>2^{24}h^2c^{18},\qquad t>4096.
\]
Suppose \(N_h\) has such a prime divisor and is composite. Then \(N_h=(1+Fu)(1+Fv)\) with \(1\le u\le v\). For an integer \(m\),
\[
 4(u+v)=mF+hrE,\qquad 4uv=hr^2D-m .
\]
Here \(0<m<11hr^3\) by \(E<0,\ D<10t^4,\ u+v\le uv+1\). Since \(4(u+v)>F(1-12288h/J)>F/2\), we have \(v>F/16,\ u<40hr^3\).
Eliminating \(v\) gives
\[
 L=(mJ-12288h)u-hr(9t+216)
 =\frac{h(1902r-3068u)}{t}+\frac{h(6744r-1360u)}{t^2}
 +\frac{h(5009r+516u)}{t^3}+\frac{4u^2-m}{rt^3}.
\]
The replay checks this identity symbolically with the denominator cleared. By the bounds on \(u,m\),
\[
 |L|\le(124622+61144/t+25649/t^2+6411/t)h^2r/J
 <130000h^2r/J<1/c^7.
\]
As \(c^7L\) is integral, \(L=0\). Multiply by \(t/h\). The terms after \(1902r-3068u\) have total magnitude at most \((61144+25649/t+6411)hr/J<1\). Thus \(1902r=3068u\), impossible modulo four for odd \(r\).

## Extracting all certified primes

For \(Q=\prod_h N_h\) and a shared integer base \(b\), evaluate
\[
 X=b^{AS/P}\bmod Q,\qquad
 R=\frac{\gcd(Q,X^{2^{13466917}}-X)}{\gcd(Q,X^2-X)}.
\]
The numerator polynomial is \((X^2-X)(1+X+\cdots+X^{P-1})\). For a prime \(\ell\mid Q\), the second factor at \(X=0,1\bmod\ell\) equals one or \(P\), a unit. Thus any multiplicity contributed by \(X^2-X\) cancels exactly, including at shared divisors.

At every other contributing prime, \(X\) has order \(P\) modulo \(\ell\). As \(AS/P\) contains exactly seven powers of \(P\), the order of \(b\) contains \(P^8\). The preceding argument forces \(\ell\) to be an entire prime member. A prime member divides no other member since it is coprime to \(A\) and larger than all differences of multipliers. Conversely, at a prime member \(N_h\), \(X^P=1\) for every nonzero base modulo that prime, since \(h\mid S\). Its contribution occurs precisely when \(b\) has the full \(P\)-part of the group order. Hence \(R\) is exactly the product of all prime members certified by \(b\).

All coefficients of \(\prod_h(1+hz)\), even for the full set, are below \(A\) since their sum is at most \(2^{26\cdot2^{23}}=2^{218103808}<A\). Thus the digits of \(R\) in base \(A\) carry the elementary symmetric sums of the successful multipliers. Given at most two successes, \(R\bmod A^3\) gives their sum and product, which recovered 181 and 1,005 on the control. Computing this short output directly remains open. Reducing the original computation modulo \(A^3\) loses the congruences modulo \(Q\), since \(\gcd(A,Q)=1\).

## Reliability of a small shared base

Choose one prime uniformly among all primes below \(2^w\) with \(w=4480\). For a fixed prime member \(n\), the unsuccessful bases lie in a subgroup of size \((n-1)/P\). If \(b_0\) primes in this range are unsuccessful, let \(d=\lfloor(\log_2 n)/w\rfloor\). All products of \(d\) such primes are below \(n\), distinct for different multisets, and remain in the subgroup. Hence \(b_0^d/d!\le n/P\).

Using \(d!\le d^d\) and the Rosser–Schoenfeld bound \(\pi(x)>x/\ln x\) for \(x\ge17\), take a union bound over the entire set. With \(B=333000000\) bounding the bit lengths, the base-two logarithm of the probability of missing any prime is at most
\[
 23+\log_2(B\ln 2)-w(13466916-w)/B<-130.33 .
\]
This follows from \(dw\le B\) and \(\log_2 n<dw+w\). The calculation allows dependence among all outcomes. It concerns a random prime base, while the timing runs used base two. It applies conditional on the prime members actually present.

## Measurements and limits

For the reduced replay take \(P=2^{61}-1,\ c=5\), with odd multipliers 1 through 27 and two intentionally included prime cases 181 and 1,005. FLINT classified each member independently. The pairs \((3,25)\) and \((9,23)\) share divisors 11 and 7 respectively. Testing bases \(1,11,N_{181},N_{181}+1\) on a subset checked cancellation at both zero and one.

| Members | Product bits | Pooled CPU ms | Individual CPU ms |
|---:|---:|---:|---:|
| 8 | 11,966 | 15.77 | 3.70 |
| 16 | 23,954 | 50.39 | 7.57 |
| 8, repeat | 11,966 | 20.32 | 4.27 |
| 16, repeat | 23,954 | 66.50 | 13.60 |

Each timing is the median of three runs. Pooling includes construction of the product, the least common multiple and the final gcds. Independent FLINT classification is outside both timings.

The full exponent \(AS/P\) has 318,759,695 bits. Binary powering followed by the final 13,466,917 squarings costs 332,226,611 squarings at a width of 2,786,639,027,561,904 bits. This width follows from summing \(\log(hA)\) with total error at most \(2^{23}/A\), using interval arithmetic. A dense residue takes 348,329,878,445,238 bytes.

Even splitting the set into smaller batches, \(\lfloor\log_2 A\rfloor=332193235\) bounds the bits per member from below. It also bounds the squaring count from below since \(S\ge1,\ P<2^{13466917}\). At one full write per squaring and 320 GB/s sustained for 365 days, this gives at most **731 members per year** for this implementation. Reads, arithmetic, setup, storage capacity and verification would add cost.

As a sensitivity calculation, assigning each member probability \(\prod_{p\le519793}(1-1/p)^{-1}/\log N_h\) gives about \(1.01815\cdot10^{-7}\) per member. Assuming independence gives 57.43% for all 8,388,608 and about 0.00744% for 731. The smooth multipliers and shared polynomial may change those odds. The density calculation provides no proof that any member is prime.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellpool.py
~~~
