# What small modular readings lose at the final Proth step

A replacement exponent of **84,508,552 bits** reproduces the
332,192,812-bit exponent's readings at every modulus through a
million and six chosen primes. It is guaranteed to report **zero
primes** on the [dense grid](grid_parallel_pelldiskmiddense.md)
regardless of the actual count. On eight small grids all 2,040
paired modular readings matched while the substitution lost all
142 primes.

The experiment rules out using these congruences alone to justify
the exponent replacement. The true exponent and grid are public.
A method that uses their structure in another way could distinguish
the two calculations. [Replay](grid_parallel_pelldiskmiddenseendalias.py)

## A terminal product allowing repeated factors

Let \(q=332192812,\ Q=2^q,\ k_j=1+30j,\ N_j=1+Q k_j\),
\(0\le j<H=2^{27}\). Choose any nonempty subset S, and set
\[
 P=\prod_{j\in S}N_j,\qquad V(x)=\prod_{0\le j<H}(1+x^{k_j}),
 \qquad E=2^{q-1}.
\]
Use base six. It is a nonsquare at every prime label since the
labels are 17 modulo 24. Then
\[
 \gcd(P,V(6^E))=\prod_{j\in S,\ N_j\ {\rm prime}}N_j.
\]
Indeed the matching term vanishes at every prime label by Euler's
criterion. Any prime divisor of any term sees an order of six with
two-part exactly \(2^q\), since all multipliers are odd. Such a
divisor of a label must be the label itself. A prime label divides
no other label by the index difference. This is the
[unpaired product](grid_sphere_bandgrid.md#what-the-exact-gcd-would-reveal)
on the dense row. The reduced denominator of \(V(6^E)/P\) is
therefore exactly the product of all selected composites, including
all repeated prime factors.

More generally let \(s=83066437\). For any positive exponent F with
\[
                  v_2(F)\ge s-1,\qquad v_2(F)\ne q-1
\]
the same gcd is **one**. The order forces a prime divisor congruent
to one modulo \(2^s\), excluding all proper divisors by the
[descent](suffix.md#divisor-exclusion). A prime label gives the
order of six two-part exactly \(2^q\), excluding the remaining case.

## Exponents with the same external residues

Let d be between \(s-1\) and \(q-2\). For each auxiliary prime
power \(p^a\) with \(p>3\), suppose \(v_2(p-1)\le d\). Choose an
odd common multiple L of the odd parts of \(p^{a-1}(p-1)\).
Take the unique odd u with
\[
           0<u<2L,\quad u=2^{q-1-d}\bmod L,\qquad F=2^d u .
\]
Then \(6^F=6^E\bmod p^a\) by Euler's theorem. For two and three
both powers vanish modulo \(p^a\) as soon as \(a\le\min(E,F)\).
Consequently every integer polynomial of the terminal input has
the same readings, including each individual product term and
the complete V. This holds for any set S. Reduction of a fraction
at an auxiliary modulus requires its denominator to be invertible.

In the full replay take \(d=s-1\) and start L with the odd part
of \(\operatorname{lcm}(1,\ldots,1000000)\). This covers all
moduli up to that limit, since each prime-power totient is at most
the limit. Include the odd parts of the six additional \(p-1\)
values below. L has 1,442,116 bits. The replay computes u with
one modular power and keeps the dyadic shift separate. It computes
the true terminal residue at each p independently by reducing E
modulo \(p-1\). The two bases agree at each p.

### Evaluating the full progression at six primes

I used the [existing convolution](grid_radial_chirp.py) with 8,192
columns and 16,384 rows. Each entry is a factor \(1+x^{1+30j}\).
The timings are CPU seconds for one full product **at that small
modulus**, on one low-priority thread.

| p | \(V(6^E)\bmod p\) | Seconds |
|---:|---:|---:|
| 65,537 | 1 | 0.024 |
| 999,983 | 230,062 | 0.041 |
| 998,244,353 | 624,413,032 | 0.040 |
| 665,765,279 | 448,011,163 | 0.041 |
| \(2^{61}-1\) | 608972407659726527 | 0.104 |
| \(2^{127}-1\) | 55155833782564298659210370486817325713 | 0.174 |

The fourth p is the [recorded divisor](grid_parallel_pelldiskmiddensereuse.md)
of \(N_{10}\). For the first three primes an independent calculation
used the exact odd order h of \(x^{30}\). Every h consecutive
terms multiply to \(1+x^h\), by \(T^h-1\) split over the field.
The orders were 1, 499,991 and 119, leaving 0, 220,140 and 8 terms
respectively. The actual gcd with the prize-size P remains unknown.

## A bound for larger auxiliary moduli

For any finite collection of moduli, choose L divisible by all
odd parts of their prime-power totients and take \(F=E(1+L)\).
This exponent has \(v_2(F)\ge q\), so it too gives gcd one.
Provided powers of two and three in the moduli have exponents
at most E, the raw powers \(6^F,6^E\) can differ at a modulus m
**exactly** when some prime \(p\mid m,\ p>3\) satisfies
\(v_2(\operatorname{ord}_p6)\ge q\). Indeed the difference of
exponents is EL, and passing to an odd prime power can change
the order only by an odd multiplier. Such a p is itself a prime
larger than \(10^{100000000}\) with \(p=1\bmod Q\).

For \(1<m<(Q+1)^2\), one can name the only possible p from m.
Its cofactor is at most Q, hence equals \(c=1+((m-1)\bmod Q)\).
One needs \(c\mid m\), \(p=m/c\) prime and \(p=1\bmod Q\).
To check the order condition at that prime use
\[
                   6^{E\,\operatorname{odd}(p-1)}\ne1\bmod p.
\]
This is a statement about which auxiliary moduli can distinguish
the two scalar powers. A difference in the powers need not persist
under an arbitrary further polynomial map.

For \(q=4,5,6\), the replay compared this rule to both powers
at every modulus in the indicated interval. All 5,597 outcomes
agreed, including 87 differences. Separately at \(q=16,20,\ldots,44\)
it used the first 128 labels and every auxiliary modulus from
2 through 256. The two powers matched throughout this range in
all eight rows. Direct products and the block calculation agreed
on each row for both exponents. Each row had shared factors among
the labels. Independent FLINT decisions and base-three tests
found 142 primes among 1,024 labels. The correct product recovered
all 142, while the substitution recovered none.
