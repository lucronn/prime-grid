# Stripping forced exponent factors before matching columns and rows

Two full passes removed **2,386,495** more composites from the
[8,881,216 survivors](grid_parallel_pelldiskmiddenserectsparse.md).
The remaining **6,494,721** labels passed trial division through
16,777,216 as well as the earlier exclusions. This reduces the
remaining test count by **26.87%**. For a one-year sweep on one
device the allowance is 4.86 seconds per label.

The forward native pass used 8.69 CPU seconds and the inverse pass
9.39 seconds. Python preparation and checks used 0.14 and 0.27 CPU
seconds respectively, excluding compilation. Both ran on one
low-priority thread. Every new exclusion passed direct modular
substitution. No label was proved prime.

[Python replay](grid_parallel_pelldiskmiddenserectmore.py) ·
[Native screen](grid_parallel_pelldiskmiddenserectmore.cpp) ·
[Earlier period lists](grid_parallel_pelldiskmiddenserectdeep.md)

## A visible band

Put \(a=166096406+4i,\ b=104795165+4j,\ n=1+2^a3^b\) with
\(0\le i,j<8192\). At divisor 142,609 the entire band is
\[
                i=73+6900j\bmod17826 .
\]
The first two rows hit columns 73 and 6,973. The next residue
13,873 is outside the grid. The row after that hits column 2,947.
There are 3,767 positions in range, 977 on the starting mask,
and 974 still live when processing the divisor in increasing order.
The 974 fresh removals were the largest batch in this pass.

The base position and translations obey
\(n_{73,0}=0,\ 16^{17826}=1,\ 16^{6900}81=1\bmod142609\).
The replay checked those identities and matched the entire masked
band to an independent table of powers.

## Which axes need to be scanned?

Set \(x=a/2,\ y=b\). Both are odd and all surviving positions have
\(\gcd(x,y)=1\). The screens at 7 and 13 force exactly one of x and
y to be divisible by three. A hit at a prime p satisfies
\[
  4^x(-3)^y=1\bmod p.
\]
Every prime divisor is \(1\bmod3\) since \(n=1+3t^2\) and \(p>3\).
Let
\[
 d=\operatorname{ord}_p4,\quad e=\operatorname{ord}_p(-3),\quad
 g=\gcd(d,e),\qquad m_x=d/g,\quad m_y=e/g .
\]
The coprimality of the exponents forces the identities
\[
       \boxed{\ \gcd(x,d)=m_x,\qquad \gcd(y,e)=m_y\ } .
\]
In fact the two powers are inverses, so their orders have a common
value h dividing g. Then \(d/h=\gcd(x,d)\) and \(e/h=\gcd(y,e)\).
These two integers are coprime, while their gcd is \(g/h\).
Consequently \(h=g\).

Discard p if either forced multiplier is even. If \(3\mid g\) and
neither multiplier is divisible by three, a hit would make both
exponents coprime to three, also impossible. The implementation
uses two cheap earlier tests. A hit forces \(-12\) to be a fourth
power, since \(a=2\bmod4,\ b=1\bmod4\). And if neither 2 nor 3
is a cube then both powered bases retain the full ternary part
before applying the exponents, contradicting the single multiple
of three.

For each retained p, columns start at the least solution of
\(166096406/2+2i=0\bmod m_x\) and advance by \(m_x\). Rows
start at the least solution of \(104795165+4j=0\bmod m_y\)
and advance by \(m_y\). The two ratios in the forward pass are
\(4^{2m_x}\) and \((-3)^{-4m_y}\), of orders
\(g/\gcd(g,2)\) and \(g/\gcd(g,4)\), respectively. Generate at
most one complete period per axis and repeat its matches at the
corresponding spacings. A bucket lookup compares the full residues
before changing any bit.

For the 194,369 new eligible primes, visiting both full axes would
require 3,184,541,696 table entries. The two progressions and period
limits used 2,058,018,871, a reduction of 35.37%. Of the eligible
primes, 170,679 removed at least one position. These counts use
the original grid coordinates throughout.

| Forced multipliers | Fresh removals, increasing prime order |
|---|---:|
| Both one | 446,545 |
| \(m_x>1,\ m_y=1\) | 977,483 |
| \(m_x=1,\ m_y>1\) | 805,393 |
| Both greater than one | 157,074 |
| Total | 2,386,495 |

## Rebuilding and checking the masks

The replay reconstructs the starting mask from coprimality, the
two conditions at 7 and 13, and the earlier divisor sets. For
\(u=\operatorname{lcm}(\operatorname{ord}_p2,\operatorname{ord}_p3)\)
it includes the following earlier divisors.

* All primes through 131,072, plus 786,433 and 102,036,673.
* Every prime with \(u/\gcd(u,4)\le16382\).
* For even \(2\le j\le10\), primes with
  \(u/\gcd(u,\operatorname{lcm}(1,\ldots,j))\le2^{12-j/2}\).

The [earlier enumeration](grid_parallel_pelldiskmiddenserectdeep.md#why-no-other-prime-can-improve-the-result)
gave 32,397,061 as the largest relevant period divisor, so the
catalog goes through that prime plus the explicit 102,036,673.
After reconstructing the old mask, the new screen uses the other
eligible primes through \(2^{24}\).

| Mask | \(3\mid a\) | \(3\mid b\) | Total |
|---|---:|---:|---:|
| Starting | 4,871,278 | 4,009,938 | 8,881,216 |
| After new pass | 3,562,597 | 2,932,124 | 6,494,721 |

Every fresh clear independently recomputes \(2^a3^b+1\bmod p\)
by binary powering and ordinary modular reductions. A second run
compares inverse powers on both axes. On nine primes, including
one from each combination of forced multipliers near each end of
the new interval, a separate full-axis NumPy implementation counts
all hits on the starting mask. The four smaller controls give
178, 362, 152, 446 hits at 131,203, 131,251, 131,431, 131,437.
The four upper controls give 5, 5, 2, 5 hits at 16,767,349,
16,767,433, 16,767,991, 16,769,167.

The forward and inverse runs produced the same SHA-256 digests.
The first is the previously published mask, the second is the
new mask. Rows are in increasing j, each little-endian with bit i
for column i.

~~~text
eac089324ff591f6ed2049610bc302d0e3a812d32f13436854cedc7d9b32fe7e
be462e1af006d932d9cf819be53a05e223e6d4790bd954b83b3995118e25722e
~~~

The Python function **survivors()** returns the new list of row
integers. The temporary executable and packed intermediate files
are removed on exit. Use the following command for the forward pass
and append the flag **--inverse** for the separate inverse pass.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectmore.py
~~~
