# Division-free squaring in the shifted midpoint chain

The [one-chain test](grid_record_neighbor.md) repeatedly updates a
trace by \(x\mapsto x^2-2\bmod N\). With
\[
 H=2^s,\quad K=a^2,\quad D=2^p,\quad
 N=HK(D-1)^2-1,\qquad R=H^3,
\]
each update needs **one large square**, three multiplications by
the single word \(K\), and shifts, additions and subtractions. The
[implementation](grid_record_redc.cpp) uses GMP. At 332,192,857 bits
the update took **0.890 CPU seconds**, compared with **4.799 seconds**
for squaring followed by general GMP modular reduction in one paired
measurement.

## Three low-block cancellations

For nonnegative \(X\), set \(b=X\bmod H\) by taking its low \(s\)
bits. Since \(N=-1\bmod H\), the exact update
\[
 L(X)=\frac{X+bN}{H}
     =\left\lfloor X/H\right\rfloor+
        Kb\left(1-2^{p+1}+2^{2p}\right)
\]
uses a right shift and the shifted copies of \(Kb\). Apply it
three times. The result \(L^3(X)\) is
\[
   \frac{X+mN}{R},\qquad
   m=b_0+Hb_1+H^2b_2,\qquad 0\le m<R ,
\]
where \(b_i\) is the low block at the start of step \(i\). This is
Montgomery reduction with no stored inverse.

Represent \(x\bmod N\) by a signed integer \(v=xR\bmod N\), with
\(|v|<2N\). Precompute the least nonnegative \(c=2R\bmod N\).
The update is
\[
                     v'=L^3(v^2)-c.
\]
If \(4N<R\), then \(0\le L^3(v^2)<4N^2/R+N<2N\).
Therefore \(-N<v'<2N\), and negating this at the first checkpoint
also preserves the magnitude bound. There is no normalization or
general division in the loop. To read a signed value, first add
\(2N\) if it is negative, apply \(L^3\) once, and subtract \(N\)
if necessary. Startup, initial conversion and the final three-trace
identity still use ordinary reductions.

At \(s=111062969,\ p=110564921,\ a<2^{29}\), \(K<2^{58}\) and
\(R/N>2^{2(s-p)-58}=2^{996038}\). The number of cancellations
per square is independent of this margin.

## Controls and timings

The direct loop uses the same GMP square, subtracts two and calls
the ordinary remainder operation. The two versions agreed at all
three checkpoints and at the final decision of **519 complete
chains** through 12,395 bits, including 14 positive decisions.
The smaller cases through \(p=127\) also agreed with GMP's primality
routine. Larger-width checks used zero, one, two, near-modulus values,
both signs, the limits of the signed working interval and random
chain starts. Decoded states agreed after each of eight warmup steps
and after every timing pair.

The table gives median CPU microseconds per update in six alternating
pairs of batches, with \(s=p+66,\ a=26320299\), using GMP 6.3.0
on one low-priority arm64 thread. It measures the squaring loop
alone. The last row uses \(p=333333\), far below the record width.

| Modulus bits | Steps per batch | Direct µs | Sparse µs | Ratio |
|---:|---:|---:|---:|---:|
| 1,679 | 4,096 | 0.818 | 0.365 | 2.241× |
| 3,953 | 2,048 | 3.191 | 1.161 | 2.749× |
| 12,395 | 256 | 19.826 | 6.160 | 3.218× |
| 98,417 | 32 | 433.641 | 114.391 | 3.791× |
| 1,000,115 | 4 | 6,523.250 | 1,491.375 | 4.374× |

## One record-width operation

For the surviving midpoint 8,212,239, \(s=111062969,\ p=110564921\),
the modulus has 332,192,857 bits. With the valid trace seed 11 the
encoded operation decoded to 119. For timing, GMP's default generator
seeded with 20261218 supplied one uniform state in Montgomery form.
I decoded a copy before timing and compared the two complete output
residues afterward. They agreed, with low 64 bits 5148144162386687457.
The sparse step took 0.889866 CPU seconds and the ordinary one
4.799460, a 5.39-fold ratio for that pair. Conversion and verification
were outside the timers.

The test requires \(s+2p-1=332192810\) dependent updates per label.
Extrapolating the single sparse timing at constant speed gives
**9.37 years for one input on this CPU thread**. This is an arithmetic
projection from one sample. The optimized GPU cost is unknown.

Even at 320 GB/s, writing one full-width residue per update requires
at least 43,106 seconds per candidate and over 9,200 device-years for
all 6,755,802 shifted survivors. This counts writes alone for a design
that materializes each residue in device memory. A one-year search
still needs a much more selective test or a way around that data
movement. [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Replay

The final invocation runs the two record-width checks.

~~~sh
rtk proxy nice -n 19 python3 - <<'PY'
from tempfile import TemporaryDirectory
from subprocess import run, check_output

with TemporaryDirectory() as folder:
    flags = check_output(['rtk', 'proxy', 'pkg-config', '--cflags', '--libs', 'gmpxx'],
                         text=True).split()
    executable = folder + '/redc'
    run(['rtk', 'proxy', 'clang++', '-std=c++17', '-O3', 'grid_record_redc.cpp',
         *flags, '-o', executable], check=True)
    run(['rtk', 'proxy', executable], check=True)
    run(['rtk', 'proxy', executable, '--full-step'], check=True)
PY
~~~
