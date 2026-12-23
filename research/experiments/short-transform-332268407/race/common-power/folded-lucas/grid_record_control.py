"""Check actual primality on sampled Prime Grid rows at a smaller Mersenne exponent."""
from math import sqrt
from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import DIAGONAL, LAST, WIDTH, cpu, small_primes, viewer_rows

P = (1 << 89)-1
ROWS = range(127, WIDTH//2, 128)
CUTOFF = 997


def sample():
    """Take every 128th row and test each prime against its upper-right pixel."""
    program = f"""
    const W={WIDTH};
    for(let y={ROWS.start}; y<{ROWS.stop}; y+={ROWS.step}){{
        const high=last-y*W;
        const row=primeProgression(high,W-1,1);
        const next=primeProgression(high+W-1,W-1,1);
        const labels=[];
        for(let x=0;x<W-1;x++) if(row[x]) labels.push(high-x,next[x]);
        process.stdout.write(Buffer.from(new Uint32Array(labels).buffer));
    }}
    """
    result = np.frombuffer(viewer_rows(program), "<u4").reshape(-1, 2)
    n = result[:, 0].astype(np.int64)
    overlap = result[:, 1].astype(bool)
    assert np.array_equal((LAST-n)//WIDTH % 128, np.full(len(n), 127))
    assert np.all((LAST-n) % WIDTH < WIDTH-1)
    assert all(fmpz(int(v)).is_prime() for v in n)
    assert np.array_equal(overlap, [bool(fmpz(int(v)+DIAGONAL).is_prime()) for v in n])
    return n, overlap


def scaled_coefficient():
    value = 4
    for _ in range(87):
        value = (value*value-2) % P
    assert value == 0
    s = int(fmpz.primorial_ui(13))
    m = 17*19
    h = m*pow(P*P*m, -1, s)
    assert h == 7_980_361 and 16*h*(LAST**2-1) < P
    return h*P*P


def trial(n, c, delta):
    product = n*(n+delta)-1
    keep = np.ones(len(n), bool)
    for q in small_primes(CUTOFF):
        keep &= (1+(c % q)*(product % q)) % q != 0
        if q == 19:
            assert keep.all()
    return keep


def certified(product, c):
    n = fmpz(1+c*(product-1))
    assert n % 3 == 1
    w = pow(fmpz(3), (n-1)//P, n)
    if w == 1:
        return bool(n.is_prime())
    accept = pow(w, P, n) == 1
    if accept:
        # Independently check the P-order proof with Python integers.
        assert 1 < w < n and pow(int(w), P, int(n)) == 1
    assert accept == bool(n.is_probable_prime())
    return accept


def decide(n, c, delta):
    survivors = trial(n, c, delta)
    wins = np.zeros(len(n), bool)
    wins[survivors] = [certified(int(v), c) for v in (n*(n+delta))[survivors]]
    return survivors, wins


def report(label, mask, wins, passed):
    total = int(mask.sum())
    final = int((passed & mask).sum())
    hits = int((wins & mask).sum())
    print(label, total, final, hits, round(hits/total, 6), round(hits/final, 6))
    return final, hits


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    started = cpu()
    n, overlap = sample()
    c = scaled_coefficient()
    print("Sampled rows, labels, pairs", len(ROWS), len(n), int(overlap.sum()))
    print("Group, initial, survived 997, proven primes, raw rate, rate after 997")
    passed, wins = decide(n, c, 0)
    total, count = report("Center", np.ones(len(n), bool), wins, passed)
    report("Without diagonal neighbor", ~overlap, wins, passed)
    selected, hits = report("With diagonal neighbor", overlap, wins, passed)
    rate = count/total
    expected = rate*selected
    sd = sqrt(expected*(1-rate)*(total-selected)/(total-1))
    print("Conditional expected center hits, difference in SD", round(expected, 3),
          round((hits-expected)/sd, 3))
    paired, both = decide(n[overlap], c, DIAGONAL)
    actual = report("Product of both labels", np.ones_like(paired), both, paired)
    assert (len(n), total, count) == (218285, 113393, 8095)
    assert (int(overlap.sum()), selected, hits) == (31142, 16084, 1118)
    assert actual == (14955, 1085)
    print("Center and product both prime", int((wins[overlap] & both).sum()))
    print("CPU seconds including viewer", round(cpu()-started, 3))


if __name__ == "__main__":
    main()
