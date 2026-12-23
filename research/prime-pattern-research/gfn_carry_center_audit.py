"""Check adjacent primitive-root pairs and the actual forward stripe calls."""

from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_skip_bank import front, sources
from gfn_skip_compact_sets import readout


R = 1 << 32
K = R//4
LIMIT = R//2


def error(w, q):
    residue = R*w % q
    return min(residue, q-residue)


def rounded(x, residual, q):
    return (x*residual+LIMIT*q)//R


def pairs(q):
    """All signs and either orientation, independently at each two-depth run."""
    generator = next(x for x in range(2, q) if pow(x, q//2, q) == q-1)
    plain = K//2+2*abs(q-K)
    cap = unpaired = q+rounded(q, q//2, q)
    total = 0
    for depth in (1, 3, 5, 7):
        order = 1 << (depth+3)
        root = pow(generator, (q-1)//order, q)
        assert pow(root, order//2, q) == q-1
        options = set()
        for exponent in range(1, order, 2):
            w = pow(root, exponent, q)
            for parent in (w*w % q, pow(w, -2, q)):
                options.add((error(parent, q), error(w, q)))
                total += 1
        first = plain+rounded(unpaired, max(a for a, b in options), q)
        unpaired = first+rounded(first, max(b for a, b in options), q)
        candidates = []
        for a, b in options:
            first = plain+rounded(cap, a, q)
            candidates.append(first+rounded(first, b, q))
        cap = max(candidates)
        assert cap < LIMIT
    return cap, unpaired, total


def finish(q, cap, divide):
    """Use the old biased and skipped middle. Check the signed octet and inverse."""
    pad = max(q-K, 2*(K-q))
    for depth in range(9, 18):
        if depth%2:
            cap = q+pad+(cap*(q//2)+R-1)//R
        else:
            cap += rounded(cap, q//2, q)
        assert cap < LIMIT
    assert cap < 3*K//2
    x = max(K//2, q-K//2, cap-q)
    z = rounded(x, q//2, q)
    numerator = max((k+1)*x*x+(7-k)*x*z for k in range(8))
    assert 2*x < LIMIT and numerator+LIMIT*q < 1 << 63
    raw = (numerator+LIMIT*q)//R
    if divide:
        prefix = K//2+2*abs(q-K)
        assert max(prefix+raw, 2*rounded(prefix, q//2, q)) < LIMIT
        join = 3*prefix
    else:
        assert raw < 3*K//2
        join = raw+max(K//2, q-K//2, raw-q)
    assert join < LIMIT and pad < q//4
    inverse = q+2*((q+3)//4)
    for d in range(16, 0, -1):
        if d%2:
            inverse += rounded(inverse, q//2, q)
        else:
            inverse = q+pad+(inverse*(q//2)+R-1)//R
        assert inverse < LIMIT
    assert rounded(inverse, q//2, q)*4 <= 3*q
    return cap, x, raw, join, inverse


def calls(source):
    body = source.split("PAIR_INLINE ColumnWords stripe_run(", 1)[1]
    body = body.split("    } else {\n", 1)[1].split("    return x;", 1)[0]
    pattern = r"stripe_pair<Inverse,Base,(\d),(\d)>\(x.r(\d+),x.r(\d+),q,nq,(header|root\d)\.([ab])\);"
    sequence = re.findall(pattern, body)
    assert len(sequence) == body.count("stripe_pair<") == 32
    indices = [0]*16
    result = []
    for d, g, i, j, key, part in sequence:
        i, j, d, g = map(int, (i, j, d, g))
        slot = 2*(0 if key == "header" else int(key[4:]))+int(part=="b")
        assert slot == (1 << d)+g
        assert indices[i] == indices[j] == slot//2
        indices[i] = indices[j] = slot
        result.append((d, i, j, slot))
    return result


def audit(point):
    data = sources("packed", point)
    sequence = calls(data[front.LAYOUT])
    with TemporaryDirectory() as tmp:
        for key, value in data.items():
            (Path(tmp)/key).write_text(value)
        bank = readout(Path(tmp))
    reports = []
    checked = bad = count = 0
    for field in range(11):
        offset = 2048*field
        q = bank[offset][0]
        cap, unpaired, choices = pairs(q)
        count += choices
        physical = q+rounded(q, q//2, q)
        for depth, base in ((1, 0), (5, 512)):
            peak = 0
            for lane in range(32):
                words = [physical]*16
                previous = [0]*16
                for d, i, j, slot in sequence:
                    w, t = bank[offset+base+64*(slot//2)+2*lane+slot%2]
                    assert pow(w, 1 << (depth+d+1), q) == q-1
                    assert abs(R*w-t*q) == error(w, q)
                    if d:
                        assert previous[i] == previous[j]
                        a = previous[i]
                        s = w*w % q
                        assert (s in (a % q, -a % q) or a*s % q in (1, q-1))
                        bad += (s+1) % q not in (a % q, -a % q) and a*(s+1) % q not in (1, q-1)
                    assert words[i] == words[j]
                    plain = words[i] if d%2 else K//2+2*abs(q-K)
                    words[i] = words[j] = plain+rounded(words[j], error(w, q), q)
                    assert words[i] < LIMIT
                    previous[i] = previous[j] = w
                    checked += 1
                peak = max(peak, max(words))
            physical = peak
        assert physical <= cap
        reports.append((physical, cap, unpaired, *finish(q, cap, field < 6)))
    assert sum(row[2] >= LIMIT for row in reports) == 2
    assert checked == 22528 and bad > 0
    print(point, "paired options, packed calls, wrong-square failures", count, checked, bad)
    print("Physical, orientation-free, unpaired, terminal, folded, raw, join, inverse maxima",
          *map(max, zip(*reports, strict=True)))
    return reports


if __name__ == "__main__":
    assert audit("one") == audit("four")
