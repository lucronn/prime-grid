"""Trace converged warp paths in the staged Clang sm_75 assembly, before allocation."""

from collections import Counter
from functools import cache
import re

from gfn_family_join_consecutive_bound import compact, digest


STEPS = 1584
WARPS = (1 << 21) // 32
BRANCH = re.compile(r"\bbra(?:\.uni)?\s+\$L__BB\d+_(\d+);")


class Paths:
    def __init__(self, body):
        self.blocks = {0: []}
        block = 0
        for raw in body.splitlines():
            line = raw.strip()
            label = re.match(r"\$L__BB\d+_(\d+):", line)
            if label:
                block = int(label[1])
                assert block not in self.blocks
                self.blocks[block] = []
            elif re.match(r"^(?:@!?%p\d+\s+)?[a-z][\w.]+\b", line):
                self.blocks[block].append(line)
        self.n = {k: len(v) for k, v in self.blocks.items()}

    def through(self, block, target, occurrence=0):
        indices = [i+1 for i, op in enumerate(self.blocks[block])
                   if (match := BRANCH.search(op)) and int(match[1]) == target]
        return indices[occurrence]

    def entry(self, warp, tag):
        """Charge both active sides of the copy fork within each 320-thread slot."""
        # Include return and the setup following the root copies.
        common = self.n[10]+1
        if warp >= 20:
            return common + self.through(0, 10)
        if (tag >> (4*(warp//10))) & 15 == 15:
            return common + self.through(0, 10, 1)
        if warp % 10 == 0:
            return common + self.n[0]
        if warp % 10 == 1:
            # 32..34, 35..50, 51..58 and 59..63 each have active lanes.
            return common + self.n[0] + self.n[4] + self.n[6] + self.through(8, 10)
        return common + self.through(0, 4) + self.through(4, 6) + self.through(6, 8) + self.n[8]

    def roles(self, label):
        ordinary = label == "ordinary"
        guarded = label in ("conditional", "joint")
        end = 27 if ordinary else (26 if guarded else 24)
        n = self.n
        assert n[end+1] == 1 and self.blocks[end+1] == ["ret;"]
        # Exclude only the grid stub. Include the real block and column barriers.
        assert "bar.sync" in self.blocks[11][-1]
        price = {"loop": n[11]-1+n[end], "I": self.through(13, 17)+n[17],
                 "F": n[13], "idle": self.through(13, end)}
        upper = self.through(13, 18)
        price["gap"] = upper + self.through(18, end)
        if ordinary:
            price["even"] = price["odd"] = upper + self.through(18, 26) + n[26]
            price["skip"] = upper + self.through(18, 25) + n[25]+n[26]
            price["seed"] = upper + self.through(18, 24) + n[24]+n[25]+n[26]
            assert n[18] - self.through(18, 24) == 8
        else:
            seam = end-2
            tail = self.through(seam, end)
            assert n[seam] - tail == 8
            prefix = upper + tail
            # The first seed bypasses the projection. A guarded even phase
            # also bypasses the two parity loads, visible before the next label.
            block = 21 if guarded else 18
            even = odd = prefix
            loads = [i+1 for i, op in enumerate(self.blocks[18]) if "ld.global.b8" in op]
            assert len(loads) == 2
            if guarded:
                assert self.through(18, 21) < min(loads)
                assert any("16384;" in op for op in self.blocks[18])
                even += self.through(18, 21)
                odd += n[18]
            else:
                assert self.through(18, seam) < min(loads) < self.through(18, seam, 1)
            price["even"] = even+n[block]
            price["odd"] = odd+n[block]
            price["first"] = even + self.through(block, seam)
            price["seed"] = odd + self.through(block, seam, 1)
        price["wrap"] = price["seed"]+8
        return price

    def middle(self):
        assert set(self.n) == {0, 2}
        assert any("1085276161;" in op for op in self.blocks[0])
        # Six of the eleven public primes exceed the terminal branch cutoff.
        return 512*8*(11*sum(self.n.values()) - 6*(self.n[0]-self.through(0, 2)))

    def moves(self):
        assert set(self.n) == {0, 3, 5}
        # One field also transposes the auxiliaries. All eleven copy the fields.
        entry = self.n[0]+10*self.through(0, 5)
        exit_path = 11*self.through(0, 3)+self.n[3]+10*self.through(3, 5)
        return WARPS*(entry+exit_path+22*self.n[5])


def workload(table, paths, label):
    """Sum all warp visits and 160 times the busiest of 160 schedulers per epoch."""
    prices = paths.roles(label)
    ordinary = label == "ordinary"

    @cache
    def load(column, phase, wrap):
        lower = 4*prices[("idle", "F", "I")[column]]
        if phase == 255:
            role = "gap"
        elif ordinary and phase == 0:
            role = "skip"
        elif phase == 128:
            role = "first"
        elif phase == 129:
            role = "seed"
        else:
            role = "odd" if phase % 2 else "even"
        per_scheduler = lower + 4*prices[role] + 8*prices["loop"]
        extra = prices["seed"] - prices["skip"] if role == "skip" else 0
        if wrap:
            extra += prices["wrap"] - prices["seed"]
        return 4*per_scheduler+extra, per_scheduler+extra

    entries = []
    for row in table:
        visits = [paths.entry(w, row[-1]) for w in range(32)]
        entries.extend(sum(visits[k::4]) for k in range(4))
    total, critical = sum(entries), 160*max(entries)
    counts = Counter()
    for epoch in range(142):
        peak = 0
        for block, row in enumerate(table):
            word = row[epoch]
            phase, action = word >> 24, word & 3
            counts[action] += 1
            wrap = block == 8 and phase == (0 if ordinary else 129)
            visits, cost = load(action, phase, wrap)
            total += visits
            peak = max(peak, cost)
        critical += 160*peak
    assert counts == {0: 48, 1: 2816, 2: 2816}
    return prices, total, critical


def sensitivity(reference, total, middle_saving):
    """Extra virtual visits per ordinary warp for the six shared/shuffle operations."""
    middle = .345700*middle_saving
    saving = middle + .653773*(1-total/(reference+16*WARPS))
    print("Sixteen extra visits on B, joint savings", f"{saving:.6%}")
    for target in (0, .0414, .0536):
        premium = (total/(1-(target-middle)/.653773)-reference)/WARPS
        print("Target", target, "required extra B visits per warp", round(premium, 6))


def compare(bodies, old, new):
    alternative = compact(new)
    assert digest(alternative) == "ab9a60e605edb5e376390d0e69ab1ae0eb9adfb999d19d1ca5485330f39e0c5f"
    for label in ("ordinary", "chain", "paired", "conditional", "split", "compact", "joint"):
        code = "split" if label == "compact" else label
        image = {"conditional": "paired", "joint": "split"}.get(code, code)
        table = old if label == "ordinary" else (alternative if label == "compact" else new)
        results = [workload(table, Paths(bodies[f"{code} pipeline{scalar}"]), code) for scalar in (1, 3)]
        assert results[0] == results[1]
        prices, total, peak = results[0]
        middle = Paths(bodies[image+" middle"]).middle()
        moves = 0 if label == "ordinary" else Paths(bodies[image+" move"]).moves()
        if label == "ordinary":
            reference = total, peak, middle
        print(label, prices, "visits, peak, middle, moves", total, peak, middle, moves)
        middle_saving = 1-(middle + moves/STEPS)/reference[2]
        changes = [.345700*middle_saving + .653773*(1-v/ref)
                   for v, ref in zip((total, peak), reference[:2], strict=True)]
        print(label, "profile-weighted savings, sum and peak", *(f"{s:.6%}" for s in changes))
        if label == "joint":
            sensitivity(reference[0], total, middle_saving)
