"""Reuse the field-sector model to charge retimed column tasks and held-tile reads."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_placement import (BARRIER_US, ORIGINAL, PER_STEP_US, TASKS, TILES,
                                        WORK, capacity_check, columns, schedule)


ROOT = Path(__file__).resolve().parent
HURDLE = PER_STEP_US*.02382*32/31
ASSIGNMENT = r"""
std::array<int,held> destination;
void assign_slots(const Schedule& waves, int slots, int mode) {
    std::vector<int> free;
    for (int j=slots-1; j>=0; --j) free.push_back(j);
    destination.fill(-1);
    for (const auto& wave : waves) {
        for (int j : wave.inverse) {
            if (j>=held) continue;
            require(destination.at(j)==-1);
            if (mode==0) {
                destination[j] = j%slots;
            } else {
                require(!free.empty());
                destination[j] = free.back();
                free.pop_back();
            }
        }
        if (mode==0) continue;
        const int count = int(wave.forward.size());
        for (int i=0; i<count; ++i) {
            const int j = wave.forward[mode==1 ? i : count-1-i];
            if (j<held) free.push_back(destination.at(j));
        }
    }
    require(int(free.size())==slots);
    for (int p : destination) require(0<=p && p<slots);
}
"""

DRIVER = r"""
void measure(int label, const Schedule& waves, int slots, int mode, int first, int last,
             bool phase_only=false) {
    assign_slots(waves,slots,mode);
    verify_retimed(waves,slots);
    for (int size=first; size>=last; --size) {
        for (Order order : {Order::phase,Order::striped}) {
            if (phase_only && order==Order::striped) continue;
            const auto counts = replay_retimed(waves,size*mib/2,order);
            assert(counts.requests == 6*image+4*mib+rows*(fields+1));
            std::printf("%d %d %d %d %d\n",label,size,int(order),counts.fills,counts.drains);
        }
    }
}

int main() {
    check_cache();
    for (int size=8; size>=6; --size) {
        for (Order order : {Order::phase,Order::striped}) {
            const auto counts = Boundary{Layout{Plan::records},Cache(size*mib/2)}.run(order);
            assert(counts.requests == 6*image+4*mib+rows*(fields+1));
            std::printf("0 %d %d %d %d\n",size,int(order),counts.fills,counts.drains);
        }
    }
    measure(1,retimed(),80,0,8,8);
    int label, count, slots, test;
    while (std::scanf("%d %d %d %d",&label,&count,&slots,&test)==4) {
        Schedule waves(count);
        int inverted=0, carried=0, forwarded=0;
        for (int t=0; t<count; ++t) {
            auto& wave = waves[t];
            int i, f, carry;
            require(std::scanf("%d %d %d",&i,&f,&carry)==3);
            if (t==0) {
                for (int j=held; j<held+tasks; ++j) wave.inverse.push_back(j);
            }
            while (i-- && inverted<held) wave.inverse.push_back(inverted++);
            while (f-- && forwarded<carried*tasks) wave.forward.push_back(forwarded++);
            if (carry) wave.carry = carried++;
        }
        require(inverted==held && forwarded==held+tasks && carried==tiles);
        if (test) {
            if (test==1) measure(label,waves,slots,1,7,7,true);
            else measure(label,waves,slots,1,8,6);
        } else {
            for (int mode=0; mode<3; ++mode) {
                const bool stress = (mode==1 && label>=7) || (mode==2 && label>=8);
                measure(label+10*mode,waves,slots,mode,8,stress ? 6 : 8);
            }
        }
    }
}
"""


def compile_cache(folder):
    code = (ROOT / "gfn_warp_ring.cpp").read_text().split("int main(")[0]
    replacements = [
        ("constexpr int ring_size = 80;", ""),
        ("using Schedule = std::array<Epoch,last_epoch+1>;",
         "using Schedule = std::vector<Epoch>;\n"+ASSIGNMENT),
        ("    Schedule schedule;", "    Schedule schedule(last_epoch+1);"),
        ("wave.forward.size() <= 20", "wave.forward.size() <= 40"),
        ("j < held ? j%capacity", "j < held ? destination.at(j)"),
        ("task%ring_size", "destination.at(task)"),
    ]
    for before, after in replacements:
        assert code.count(before) == 1
        code = code.replace(before, after)
    binary = folder / "traffic"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-Wno-unused-function", "-Wno-unused-const-variable", "-x", "c++", "-", "-o", binary],
        input=code+DRIVER, check=True, timeout=15, text=True)
    return binary


def replay(binary, cases, test=0, skew=False):
    rows = []
    for r, extra in cases:
        first = 4-extra if skew else extra
        capacity_check(r, extra, first)
        waves = list(schedule(r, extra, first))
        slots = 58+2*r
        assert len(waves) == columns(r, slots, 660, extra, first)[0]
        assert sum(c for _, _, c in waves)*TASKS == TILES*TASKS
        label = 10*r+extra if test else r
        rows.append((label, len(waves), slots, test))
        rows.extend(waves)
    data = "".join(" ".join(map(str, row))+"\n" for row in rows)
    output = run([binary], input=data, check=True, timeout=30, text=True, capture_output=True)
    totals = {}
    for line in output.stdout.splitlines():
        label, size, order, fills, drains = map(int, line.split())
        assert (label, size, order) not in totals
        totals[label, size, order] = 176+(fills+drains)/32768
    if not test:
        assert len(totals) == 78
    for size in (6, 7, 8):
        assert totals[0, size, 0] == (445.390625 if size == 6 else 360.140625)
        assert totals[0, size, 1] == 445.390625
    assert abs(totals[1, 8, 0]-529.953)<.000501 and abs(totals[1, 8, 1]-572.018)<.000501
    return totals


def results(totals):
    print("Required internal us", HURDLE)
    print("Original and former retiming (phase, striped)", [totals[j, 8, i] for j in (0, 1)
                                                           for i in (0, 1)])
    for r in range(4, 11):
        epochs, hot = columns(r, 58+2*r, 660)
        net = PER_STEP_US*(ORIGINAL-hot)*(40*512)/WORK-(epochs-130)*BARRIER_US
        for mode in range(3):
            label = r+10*mode
            for size in (8, 7, 6):
                if (label, size, 0) not in totals:
                    continue
                traffic = [totals[label, size, i] for i in range(2)]
                cost = [3.2768*(traffic[i]-totals[0, size, i]) for i in range(2)]
                margin = [net-debit-HURDLE for debit in cost]
                if size == 8:
                    assert (min(margin)>0) == ((label, 7, 0) in totals)
                print(r, mode, size/2, *(round(v, 5) for v in
                      (*traffic, *margin, net-max(cost)/4-HURDLE)))


def gap_test(binary, skew=False):
    cases = [(r, a) for r in (7, 8) for a in (range(5) if skew else range(2, 23-2*r, 2))]
    screen = replay(binary, cases, test=1, skew=skew)
    selected = []
    for r, extra in cases:
        first = 4-extra if skew else extra
        epochs, hot = columns(r, 58+2*r, 660, extra, first)
        net = PER_STEP_US*(ORIGINAL-hot)*40*512/WORK-(epochs-130)*BARRIER_US
        value = screen[10*r+extra, 7, 0]
        margin = net-HURDLE-3.2768*(value-screen[0, 7, 0])
        print("Gap probe", r, extra, first, hot, round(value, 6), round(margin, 6))
        if extra == 2:
            target = -10.58092 if r == 7 else -16.16297
            assert abs(margin-target) < .00001
        if margin > 0:
            selected.append((r, extra, net))
    if selected:
        panel = replay(binary, [(r, a) for r, a, _ in selected], test=2, skew=skew)
        for r, extra, net in selected:
            label = 10*r+extra
            assert panel[label, 7, 0] == screen[label, 7, 0]
            margins = [net-HURDLE-3.2768*(panel[label, s, i]-panel[0, s, i])
                       for s in (8, 7, 6) for i in (0, 1)]
            print("Full gap panel", r, extra, *(round(v, 5) for v in margins))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with TemporaryDirectory() as temp:
        binary = compile_cache(Path(temp))
        results(replay(binary, [(r, 2) for r in range(4, 11)]))
        gap_test(binary)
        gap_test(binary, skew=True)
