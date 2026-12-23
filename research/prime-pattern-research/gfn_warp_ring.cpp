// Traffic and lifetime model for columns and signed carry. One address is a 32-byte sector.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
constexpr int tiles = 128;
constexpr int rows = 512;
constexpr int fields = 11;
constexpr int sectors = 4;
constexpr int group_size = rows*fields;
constexpr int work_groups = tiles*sectors;
constexpr int scratch_groups = 5*sectors;
constexpr int draw_base = (work_groups+scratch_groups)*group_size;
constexpr int addresses = draw_base+tiles*rows*2;
constexpr int mib = 1024*1024/32;
constexpr int image = work_groups*group_size;
static_assert(image == 88*mib);
constexpr int total_base = 8*image+4*mib;

enum class Plan { separate, tail16, tail8, records };
constexpr std::array<const char*,4> names{"separate","tail16","tail8","records"};

struct Layout {
    Plan plan;
    int head() const {
        if (plan == Plan::tail16) return 2;
        if (plan == Plan::tail8) return 3;
        return sectors;
    }

    // The final tile is inverted early, using its own location in the work image.
    int group(int tile, int sector, bool carried) const {
        assert(tile >= 0 && tile < tiles && sector >= 0 && sector < sectors);
        if (!carried && tile == tiles-1) return tile*sectors+sector;
        const int base = work_groups+sector;
        if (plan == Plan::separate) {
            return base+sectors*(carried ? 3+tile%2 : tile%3);
        }
        // A carried tail replaces its own preceding halo in a fourth slot.
        if (sector >= head()) return base+sectors*((tile+4-int(carried))%4);
        return base+sectors*(tile%3);
    }

    int slots() const {
        return plan == Plan::separate ? 20 : 3*sectors+sectors-head();
    }
};

void require(bool condition) {
    if (!condition) throw std::logic_error("unordered or stale tile access");
}

// All field planes and rows use the same sector permutation. Test the whole
// lifetime of each group including simultaneous readers in distinct stages.
void check_lifetime(Layout layout, bool destroy_tail=false) {
    enum class Stage { inverse, carry, forward };
    std::array<int,work_groups+scratch_groups> contents{};
    for (int t=0; t<tiles; ++t) {
        for (int s=0; s<sectors; ++s) contents[t*sectors+s] = t+1;
    }
    for (int epoch=0; epoch<tiles+2; ++epoch) {
        std::array<int,work_groups+scratch_groups> readers{}, writers{};
        auto read = [&](int group, int label, Stage stage) {
            require(contents.at(group) == label);
            readers[group] |= 1 << int(stage);
        };
        auto write = [&](int group, int label, Stage stage) {
            require(!writers.at(group));
            writers[group] = 1 << int(stage);
            contents[group] = label;
        };
        auto inverse = [&](int tile) {
            for (int s=0; s<sectors; ++s)
                read(tile*sectors+s,tile+1,Stage::inverse);
        };
        auto store_inverse = [&](int tile) {
            for (int s=0; s<sectors; ++s)
                write(layout.group(tile,s,false),1000+tile,Stage::inverse);
        };
        const int c = epoch-1;
        const int f = epoch-2;
        if (epoch < tiles-1) inverse(epoch);
        if (epoch == 0) inverse(tiles-1);
        if (c >= 0 && c < tiles) {
            if (c == 0 || layout.plan != Plan::records) {
                const int p = (c+tiles-1)%tiles;
                read(layout.group(p,3,false),1000+p,Stage::carry);
            }
            for (int s=0; s<sectors; ++s)
                read(layout.group(c,s,false),1000+c,Stage::carry);
        }
        if (f >= 0) {
            for (int s=0; s<sectors; ++s)
                read(layout.group(f,s,true),2000+f,Stage::forward);
        }
        if (epoch < tiles-1) store_inverse(epoch);
        if (epoch == 0) store_inverse(tiles-1);
        if (c >= 0 && c < tiles) {
            for (int s=0; s<sectors; ++s) {
                const int dest = layout.group(c,s,!(destroy_tail && s==3));
                write(dest,2000+c,Stage::carry);
            }
        }
        if (f >= 0) {
            for (int s=0; s<sectors; ++s)
                write(f*sectors+s,3000+f,Stage::forward);
        }
        for (int g=0; g<work_groups+scratch_groups; ++g)
            require(!writers[g] || !(readers[g] & ~writers[g]));
    }
    for (int g=0; g<work_groups; ++g) require(contents[g] == 3000+g/sectors);
}

struct Counters {
    int requests = 0;
    int fills = 0;
    int drains = 0;
};

enum class Index { fully, physical, low, fold, mix };

// Bijection for the three-slot record layout, with the work and scratch
// arrays followed by draws. Offsets and the hash are modeling choices.
int physical(int tag) {
    constexpr int draws = image+3*sectors*group_size;
    if (tag >= draw_base) {
        const int t = (tag-draw_base)/(2*rows);
        const int row = (tag-draw_base)/2%rows;
        return draws+2*(row*tiles+t)+tag%2;
    }
    const int group = tag/group_size;
    const int row = tag%group_size/fields;
    const int field = tag%group_size%fields;
    if (group < work_groups)
        return (field*rows+row)*work_groups+group;
    const int slot = (group-work_groups)/sectors;
    assert(slot < 3);
    return image+((slot*fields+field)*rows+row)*sectors+group%sectors;
}

// One list entry per sector. Full-sector stores allocate without a read.
class Cache {
    struct Line {
        int newer = -1, older = -1;
        bool dirty = false;
    };
    struct Set {
        int used = 0;
        int newest = -1, oldest = -1;
    };
    static constexpr int set_count = 8192;
    std::vector<Line> lines;
    Index mapping;
    std::vector<Set> sets;
    const int limit;
    Counters counts;

    int bucket(uint32_t sector) const {
        switch (mapping) {
            case Index::low: return sector%set_count;
            case Index::fold: return (sector^(sector>>13))%set_count;
            case Index::mix: return (sector*2654435761u)>>19;
            default: return 0;
        }
    }

    void detach(int index, Set& set) {
        const auto& item = lines[index];
        if (item.older >= 0) lines[item.older].newer = item.newer;
        else set.oldest = item.newer;
        if (item.newer >= 0) lines[item.newer].older = item.older;
        else set.newest = item.older;
    }

public:
    explicit Cache(int capacity, Index mode=Index::fully)
        : lines(addresses), mapping(mode),
          sets(mode == Index::fully || mode == Index::physical ? 1 : set_count),
          limit(capacity/int(sets.size())) { assert(limit > 0); }

    void touch(int index, bool write) {
        assert(index >= 0 && index < addresses);
        if (mapping != Index::fully) index = physical(index);
        auto& set = sets[bucket(index)];
        ++counts.requests;
        auto& item = lines[index];
        if (index == set.newest) {
            item.dirty |= write;
            return;
        }
        if (item.newer != -1) {
            detach(index,set);
        } else {
            counts.fills += !write;
            if (set.used == limit) {
                const int victim = set.oldest;
                counts.drains += lines[victim].dirty;
                detach(victim,set);
                lines[victim] = Line{};
            } else {
                ++set.used;
            }
        }
        item.newer = -1;
        item.older = set.newest;
        item.dirty |= write;
        if (set.newest >= 0) lines[set.newest].newer = index;
        else set.oldest = index;
        set.newest = index;
    }

    Counters drained() const {
        Counters result = counts;
        for (const auto& set : sets) {
            int size = 0;
            for (int i=set.newest; i != -1; i=lines[i].older) {
                result.drains += lines[i].dirty;
                ++size;
            }
            assert(size == set.used);
        }
        return result;
    }
};

// Every column block needs its whole input before it can start writing.
// The optional row-local pilot deliberately relaxes that restriction.
enum class Order { phase, striped, pilot };
constexpr const char* order_name[] = {"phase","striped","pilot"};

template<typename Apply>
void visit_epoch(Order order, int roles, Apply stage) {
    if (order == Order::pilot) {
        for (int r=0; r<rows; ++r)
            for (bool write : {false,true})
                for (int role=0; role<roles; ++role) stage(role,r,write);
        return;
    }
    for (bool write : {false,true}) {
        if (order == Order::striped) {
            for (int r=0; r<rows; ++r)
                for (int role=0; role<roles; ++role) stage(role,r,write);
        } else {
            for (int role=0; role<roles; ++role)
                for (int r=0; r<rows; ++r) stage(role,r,write);
        }
    }
}

struct Boundary {
    Layout layout;
    Cache cache;

    void halo(int tile, int row) {
        const int last = (tile+tiles-1)%tiles;
        const int previous = tile ? row : (row+rows-1)%rows;
        const int group = layout.group(last,3,false);
        for (int j=0; j<fields; ++j)
            cache.touch(group*group_size+previous*fields+j,false);
        cache.touch(draw_base+(last*rows+previous)*2+1,false);
    }

    void stage(int epoch, int row, int role, bool write) {
        // 0 inverse, 1 carry, 2 forward. Role 3 is the initial held tile.
        const int t = role == 3 ? tiles-1 : epoch-role;
        if (role == 3 && epoch != 0) return;
        if (t < 0 || t >= tiles || (role == 0 && t == tiles-1)) return;
        const bool external = role == 3 || (!write && role == 0) || (write && role == 2);
        const bool carried = role == 2 || (write && role == 1);
        if (role == 1 && !write && t && layout.plan != Plan::records) halo(t,row);
        for (int j=0; j<fields; ++j) {
            for (int s=0; s<sectors; ++s) {
                const int g = external ? t*sectors+s : layout.group(t,s,carried);
                cache.touch(g*group_size+row*fields+j,write);
            }
        }
        if (role == 1 && !write) {
            for (int s=0; s<2; ++s) cache.touch(draw_base+(t*rows+row)*2+s,false);
        }
    }

    Counters run(Order order) {
        for (int e=0; e<tiles+2; ++e) {
            if (e == 1) {
                for (int r=0; r<rows; ++r) halo(0,r);
            }
            visit_epoch(order,4,[&](int role, int r, bool write) { stage(e,r,role,write); });
        }
        return cache.drained();
    }
};

// Retiming assigns one 16-column field task to a half-block. Each epoch
// has 20 inverse and 20 forward roles. The first two have vacant forward
// roles that invert tile 127 into its own work area.
constexpr int tasks = 2*fields;
constexpr int held = (tiles-1)*tasks;
constexpr int ring_size = 80;
constexpr int last_epoch = (tiles*tasks-1)/20+3;
struct Epoch {
    std::vector<int> inverse, forward;
    int carry = -1;
};
using Schedule = std::array<Epoch,last_epoch+1>;

Schedule retimed() {
    Schedule schedule;
    for (int t=0; t<tiles; ++t) {
        auto& tile = schedule[t*tasks/20+2].carry;
        assert(tile == -1);
        tile = t;
        for (int g=0; g<tasks; ++g) {
            const int j = t*tasks+g;
            schedule[j >= held ? g/20 : j/20].inverse.push_back(j);
            schedule[j/20+3].forward.push_back(j);
        }
    }
    return schedule;
}

// Validate all task lifetimes in units of one 512 by 16 field block.
// A slot freed in an epoch is not available until its grid barrier.
void verify_retimed(const Schedule& schedule, int capacity) {
    std::vector<int> live(capacity+tasks,-1);
    auto slot = [&](int j) { return j < held ? j%capacity : capacity+j-held; };
    int next = 0;
    for (const auto& wave : schedule) {
        require(wave.forward.size() <= 20 && wave.inverse.size()+wave.forward.size() <= 40);
        for (int j : wave.inverse) require(live[slot(j)] == -1);
        if (wave.carry >= 0) {
            require(wave.carry == next++);
            if (!wave.carry) {
                for (int j=held; j<tiles*tasks; ++j) require(live[slot(j)] == j);
            }
            for (int g=0; g<tasks; ++g) {
                const int j = wave.carry*tasks+g;
                require(live[slot(j)] == j);
                live[slot(j)] = j+tiles*tasks;
            }
        }
        for (int j : wave.forward) {
            require(j/tasks != wave.carry && live[slot(j)] == j+tiles*tasks);
            live[slot(j)] = -1;
        }
        for (int j : wave.inverse) {
            require(live[slot(j)] == -1);
            live[slot(j)] = j;
        }
    }
    require(next == tiles);
    for (int j : live) require(j == -1);
}

int sector_id(int task, int row, int s, bool external) {
    if (external || task >= held) {
        const int group = (task/tasks)*sectors+(task%2)*2+s;
        return group*group_size+row*fields+task%tasks/2;
    }
    return work_groups*group_size+((task%ring_size)*rows+row)*2+s;
}

Counters replay_retimed(const Schedule& schedule, int capacity, Order order) {
    Cache cache(capacity);
    auto pair = [&](int task, int row, bool external, bool write) {
        for (int s=0; s<2; ++s) cache.touch(sector_id(task,row,s,external),write);
    };
    for (const Epoch& e : schedule) {
        if (e.carry == 0) {
            for (int r=0; r<rows; ++r) {
                const int last = (r+rows-1)%rows;
                for (int j=held+1; j<tiles*tasks; j+=2)
                    cache.touch(sector_id(j,last,1,true),false);
                cache.touch(draw_base+((tiles-1)*rows+last)*2+1,false);
            }
        }
        auto stage = [&](int role, int row, bool write) {
            if (role == 0) {
                for (int j : e.inverse) pair(j,row,!write,write);
            } else if (role == 2) {
                for (int j : e.forward) pair(j,row,write,write);
            } else if (e.carry >= 0) {
                for (int g=0; g<tasks; ++g) pair(e.carry*tasks+g,row,false,write);
                if (!write) {
                    const int first = draw_base+(e.carry*rows+row)*2;
                    cache.touch(first,false);
                    cache.touch(first+1,false);
                }
            }
        };
        visit_epoch(order,3,stage);
    }
    return cache.drained();
}

void report(const char* name, int kib, Order order, int half, Counters counts, int halo_tiles) {
    assert(counts.requests == 6*image+4*mib+halo_tiles*rows*(fields+1));
    const int total = counts.fills+counts.drains+2*image;
    std::printf("%s %d %s %d %.6f %.6f %.6f %.6f %.6f\n",
                name,kib,order_name[int(order)],512*half,
                double(counts.requests+2*image)/mib,double(counts.fills)/mib,
                double(counts.drains)/mib,double(total)/mib,
                100.0*(1.0-double(total)/total_base));
}

void check_cache() {
    Cache small(2);
    small.touch(0,true);
    small.touch(1,false);
    small.touch(0,false);
    small.touch(2,true);
    small.touch(1,false);
    small.touch(1,true);
    small.touch(0,true);
    const auto final = small.drained();
    assert(final.requests == 7 && final.fills == 2 && final.drains == 4);
}
} // namespace

int main(int argc, char** argv) {
    check_cache();
    bool rejected = false;
    try {
        check_lifetime({Plan::tail8},true);
    } catch (const std::logic_error&) {
        rejected = true;
    }
    assert(rejected);
    std::puts("layout scratch_KiB order L2_KiB issued_MiB fills_MiB drains_MiB total_MiB saved_pct");
    std::vector<Order> orders{Order::phase,Order::striped};
    bool sets = false;
    for (int i=1; i<argc; ++i) {
        const std::string_view option(argv[i]);
        if (option == "--sets") sets = true;
        else if (option == "--pilot") orders = {Order::pilot};
        else if (option == "--striped") orders = {Order::striped};
        else throw std::invalid_argument("expected --sets, --pilot or --striped");
    }
    if (sets) {
        const Layout layout{Plan::records};
        check_lifetime(layout);
        const char* labels[] = {"fully","physical","low","fold","mix"};
        for (Order order : orders) {
            for (int half : {8,6}) {
                const auto first = Boundary{layout,Cache(half*mib/2)}.run(order);
                for (auto index : {Index::physical,Index::low,Index::fold,Index::mix}) {
                    const auto out = Boundary{layout,Cache(half*mib/2,index)}.run(order);
                    if (index == Index::physical)
                        assert(first.fills == out.fills && first.drains == out.drains);
                    report(labels[int(index)],layout.slots()*group_size/32,order,half,out,1);
                }
            }
        }
        return 0;
    }
    for (auto plan : {Plan::separate,Plan::tail16,Plan::tail8,Plan::records}) {
        Layout layout{plan};
        check_lifetime(layout);
        for (Order order : orders) {
            for (int half : {8,7,6}) {
                const auto counts = Boundary{layout,Cache(half*mib/2)}.run(order);
                const int halo_tiles = plan == Plan::records ? 1 : tiles;
                report(names[int(plan)],layout.slots()*group_size/32,order,half,counts,halo_tiles);
            }
        }
    }
    const auto waves = retimed();
    verify_retimed(waves,ring_size);
    rejected = false;
    try {
        verify_retimed(waves,ring_size-1);
    } catch (const std::logic_error&) {
        rejected = true;
    }
    assert(rejected);
    for (Order order : orders)
        for (int half : {8,7,6})
            report("retimed",ring_size*32,order,half,replay_retimed(waves,half*mib/2,order),1);
}
