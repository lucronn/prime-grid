// Direct r=8 FIFO replay. Appended to the original sector simulator.
Schedule eight_run() {
    Schedule plan{};
    int inverted = 0, carried = 0, forwarded = 0;
    auto issue = [&](int i, int f, bool next) {
        auto& epoch = plan.emplace_back();
        if (plan.size() == 1) {
            for (int j=held; j<held+tasks; ++j) epoch.inverse.push_back(j);
        }
        while (i-- && inverted < held) epoch.inverse.push_back(inverted++);
        while (f-- && forwarded < carried*tasks) epoch.forward.push_back(forwarded++);
        if (next) epoch.carry = carried++;
    };
    issue(2,0,false);
    for (int run=0; run<16; ++run) {
        issue(20,20,false);
        issue(34,2,true);
        for (int t=0; t<3; ++t) issue(18,22,true);
        for (int t=0; t<3; ++t) issue(22,18,true);
        issue(2,34,true);
    }
    issue(0,22,false);
    require(inverted == held && carried == tiles && forwarded == tiles*tasks);
    require(plan.size() == 146);
    verify_retimed(plan,held);
    auto broken = plan;
    std::swap(broken[1].inverse.front(),broken[2].inverse.front());
    try {
        verify_retimed(broken,held);
    } catch (const std::logic_error&) {
        return plan;
    }
    throw std::logic_error("late first inverse accepted");
}

void verify_map() {
    std::vector<bool> seen(image+4*mib);
    auto mark = [&](int tag) {
        const int offset = physical(tag);
        require(!seen.at(offset));
        seen[offset] = true;
    };
    for (int j=0; j<tasks*tiles; ++j)
        for (int r=0; r<rows; ++r)
            for (int s=0; s<2; ++s) mark(sector_id(j,r,s,true));
    for (int i=0; i<4*mib; ++i) mark(draw_base+i);
    for (bool hit : seen) require(hit);
}

int main() {
    check_cache();
    const auto plan = eight_run();
    for (int variant : {0,1,2}) {
        placement = variant;
        if (variant) verify_map();
        for (Index index : {Index::physical,Index::low,Index::fold,Index::mix}) {
            for (int size : {8,7,6}) {
                for (Order order : {Order::phase,Order::striped}) {
                    const int cap = size*mib/2;
                    const auto n = variant ? replay_retimed(plan,cap,order,index)
                                           : Boundary{Layout{Plan::records},Cache(cap,index)}.run(order);
                    require(n.requests == 6*image+4*mib+rows*(fields+1));
                    std::printf("%d %d %d %d %d %d\n",variant,int(index),size,int(order),
                                n.fills,n.drains);
                }
            }
        }
    }
}
