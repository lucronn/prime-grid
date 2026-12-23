// The bound gives the first k with 2pk+1 >= 2^bits, for bits >= 1.
W boundary(U p, U bits) {
    return ((Big(1)<<bits)-2)/(2*p)+1;
}

void control(U p, W k) {
    Scan scan(p,1,8192);
    scan.mode = 0;
    std::vector<Block> blocks;
    for (U i:{0,31,32,255,256,4175,8191})
        blocks.push_back({k-wheel*i,(W(1)<<32)|(i+1)});
    auto found=scan.execute(blocks,true,"known").found;
    require(found==std::vector<W>(7,k),"missing historical factor");
}

// Same sieve and same k range for every power variant. The first pass
// validates samples and warms the kernels. Reverse order on the last pass.
U calibrate(U p, bool low) {
    W start=boundary(p,low ? 63 : 66);
    auto jobs=schedule(p,start,start+1999999999ULL,false);
    U selected=0;
    double best=1e10;
    for (U limit:{4096,16384,32768}) {
        Scan scan(p,1,limit);
        std::vector<U> modes={0,p==500000009 ? 2u : 3u};
        if (low) {
            modes.push_back(1);
            modes.push_back(p==500000009 ? 4 : 5);
        }
        double times[6]={};
        W powers=0;
        std::vector<W> hits;
        for (int pass=0; pass<3; ++pass) {
            if (pass==2) std::reverse(modes.begin(),modes.end());
            for (U mode:modes) {
                scan.mode=mode;
                if (!pass) scan.sample(jobs);
                auto result=scan.execute(jobs,false,"bench");
                if (!powers) {
                    powers=result.powers;
                    hits=result.found;
                    for (W k:hits) audit_power(p,{k,1,0});
                }
                require(result.powers==powers && result.found==hits,"variant disagreement");
                if (pass) times[mode]+=result.time;
            }
        }
        for (U mode:modes) {
            std::cout<<"rate p="<<p<<" low="<<low<<" limit="<<limit<<" mode="<<mode
                     <<" seconds="<<times[mode]<<std::endl;
            if (times[mode]<best && (!low || mode==1 || mode>=4)) {
                selected=limit*10+mode;
                best=times[mode];
            }
        }
    }
    return selected;
}

int main() try {
    std::cout.precision(10);
    for (auto [p,k]:witnesses) control(p,k);
    U i=0;
    for (U p:{500000009,339589931}) {
        U small=calibrate(p,true);
        U large=calibrate(p,false);
        U top=p==500000009 ? 67 : 68;
        std::vector<W> found;
        for (U bits=64; bits<=top; ++bits) {
            U choice=bits==64 ? small : large;
            Scan scan(p,1,choice/10);
            scan.mode=choice%10;
            W start=bits==64 ? 1 : boundary(p,bits-1);
            W stop=boundary(p,bits);
            auto begin=Clock::now();
            // Limit the size of the host block list. Scan each chunk in
            // batches on the GPU and send eight complete blocks for audit.
            for (W pos=start;pos<stop;) {
                W end=std::min<W>(pos+20000000000ULL,stop);
                auto jobs=schedule(p,pos,end-1,false);
                scan.sample(jobs);
                std::cout<<"range first="<<pos<<" stop="<<end<<std::endl;
                auto result=scan.execute(jobs,false,"band");
                for (W k:result.found) {
                    require(k>=pos && k<end,"out-of-range factor");
                    audit_power(p,{k,1,0});
                    found.push_back(k);
                }
                pos=end;
            }
            std::cout<<"done "<<i++<<" p="<<p<<" bits="<<bits
                     <<" seconds="<<elapsed(begin)<<std::endl;
        }
        std::vector<W> prior = p==500000009 ? std::vector<W>{12391,102660,119979}
                                            : std::vector<W>{1,440283496};
        for (W k:prior)
            require(std::count(found.begin(),found.end(),k)==1,"published factor missing");
    }
    return 0;
} catch (const std::exception& ex) {
    std::cerr<<ex.what()<<std::endl;
    return 1;
}
