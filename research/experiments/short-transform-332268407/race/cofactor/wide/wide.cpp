#include "shared.h"

int main(int argc,char** argv) try {
    require(argc==5,"usage: wide kernel first last mode");
    const W first=std::stoull(argv[2]), last=std::stoull(argv[3]);
    const std::string mode=argv[4];
    require(first>=((Big(1)<<70)-2)/(2*target)+1 && first<=last &&
            last-first<148000000000ULL && Big(2*target)*last+1<(Big(1)<<72),
            "invalid interval");
    require(mode=="time" || mode=="band" || mode=="control","invalid mode");
    Gpu gpu(argv[1]);
    if (mode!="time") {
        control(gpu,335073749,1,1803042740599ULL);
        control(gpu,335075617,33,84666551191ULL);
        control(gpu,335092301,43,52466860801ULL);
        control(gpu,335067157,8,607782859141ULL);
        control(gpu,335078581,60,68604371317ULL);
        control(gpu,335065849,57,236002630867ULL);
        control(gpu,335099041,83,1293750685273ULL);
        control(gpu,335098609,105,1856994966283ULL);
        exceptions(gpu,first,last);
    }
    std::cout<<"interval first="<<first<<" last="<<last<<std::endl;
    auto jobs=schedule(target,first,last,true);
    Run run(gpu,target,true,last/(b2+1));
    audit(run,jobs);
    const int repetitions=mode=="time" ? 3 : 1;
    for (int i=0;i<repetitions;++i)
        run.execute(jobs,false,"paired");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
