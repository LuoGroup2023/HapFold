#pragma once
#include "Stage3.h"
namespace hybrid {
struct Region {std::string source;int64_t start=0,end=0;};
std::vector<Origin> generate_sr(const fs::path&templates,const fs::path&selected,const fs::path&anchors,const fs::path&raw_paf,const fs::path&end_paf,const std::vector<Origin>&previous,uint64_t seed,const fs::path&output,uint64_t max_bases=UINT64_MAX);
int stage2_sr_main(int argc,char**argv);
int stage2_rng_main(int argc,char**argv);
}
