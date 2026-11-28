#pragma once
#include "ReadStore.h"
#include "native_stage1/HybridObservers.h"
#include <map>
#include <set>
#include <unordered_map>
#include <functional>
#include "Budget.h"

namespace hybrid {
struct Policy {
    uint64_t seed=20261024,sr_seed=2026102400;
    unsigned ont_budget=4000,sr_budget=100000,copies=2,cap=4,anchor=10000,max_peers=3,min_depth=4,max_components=4;
    double low_fraction=.15;
    std::string tag="denovo";
    std::string text()const;
    static Policy load(const fs::path& file);
};
struct AutoOptions {
    bool enabled=false;
    std::string strategy="ont";
    std::string read_type="ont";
    std::string read_preset() const {return read_type=="hifi"?"map-hifi":"map-ont";}
    fs::path policy,profile,profile_manifest,templates,template_manifest;
    fs::path sr_index_cache,sr_index_manifest;
    std::string raw_hash,native_args_hash,sr1_hash,sr2_hash;
    std::string minimap="minimap2";
    std::string minia="minia";
    unsigned minia_memory_mb=5000;
    BudgetConfig budget;
    std::string ont_mode="copy";
    fs::path extend_config;
    std::string extend_sequence;
    unsigned extend_overlap=0;
    double extend_coverage=-1;
    double max_new_bp_ratio=.20,max_total_bp_ratio=.20;
    unsigned copies_override=0,cap_override=0;
};
struct Interval {int64_t lo=0,hi=0;};
struct Origin {std::string helper,parent,kind,hash;uint64_t start=0,end=0;char strand='+';};
struct Feature {std::string name;uint64_t length=0;double mean=0,high=0;};
struct Candidate {
    unsigned raw=0;double score=0,low=1;unsigned left=0,right=0,dose=0;bool bridge=false,boundary=false,repeat=false;char side='B';
    std::string tie;
};
struct Placement {std::string name;int64_t pos=0,span=0;char strand='+';};
struct Node {std::string name,sequence;int64_t length=0;std::vector<Placement> reads;};
struct Edge {unsigned from=0,to=0;char from_end='R',to_end='L';};
struct Graph {std::vector<Node> nodes;std::vector<Edge> edges;};
struct Support {unsigned left=0,right=0;double low=1;uint64_t qlen=0;std::vector<std::pair<std::string,char>> targets[2];std::vector<std::pair<Interval,double>> weak;};
struct Hit {std::string q,t;int64_t ql=0,qs=0,qe=0,tl=0,ts=0,te=0;char strand='+';int64_t matches=0,block=0,mapq=0;};
struct Anchor {std::string name,unitig,component,sequence;char end='L';};

class TextLines {
    gzFile file_=nullptr;std::string pending_;size_t pos_=0;
public:
    explicit TextLines(const fs::path& path);~TextLines();bool next(std::string& line);
};
std::vector<std::vector<std::string>> table_rows(const fs::path& path);
void write_table(const fs::path& path,const std::string& header,const std::vector<std::string>& rows);
std::vector<Origin> origins(const fs::path& path);
std::vector<Feature> features(const fs::path& path);
std::vector<Interval> merge_intervals(std::vector<Interval> values);
std::vector<Interval> subtract_intervals(Interval interval,std::vector<Interval> used);
std::string reverse_complement(std::string value);
std::vector<std::pair<std::string,std::string>> fasta(const fs::path& path);
Hit parse_hit(const std::string& line);
std::pair<char,char> geometry(const Hit& hit);
Support query_support(const std::vector<Hit>& hits,const std::unordered_map<std::string,std::string>& aliases,const std::set<std::string>& sr,unsigned cutoff);
Graph read_graph(const fs::path& noseq,const fs::path& sequence={});

class Detector {
public:
    Policy policy;std::vector<Feature> profile;std::vector<Origin> registry;
    std::unordered_map<std::string,unsigned> raw;
    std::map<std::string,Support> supports;
    std::vector<Candidate> candidates;std::vector<Anchor> anchors;
    double median=0;
    BudgetConfig budget;
    Detector(Policy p,std::vector<Feature> f,std::vector<Origin> r);
    void graph(const Graph& graph);
    void write(const fs::path& output)const;
};

void install_stage2(const fs::path& context);
void stage2_profile(const void* table,const int64_t*,size_t,const All_reads* reads);
void stage2_overlaps(const All_reads* reads);
void stage2_putg(const ma_ug_t* graph,const ma_sub_t* cut,const All_reads* reads);
int stage2_audit_main(int argc,char** argv);
std::vector<fs::path> stage2_prepare(const AutoOptions& options,const fs::path& root,const fs::path& raw,const fs::path& sr1,const fs::path& sr2,unsigned threads);
std::vector<std::string> stage2_generate(const AutoOptions& options,const fs::path& root,const fs::path& previous,const fs::path& next,RawReadStore& raw,unsigned round,unsigned threads,const std::string& strategy);
void stage2_context(const AutoOptions& options,const fs::path& root,const fs::path& rd,const fs::path& observations);
void stage2_watch_child(std::function<void(int)> watcher);
}
