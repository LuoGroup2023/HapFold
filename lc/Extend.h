#pragma once
#include "V04Policy.h"
#include "Stage3.h"
#include <memory>

namespace hybrid {
struct EditOp {unsigned op=0,length=0,base=0;};
struct EditStep {
    uint64_t before=0,after=0;
    bool reverse=false;
    std::vector<EditOp> operations;
};
struct EditChain {
    std::vector<EditStep> steps;
    bool valid=true;
    bool reversed()const;
    bool project(uint64_t coordinate,uint64_t& raw,unsigned guard=0)const;
    bool boundary(uint64_t coordinate,uint64_t& raw_lo,uint64_t& raw_hi)const;
    std::string apply(std::string raw)const;
    std::string audit()const;
};
struct Alignment {
    bool valid=false;
    unsigned query_consumed=0,target_consumed=0,max_indel=0;
    double identity=0;
    std::string cigar;
    std::vector<uint32_t> operations;
};
Alignment precise_alignment(const std::string& query,const std::string& target,unsigned band,
                            bool query_end=false,bool right_gaps=false);
struct ExtendConfig {
    unsigned min_overlap=leanasm_v04::policy().read_min,min_extension=500,max_extension=50000,max_helper_length=200000;
    unsigned alignment_band=256,max_alignment_length=100000,max_indel=100,endpoint_guard=20;
    unsigned min_witnesses=2,max_neighbors=256;
    unsigned seam_window=2000,seam_min_bases=500,max_seam_candidates=3;
    unsigned min_BAC_witnesses=2,max_witness_offset_error=256,max_source_records=8;
    double min_identity=.95;
    double min_coverage=.70;
    unsigned max_boundary_uncertainty=256,max_internal_gap=1000;
    std::string sequence_source="raw";
    std::string text()const;
    static ExtendConfig load(const fs::path& file);
};
struct SeamCheck {
    bool valid=false;
    uint64_t query_cut=0,target_cut=0;
    unsigned exact_anchor=0,max_indel=0;
    double identity=0;
    std::string reason,cigar;
};
SeamCheck verified_seam(const std::string& query,const std::string& target,const ExtendConfig& config);
struct Segment {
    std::string source;uint64_t begin=0,end=0;char strand='+';
    std::string basis="raw";
};
using SourceReads=std::map<std::string,Read>;
using SegmentIndex=std::map<std::string,std::vector<Segment>>;
EditChain parse_edit_chain(const std::string& text);
SourceReads source_reads(const fs::path& path);
Read spell_helper(const std::vector<Segment>& segments,const RawReadStore& raw,const SourceReads& corrected={});
SegmentIndex segment_index(const fs::path& path);
std::vector<Segment> read_segments(const fs::path& path,const std::string& helper);
ExtendConfig configured_extend(const AutoOptions& options);
class ExtendSnapshot {
    struct Impl;std::unique_ptr<Impl> impl;
public:
    ExtendSnapshot(const All_reads* reads,RawReadStore& raw,const std::vector<EditChain>& edits,
                   const ExtendConfig& config,const std::vector<Feature>& features,
                   const std::map<std::string,uint64_t>& source_records={},unsigned copies=1);
    ~ExtendSnapshot();
    void write(const ma_sub_t* cut,const fs::path& detection,const fs::path& output);
};
int stage3_budget_main(int argc,char**argv);
int stage3_spell_main(int argc,char**argv);
}
