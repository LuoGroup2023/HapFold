#include "HybridObservers.h"
#include <sstream>
namespace hybrid {
static fs::path directory;
static ObserverHooks hooks;
void install_observer(const fs::path& path){directory=path;fs::create_directories(path);}
void register_hooks(const ObserverHooks& value){hooks=value;}
void observe_count(const void* table,const int64_t* hist,size_t size,const All_reads* reads) {
    if(hooks.count)hooks.count(table,hist,size,reads);
    if(directory.empty())return;
    std::ostringstream out;out<<"{\"schema\":1,\"stage\":\"count_before_shrink\",\"histogram\":[";
    for(size_t i=0;i<size;++i)out<<(i?",":"")<<hist[i];
    out<<"],\"read_lengths\":"<<(reads?reads->total_reads:0)<<"}\n";
    atomic_write(directory/"count.json",out.str());
}
void observe_loaded(const All_reads* reads) {
    if(hooks.loaded)hooks.loaded(reads);
    if(directory.empty())return;
    bool full=fs::exists(directory/"FULL_READ_AUDIT");
    Hash hash;std::ostringstream out;out<<"id\tname\tlength\tsequence_sha256\tquality_bins_sha256\n";
    UC_Read read;init_UC_Read(&read);
    for(uint64_t i=0;i<reads->total_reads;++i) {
        std::string name(Get_NAME(*reads,i),Get_NAME_LENGTH(*reads,i));
        std::string seq_hash="not_collected",qual_hash="not_collected";
        if(full) {
            recover_UC_Read(&read,reads,i);seq_hash=digest(std::string(read.seq,read.length));
            if(reads->rsc&&reads->rsc[i]) {
                asg8_v decoded{0,0,nullptr};
                retrive_bqual(&decoded,nullptr,i,0,read.length,0,sc_bn);
                qual_hash=digest(std::string(reinterpret_cast<const char*>(decoded.a),decoded.n));
                free(decoded.a);
            }
        }
        std::string line=std::to_string(i)+"\t"+name+"\t"+std::to_string(reads->read_length[i])+"\t"+seq_hash+"\t"+qual_hash+"\n";
        hash.add(line);out<<line;
    }
    destory_UC_Read(&read);atomic_write(directory/"loaded_reads.tsv",out.str());
    atomic_write(directory/"loaded.json","{\"reads\":"+std::to_string(reads->total_reads)+",\"ordered_digest\":"+quote(hash.finish())+",\"native_quality_bins_present\":"+(reads->rsc?"true":"false")+"}\n");
}
void observe_overlaps(const All_reads* reads) {
    if(hooks.overlaps)hooks.overlaps(reads);
    if(directory.empty())return;
    uint64_t forward=0,reverse=0;
    for(uint64_t i=0;i<reads->total_reads;++i){if(reads->paf)forward+=reads->paf[i].length;if(reads->reverse_paf)reverse+=reads->reverse_paf[i].length;}
    atomic_write(directory/"preclean.json","{\"stage\":\"final_overlaps_before_graph_cleaning\",\"reads\":"+std::to_string(reads->total_reads)+",\"source_records\":"+std::to_string(forward)+",\"reverse_records\":"+std::to_string(reverse)+"}\n");
}
void observe_putg(const ma_ug_t* ug,const ma_sub_t* cut,const All_reads* reads) {
    if(hooks.putg)hooks.putg(ug,cut,reads);
    if(directory.empty())return;
    uint64_t placements=0,arcs=0,ends=0;
    for(uint64_t i=0;i<ug->u.n;++i){placements+=ug->u.a[i].n;
        if(ug->g->seq[i].del)continue;
        for(uint32_t v=i*2;v<i*2+2;++v){uint32_t count=0;const asg_arc_t* a=asg_arc_a(ug->g,v);
            for(uint32_t j=0;j<asg_arc_n(ug->g,v);++j)if(!a[j].del)++count;
            arcs+=count;if(!count)++ends;}}
    atomic_write(directory/"putg.json","{\"stage\":\"processed_unitigs_before_output\",\"unitigs\":"+std::to_string(ug->u.n)+",\"read_placements\":"+std::to_string(placements)+",\"arcs\":"+std::to_string(arcs)+",\"open_ends\":"+std::to_string(ends)+"}\n");
}
}
