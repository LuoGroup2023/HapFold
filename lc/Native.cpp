#include "Stage3.h"
#include "Extend.h"
#include "NativeTrace.h"
#include "RawCapture.h"
#include "kthread.h"
#include <memory>
#include <algorithm>
#include <sstream>
namespace hybrid {
int native_count_lookup(const void*,const uint64_t*);
int native_count_k(const void*);
namespace {
struct State {
    std::map<std::string,std::string>context;std::unique_ptr<RawReadStore>raw;std::unique_ptr<Detector>detector;
    fs::path output,profile;bool need_profile=false,extend=false,capturing=false;
    std::vector<bool> biological;
    std::vector<EditChain> edits;
    std::unique_ptr<ExtendSnapshot> snapshot;
};
static std::unique_ptr<State>state;
std::string native_name(const All_reads*r,uint64_t id){return std::string(Get_NAME(*r,id),Get_NAME_LENGTH(*r,id));}
}
void capture_raw_record(const char* name,size_t name_len,const char* comment,size_t comment_len,int separator,const char* seq,size_t length,const char* quality,size_t quality_len){
    if(!state||!state->capturing)return;
    Read r;r.name.assign(name,name_len);r.header=r.name;
    // kseq already strips CR from nonempty CRLF comments; normalize its one-byte
    // empty-comment case as well, matching the existing FastqReader contract.
    if(comment_len==1&&comment[0]=='\r')comment_len=0;
    if(separator!='\n'&&separator!='\r'&&separator>=0){r.header.push_back(char(separator));if(comment_len)r.header.append(comment,comment_len);}
    r.sequence.assign(seq,length);if(quality_len)r.quality.assign(quality,quality_len);state->raw->capture(r);
}
void capture_raw_finish(){if(!state||!state->capturing)return;state->raw->finish_capture();state->capturing=false;}
void capture_raw_error(int code){if(state&&state->capturing)require(false,"Malformed FASTQ in native capture, parser code "+std::to_string(code));}
void native_edit_trace(uint64_t id,const uint16_t* trace,uint64_t count,uint64_t old_length) {
    if(!state||!state->extend||id>=state->biological.size()||!state->biological[id])return;
    EditStep step;step.before=old_length;uint64_t before=0;
    for(uint64_t i=0;i<count;++i){unsigned op=trace[i]>>14;
        unsigned length=trace[i]&(op==0?0x3fff:(op==1?0x3ff:0xfff));
        if(!length){state->edits[id].valid=false;return;}
        step.operations.push_back({op,length,unsigned((trace[i]>>12)&3)});
        if(op!=2)before+=length;if(op!=3)step.after+=length;
    }
    if(before!=old_length)state->edits[id].valid=false;
    state->edits[id].steps.push_back(std::move(step));
}
void native_reverse_trace(uint64_t id,uint64_t length) {
    if(!state||!state->extend||id>=state->biological.size()||!state->biological[id])return;
    EditStep s;s.before=s.after=length;s.reverse=true;state->edits[id].steps.push_back(std::move(s));
}
void stage3_loaded(const All_reads*r) {
    if(!state||!state->extend)return;
    state->biological.resize(r->total_reads,false);state->edits.resize(r->total_reads);
    for(uint64_t i=0;i<r->total_reads;++i)state->biological[i]=state->raw->contains(native_name(r,i));
}
void install_stage2(const fs::path&path){
    if(!fs::exists(path))return;state.reset(new State);for(auto&r:table_rows(path))if(r.size()==2)state->context[r[0]]=r[1];auto&c=state->context;state->output=path.parent_path();state->profile=c.at("profile");state->need_profile=!fs::exists(state->profile);
    state->raw.reset(new RawReadStore(c.at("raw_store")));
    if(fs::exists(fs::path(c.at("raw_store"))/"DONE")){auto f=fields(read_text(fs::path(c.at("raw_store"))/"DONE"));require(f.size()==5&&f[1]==c.at("raw_sha256"),"Raw store context/input mismatch");state->raw->build_or_load({},f[1],true,false);}
    else {require(c.at("round")=="0","Helpers cannot initialize original raw data");state->raw->begin_capture(c.at("raw_sha256"));state->capturing=true;}
    state->extend=c.count("ont_mode")&&c.at("ont_mode")=="extend";
    ObserverHooks hooks;hooks.count=stage2_profile;hooks.loaded=stage3_loaded;hooks.overlaps=stage2_overlaps;hooks.putg=stage2_putg;register_hooks(hooks);
}
void stage2_profile(const void*table,const int64_t*,size_t,const All_reads*){
    if(!state||!state->need_profile)return;require(state->context.at("round")=="0","Raw-only profile must be generated on baseline only");
    int k=native_count_k(table),hpc=!(asm_opt.flag&HA_F_NO_HPC);require(k>0&&k<64,"Unsupported native count k");uint64_t mask=(1ULL<<k)-1;std::vector<std::string>rows;
    for(auto&e:state->raw->entries()){auto read=state->raw->fetch(e.name);uint64_t x[4]={0,0,0,0},valid=0,matched=0,total=0,high=0;int len=0,last=-1;
        for(unsigned char base:read.sequence){int c;switch(base){case'A':case'a':c=0;break;case'C':case'c':c=1;break;case'G':case'g':c=2;break;case'T':case't':c=3;break;default:c=4;}
            if(c>=4){len=0;last=-1;std::fill(x,x+4,0);continue;}if(hpc&&c==last)continue;last=c;
            x[0]=(x[0]<<1|(c&1))&mask;x[1]=(x[1]<<1|(c>>1))&mask;x[2]=x[2]>>1|uint64_t(1-(c&1))<<(k-1);x[3]=x[3]>>1|uint64_t(1-(c>>1))<<(k-1);
            if(++len<k)continue;int count=native_count_lookup(table,x);++valid;if(count>=3&&count<=80){++matched;total+=count;}if(count>80)++high;}
        std::ostringstream row;row<<std::setprecision(17)<<e.name<<'\t'<<read.sequence.size()<<'\t'<<(matched?double(total)/matched:0)<<'\t'<<double(high)/std::max<uint64_t>(1,valid);rows.push_back(row.str());}
    write_table(state->profile,"read\tlength\tnative_mean_3_80\tnative_high_fraction",rows);atomic_write(state->profile.parent_path()/"PROFILE_DONE",sha256(state->profile));state->need_profile=false;
    atomic_write(state->output/"profile.json","{\"raw_only\":true,\"k\":"+std::to_string(k)+",\"hpc\":"+std::to_string(hpc)+",\"source\":\"unshrunk_native_count_table\",\"reference_used\":false}\n");
}
void stage2_overlaps(const All_reads*r){
    if(!state)return;require(fs::exists(state->profile),"Missing raw-only profile");auto policy=Policy::load(state->context.at("policy"));policy.seed+=std::stoul(state->context.at("round"))+1;
    auto imported=features(state->profile);require(imported.size()==state->raw->entries().size(),"Raw profile/input count mismatch");for(size_t i=0;i<imported.size();++i)require(imported[i].name==state->raw->entries()[i].name&&imported[i].length==state->raw->entries()[i].length,"Raw profile/input order mismatch");
    atomic_write(state->output/"profile_used.sha256",sha256(state->profile));
    state->detector.reset(new Detector(policy,std::move(imported),origins(state->context.at("registry"))));auto&d=*state->detector;
    d.budget=BudgetConfig::load(state->context.at("budget"));d.budget.round=std::stoul(state->context.at("round"))+1;
    std::unordered_map<std::string,std::string>alias;std::set<std::string>sr;
    for(auto&o:d.registry){if(o.kind!="ONT_EXTEND")alias[o.helper]=o.parent;if(o.kind=="SR_sequence"||o.kind=="SR_HELPER"||o.kind=="ONT_EXTEND")sr.insert(o.helper);}
    std::vector<std::string>names(r->total_reads);for(uint64_t i=0;i<r->total_reads;++i)names[i]=native_name(r,i);
    struct Job{const All_reads*r;Detector*d;std::vector<std::string>*names;const std::unordered_map<std::string,std::string>*alias;const std::set<std::string>*sr;std::vector<Support>*out;};
    std::vector<Support>out(r->total_reads);Job job{r,&d,&names,&alias,&sr,&out};
    kt_for(asm_opt.thread_num,[](void*data,long i,int){auto&j=*static_cast<Job*>(data);if(!j.d->raw.count(j.names->at(i))||!j.r->paf[i].length)return;std::vector<Hit>hits;hits.reserve(j.r->paf[i].length);
        for(unsigned k=0;k<j.r->paf[i].length;++k){const ma_hit_t&h=j.r->paf[i].buffer[k];Hit x;x.q=j.names->at(Get_qn(h));x.t=j.names->at(Get_tn(h));if(!j.sr->count(x.t)){auto a=j.alias->find(x.t);require(j.d->raw.count(a==j.alias->end()?x.t:a->second),"Unknown overlap provenance");}x.ql=j.r->read_length[Get_qn(h)];x.tl=j.r->read_length[Get_tn(h)];x.qs=Get_qs(h);x.qe=Get_qe(h);x.ts=Get_ts(h);x.te=Get_te(h);x.strand=h.rev?'-':'+';hits.push_back(std::move(x));}
        j.out->at(i)=query_support(hits,*j.alias,*j.sr,j.d->policy.min_depth);},&job,r->total_reads);
    for(uint64_t i=0;i<r->total_reads;++i)if(d.raw.count(names[i])&&r->paf[i].length)d.supports.emplace(names[i],std::move(out[i]));
    if(state->extend) {
        std::map<std::string,uint64_t> usage;
        for(auto&row:table_rows(state->output/"extend_source_usage.tsv"))if(row[0]!="source") {
            require(row.size()==2,"Extend source usage schema");usage[row[0]]=integer(row[1],"source records");
        }
        state->snapshot.reset(new ExtendSnapshot(r,*state->raw,state->edits,
            ExtendConfig::load(state->context.at("extend_config")),d.profile,usage,policy.copies));
    }
}
void stage2_putg(const ma_ug_t*ug,const ma_sub_t*cut,const All_reads*r){
    if(!state)return;require(bool(state->detector),"No preclean snapshot");Graph g;std::map<unsigned,unsigned>ids;
    for(unsigned i=0;i<ug->u.n;++i){const auto&u=ug->u.a[i];if(!u.m)continue;Node n;char name[40];snprintf(name,sizeof name,"utg%.6u%c",i+1,u.circ?'c':'l');n.name=name;n.length=u.len;if(u.s&&state->context.at("strategy")=="joint")n.sequence=u.s;uint32_t pos=0;
        for(unsigned j=0;j<u.n;++j){uint64_t a=u.a[j];require(a!=uint64_t(-1),"Gap placeholders require explicit placement handling");unsigned id=a>>33;require(id<r->total_reads,"Unknown synthetic p_utg placement");n.reads.push_back({native_name(r,id),int64_t(int32_t(pos)),int64_t(cut[id].e)-cut[id].s,((a>>32)&1)?'-':'+'});pos+=uint32_t(a);}
        ids[i]=g.nodes.size();g.nodes.push_back(std::move(n));}
    for(auto&item:ids){unsigned i=item.first;const auto&u=ug->u.a[i];if(u.circ){g.edges.push_back({item.second,item.second,'R','L'});g.edges.push_back({item.second,item.second,'L','R'});continue;}
        for(unsigned v=i*2;v<i*2+2;++v){const asg_arc_t*a=asg_arc_a(ug->g,v);for(unsigned j=0;j<asg_arc_n(ug->g,v);++j)if(!a[j].del){require(ids.count(a[j].v>>1),"Arc targets an unprinted unitig");g.edges.push_back({item.second,ids.at(a[j].v>>1),(v&1)?'L':'R',(a[j].v&1)?'R':'L'});}}}
    state->detector->graph(g);state->detector->write(state->output/"detection");
    if(state->extend){require(bool(state->snapshot),"Missing immutable extend evidence");state->snapshot->write(cut,state->output/"detection",state->output/"extend");}
}
int stage2_audit_main(int argc,char**argv){
    require(argc==9,"--hybrid-stage2-audit POLICY PROFILE REGISTRY NOSEQ_GFA SEQ_GFA PAF OUTPUT");
    Policy p=Policy::load(argv[2]);Detector d(p,features(argv[3]),origins(argv[4]));
    std::unordered_map<std::string,std::string>alias;std::set<std::string>sr;
    for(auto&o:d.registry){if(o.kind!="ONT_EXTEND")alias[o.helper]=o.parent;if(o.kind=="SR_sequence"||o.kind=="SR_HELPER"||o.kind=="ONT_EXTEND")sr.insert(o.helper);}
    TextLines in(argv[7]);std::string line,last;std::vector<Hit>hits;auto flush=[&](){if(hits.empty())return;require(!d.supports.count(last),"PAF queries must be grouped");d.supports[last]=query_support(hits,alias,sr,p.min_depth);hits.clear();};
    while(in.next(line)){auto h=parse_hit(line);if(!d.raw.count(h.q))continue;if(h.q!=last){flush();last=h.q;}hits.push_back(std::move(h));}flush();d.graph(read_graph(argv[5],std::string(argv[6])=="-"?fs::path{}:fs::path(argv[6])));d.write(argv[8]);return 0;
}
}
