#include "native_stage1/HybridController.h"
#include "ReadStore.h"
#include "V04Policy.h"
#include "NativeOptions.h"
#ifdef HYBRID_NATIVE_STAGE2
#include "Stage3.h"
#include "Extend.h"
#endif
#include <algorithm>
#include <chrono>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <spawn.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <sched.h>
#include <fcntl.h>
#include <unistd.h>
#include <dlfcn.h>
#include "hifiasm_entry.h"
extern char** environ;
namespace leanasm { int scaffolding_main(int argc,char** argv); }

namespace hybrid {
namespace {
struct Config {
#ifdef HYBRID_NATIVE_STAGE2
    AutoOptions auto_options;
#endif
    fs::path raw,sr1,sr2,hic1,hic2,plan,output,raw_cache,input_certificate,sr_pair_certificate;
    std::string ultralong;
    fs::path scaffold_from, scaffold_output;
    std::vector<std::string> scaffold_options;
    bool integrated = false, scaffold = false;
    std::string strategy="ont",raw_mode="native",read_type="ont";
    std::string audit="compact";
    unsigned rounds=3,threads=1,haplotypes=2;
    uint64_t memory_gb=16;
    double max_helper_ratio=.20;
    bool resume=false,prepare_only=false,public_hybrid=false;
    bool ratio_supplied=false,budget_supplied=false;
    bool helper_protection=true,scaf=false,telo=false,debug_primary_before_hic=false;
    std::string telo_motif="CCCTAA";
    std::vector<std::string> native;
};
struct Spec {unsigned round;std::string kind,path,provenance;};
struct Stats {uint64_t reads=0,bases=0;std::string records;};
struct File {std::string path,kind,hash;Stats stats;};
struct Stamp {uint64_t device,inode,size;int64_t sec,nsec,csec,cnsec;};
Stamp stamp(const fs::path& p) {struct stat s;require(stat(p.c_str(),&s)==0,"Cannot stat input");return {uint64_t(s.st_dev),uint64_t(s.st_ino),uint64_t(s.st_size),s.st_mtim.tv_sec,s.st_mtim.tv_nsec,s.st_ctim.tv_sec,s.st_ctim.tv_nsec};}
bool operator==(const Stamp& a,const Stamp& b){return a.device==b.device&&a.inode==b.inode&&a.size==b.size&&a.sec==b.sec&&a.nsec==b.nsec&&a.csec==b.csec&&a.cnsec==b.cnsec;}
double now(){return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();}
std::string round_name(unsigned n){std::ostringstream s;s<<"round_"<<std::setw(2)<<std::setfill('0')<<n;return s.str();}
std::string assembler_digest() {
    Dl_info library{};
    require(dladdr(reinterpret_cast<void*>(hifiasm_main),&library)&&library.dli_fname,
            "Cannot identify embedded assembler");
    return sha256(library.dli_fname);
}
static volatile sig_atomic_t child_pid=0,interrupted=0;
void signal_handler(int signal){interrupted=signal;if(child_pid>0)kill(-child_pid,SIGTERM);}
struct Lock {int fd=-1;explicit Lock(const fs::path& p){fd=open(p.c_str(),O_CREAT|O_RDWR|O_CLOEXEC,0600);require(fd>=0&&flock(fd,LOCK_EX|LOCK_NB)==0,"Another controller owns this output");}~Lock(){if(fd>=0)close(fd);}};

Config parse(int argc,char** argv) {
    Config c;
    c.integrated=argc>1&&std::string(argv[1])=="--lc";
    c.public_hybrid=c.integrated||(argc>1&&std::string(argv[1])=="hybrid");
    if(c.public_hybrid) {
        c.strategy="joint";
        c.read_type="hifi";
        c.memory_gb=0; // Inherit the process limit unless explicitly configured.
#ifdef HYBRID_NATIVE_STAGE2
        c.auto_options.minimap="minimap2";
        c.auto_options.minia="minia";
#endif
    }
    bool explicit_ont=false;
    bool explicit_strategy=false;
    bool positional_only=false;
    auto native_option=[&](const NativeOption& opt) {
        const auto& name=opt.name;
        const auto& arg=opt.value;
        if(opt.takes_value)require(!arg.empty(),"Missing value for "+name);
        if(name=="--ont")explicit_ont=true;
        else if(name=="--dual-scaf")c.scaf=true;
        else if(name=="--telo-m"){c.telo_motif=arg;c.telo=true;}
        else if(name=="--ul")c.ultralong=arg;
        else if(name=="--h1"||name=="--h2") {
            auto& path=name=="--h1"?c.hic1:c.hic2;
            require(path.empty()&&arg.front()!='-',"Provide one input list for "+name);
            path=arg;
        } else if(name=="--n-hap") {
            const int ploidy=parse_native_haplotypes(arg.c_str());
            require(ploidy>0,"--n-hap requires a positive integer");
            c.haplotypes=unsigned(ploidy);
            c.native.insert(c.native.end(),{name,arg});
        } else if(name=="-t") {
            auto n=integer(arg,name);require(n>0&&n<=4096,"Invalid thread budget");c.threads=unsigned(n);
        } else if(name=="-o")c.output=arg;
        else {
            // These inputs/output modes select a different native entry or
            // mapper and do not have the processed-unitig contract LC needs.
            static const std::set<std::string> incompatible={
                "-h","-v","--version","-1","-2","-3","-4","-5","--primary",
                "--bin-only","--dbg-ovec","--hybrid-hic-mapping",
                "--hybrid-min-unique-anchors","--hybrid-unique-weight","--hybrid-unique-bonus-cap"
            };
            require(!incompatible.count(name),name+" is not available with --lc; see hapfold hifiasm -h");
            c.native.push_back(name);
            if(opt.takes_value)c.native.push_back(arg);
        }
    };
    for(int i=c.public_hybrid?2:1;i<argc;++i) {
        std::string a=argv[i];
        if(a=="--"&&!positional_only){positional_only=true;continue;}
        if(positional_only){require(c.raw.empty(),"Specify exactly one long-read FASTQ");c.raw=a;continue;}
        static const std::map<std::string,std::string> aliases={
            {"--strategy","--hybrid-strategy"},{"--rounds","--hybrid-rounds"},{"--budget","--hybrid-budget"},
            {"--ont-mode","--hybrid-ont-mode"},{"--ont-select-ratio","--hybrid-ont-select-ratio"},
            {"--sr-candidate-ratio","--hybrid-sr-candidate-ratio"},{"--memory-gb","--hybrid-memory-gb"},
            {"--resume","--hybrid-resume"},{"--extend-sequence","--hybrid-extend-sequence"},
            {"--extend-min-overlap","--hybrid-extend-min-overlap"},{"--extend-min-coverage","--hybrid-extend-min-coverage"},
            {"--minimap2","--hybrid-minimap2"},{"--minia","--hybrid-minia"},
            {"--read-type","--hybrid-read-type"},{"-sr1","--sr1"},{"-sr2","--sr2"}};
        auto alias=aliases.find(a);if(alias!=aliases.end())a=alias->second;
        auto value=[&](){require(i+1<argc,"Missing value for "+a);return std::string(argv[++i]);};
        if(c.integrated&&a=="--scaffolding"){c.scaffold=true;continue;}
        if(c.integrated&&a=="--from"){c.scaffold_from=value();continue;}
        if(c.integrated&&(a=="--ncrf"||a=="--mcl-inflation"||a=="--endpoint-window"||
                a=="--confidence"||a=="--max-contigs"||a=="--unitig-map")) {
            auto v=value();c.scaffold_options.insert(c.scaffold_options.end(),{a,v});continue;
        }
        if(c.integrated&&a=="--no-telomeres"){c.scaffold_options.push_back(a);continue;}
        if(a=="--hybrid"||a=="--hybid")continue;
        if(a=="--scaf"){c.scaf=true;continue;}
        if(a=="--telo"){c.telo=true;continue;}
        if(a=="--telo-motif"){c.telo_motif=value();c.telo=true;continue;}
        if(a=="--debug-primary-before-hic"){c.debug_primary_before_hic=true;continue;}
        if(a=="--helper-chimera-protection"||a=="--hybrid-helper-chimera-protection") {
            auto v=value();require(v=="on"||v=="off","Helper chimera protection must be on or off");c.helper_protection=v=="on";continue;
        }
        if(a=="--no-helper-chimera-protection"){c.helper_protection=false;continue;}
        if(a=="--lr"){require(c.raw.empty(),"Specify exactly one long-read FASTQ");c.raw=value();}
        else if(a=="--hybrid-input-certificate")c.input_certificate=value();
        else if(a=="--hybrid-validated-sr-pair")c.sr_pair_certificate=value();
        else if(a=="--hybrid-raw-store-cache")c.raw_cache=value();
        else if(a=="--hybrid-raw-store-mode")c.raw_mode=value();
        else if(a=="--sr1")c.sr1=value();
        else if(a=="--sr2")c.sr2=value();
        else if(a=="--hybrid-strategy"){c.strategy=value();explicit_strategy=true;}
        else if(a=="--hybrid-read-type"){
            require(!c.public_hybrid,"Use --ont to select ONT in leanasm hybrid; HiFi is the default");
            c.read_type=value();
        }
        else if(a=="--hybrid-audit"){c.audit=value();require(c.audit=="full"||c.audit=="compact","Audit must be full or compact");}
        else if(a=="--hybrid-plan")c.plan=value();
#ifdef HYBRID_NATIVE_STAGE2
        else if(a=="--hybrid-replay-policy"){c.auto_options.enabled=true;c.auto_options.policy=value();}
        else if(a=="--hybrid-budget"){c.budget_supplied=true;c.auto_options.enabled=true;c.auto_options.budget.mode=value();}
        else if(a=="--hybrid-ont-select-ratio"){c.ratio_supplied=true;c.auto_options.enabled=true;c.auto_options.budget.ont=fractions(value());}
        else if(a=="--hybrid-sr-candidate-ratio"){c.ratio_supplied=true;c.auto_options.enabled=true;c.auto_options.budget.sr=fractions(value());}
        else if(a=="--hybrid-replay-manifest"){c.auto_options.enabled=true;c.auto_options.budget.manifest=value();}
        else if(a=="--hybrid-ont-mode"){c.auto_options.enabled=true;c.auto_options.ont_mode=value();}
        else if(a=="--hybrid-extend-config")c.auto_options.extend_config=value();
        else if(a=="--hybrid-extend-sequence")c.auto_options.extend_sequence=value();
        else if(a=="--hybrid-extend-min-overlap"){auto n=integer(value(),a);require(n>=100&&n<=500000,"Invalid extend minimum overlap");c.auto_options.extend_overlap=n;}
        else if(a=="--hybrid-extend-min-coverage"){auto v=value();size_t n=0;double x=std::stod(v,&n);require(n==v.size()&&std::isfinite(x)&&x>=0&&x<=1,"Invalid extend coverage");c.auto_options.extend_coverage=x;}
        else if(a=="--hybrid-copies-per-parent"){auto n=integer(value(),a);require(n>0&&n<=1000000,"Invalid helper dosage");c.auto_options.copies_override=n;}
        else if(a=="--hybrid-max-copies-per-parent"){auto n=integer(value(),a);require(n>0&&n<=1000000,"Invalid parent dosage cap");c.auto_options.cap_override=n;}
        else if(a=="--hybrid-max-new-helper-bp-ratio"){auto v=value();size_t n=0;auto x=std::stod(v,&n);require(n==v.size()&&std::isfinite(x)&&x>=0,"Invalid new bp safety ratio");c.auto_options.max_new_bp_ratio=x;}
        else if(a=="--hybrid-max-total-helper-bp-ratio"){auto v=value();size_t n=0;c.max_helper_ratio=std::stod(v,&n);require(n==v.size()&&std::isfinite(c.max_helper_ratio)&&c.max_helper_ratio>=0,"Invalid total bp safety ratio");}
        else if(a=="--hybrid-raw-profile")c.auto_options.profile=value();
        else if(a=="--hybrid-raw-profile-manifest")c.auto_options.profile_manifest=value();
        else if(a=="--hybrid-sr-templates")c.auto_options.templates=value();
        else if(a=="--hybrid-sr-template-manifest")c.auto_options.template_manifest=value();
        else if(a=="--hybrid-sr-index-cache")c.auto_options.sr_index_cache=value();
        else if(a=="--hybrid-sr-index-manifest")c.auto_options.sr_index_manifest=value();
        else if(a=="--hybrid-minimap2")c.auto_options.minimap=value();
        else if(a=="--hybrid-minia")c.auto_options.minia=value();
        else if(a=="--hybrid-minia-memory-mb"){auto n=integer(value(),a);require(n>0&&n<=1048576,"Invalid Minia memory");c.auto_options.minia_memory_mb=n;}
#endif
        else if(a=="--hybrid-rounds") {auto n=integer(value(),a);require(n<=999,"Invalid round count");c.rounds=unsigned(n);}
        else if(a=="--hybrid-memory-gb") {c.memory_gb=integer(value(),a);require(c.memory_gb>0&&c.memory_gb<=65536,"Invalid memory budget");}
        else if(a=="--hybrid-max-helper-bp-ratio") {auto s=value();size_t used=0;c.max_helper_ratio=std::stod(s,&used);require(used==s.size()&&std::isfinite(c.max_helper_ratio)&&c.max_helper_ratio>=0,"Invalid helper bp ratio");}
        else if(a=="--hybrid-resume")c.resume=true;
        else if(a=="--hybrid-prepare-only")c.prepare_only=true;
        else if(a=="--native-arg") {
            auto token=value();char* args[]={argv[0],token.data(),nullptr};
            std::vector<NativeOption> options;
            require(read_native_options(2,args,1,options)==2,"Invalid --native-arg: "+token);
            for(const auto& opt:options)native_option(opt);
        } else if(c.public_hybrid&&!a.empty()&&a.front()!='-') {
            require(c.raw.empty(),"Specify exactly one long-read FASTQ");c.raw=a;
        } else {
            std::vector<NativeOption> options;
            int end=read_native_options(argc,argv,i,options);
            require(end>i,"Unknown or incomplete option: "+a);
            for(const auto& opt:options)native_option(opt);
            i=end-1;
        }
    }
    if(c.integrated) {
        require(!c.output.empty(),"Specify -o PREFIX");
        require(c.scaffold||c.scaffold_options.empty(),"Scaffold options require --scaffolding");
        if(c.scaffold)c.scaffold_output=c.output.string()+".scaffolding";
        if(!c.scaffold_from.empty()) {
            require(c.scaffold&&c.raw.empty()&&c.sr1.empty()&&c.sr2.empty()&&c.hic1.empty()&&c.hic2.empty()&&
                    c.ultralong.empty()&&c.native.empty()&&!c.scaf,"--from takes an LC final directory and scaffold options");
            return c;
        }
        require(!c.hic1.empty()&&!c.hic2.empty(),"--lc requires both --h1 and --h2");
        require(c.sr1.empty()==c.sr2.empty(),"Supply both --sr1 and --sr2 for short reads");
        if(!explicit_strategy)c.strategy=c.sr1.empty()?"ont":"joint";
        require(c.plan.empty(),"--lc requires automatic helper generation");
        c.output=c.output.string()+".lc";
    }
    if(c.public_hybrid) {
        if(explicit_ont)c.read_type="ont";
        if(!c.integrated)
            require(c.strategy=="joint"&&c.plan.empty(),"leanasm hybrid requires joint mode with paired short reads");
        require(c.rounds>0,"leanasm hybrid needs at least one augmentation round");
        require(c.hic1.empty()==c.hic2.empty(),"Supply both --h1 and --h2 for Hi-C");
        require(c.haplotypes<=2||!c.hic1.empty(),"Multi-haplotype LC output requires paired Hi-C");
        require(!(c.scaf||c.scaffold)||c.haplotypes==2,"Scaffolding requires two haplotypes");
    }
    require(c.hic1.empty()==c.hic2.empty(),"Supply both --h1 and --h2 for Hi-C");
    require(!c.debug_primary_before_hic||(!c.hic1.empty()&&c.haplotypes==2),"--debug-primary-before-hic requires diploid Hi-C assembly");
    require(c.strategy=="ont"||c.strategy=="joint","Strategy must be ont or joint");
    require(c.read_type=="ont"||c.read_type=="hifi","Read type must be ont or hifi");
    require(!explicit_ont||c.read_type=="ont","--ont conflicts with HiFi read type");
    require(c.raw_mode=="native"||c.raw_mode=="legacy","Raw store mode must be native or legacy");
    require(!c.telo_motif.empty()&&c.telo_motif.size()<=32&&c.telo_motif.find_first_not_of("ACGTacgt")==std::string::npos,"Telomere motif must contain 1-32 A/C/G/T bases");
#ifdef HYBRID_NATIVE_STAGE2
    if(c.plan.empty()&&!c.budget_supplied&&c.auto_options.policy.empty()) {
        c.auto_options.enabled=true;c.auto_options.budget.mode="ratio";
    }
    require(!c.auto_options.enabled||c.plan.empty(),"Automatic replay and external fixture plans are mutually exclusive");
    c.auto_options.strategy=c.strategy;
    c.auto_options.read_type=c.read_type;
    auto&o=c.auto_options;o.max_total_bp_ratio=c.max_helper_ratio;o.budget.rounds=c.rounds;
    require(o.ont_mode=="copy"||o.ont_mode=="extend","ONT generator must be copy or extend");
    require(o.budget.mode=="legacy"||o.budget.mode=="ratio"||o.budget.mode=="frozen-replay","Budget must be legacy, ratio or frozen-replay");
    require(!c.ratio_supplied||o.budget.mode=="ratio","Selection ratios require --hybrid-budget ratio");
    require(o.budget.mode!="legacy"||!o.enabled||!o.policy.empty(),"Legacy budget requires --hybrid-replay-policy; use --hybrid-budget ratio for production");
    require(o.budget.mode!="frozen-replay"||!o.budget.manifest.empty(),"Frozen replay requires --hybrid-replay-manifest");
    require(o.budget.mode=="frozen-replay"||o.budget.manifest.empty(),"Replay manifest requires frozen-replay budget");
    require(o.budget.mode!="frozen-replay"||o.ont_mode=="copy","Strict frozen replay requires copy; use calibrated ratio schedules for extend");
    require(o.budget.ont.size()==1||o.budget.ont.size()==c.rounds,"ONT ratio schedule needs one entry or one per requested round");
    require(o.budget.sr.size()==1||o.budget.sr.size()==c.rounds,"SR ratio schedule needs one entry or one per requested round");
    if(!o.extend_config.empty()||!o.extend_sequence.empty()||o.extend_overlap||o.extend_coverage>=0)require(o.ont_mode=="extend","Extend options require extend mode");
    configured_extend(o);
    require(o.enabled||(!o.copies_override&&!o.cap_override&&o.extend_config.empty()),"Generator options require an automatic budget/policy");
#endif
    require(!c.raw.empty()&&!c.output.empty(),c.public_hybrid?"A long-read FASTQ and -o are required":"--lr and -o are required");
    require(c.strategy=="joint"?(!c.sr1.empty()&&!c.sr2.empty()):(c.sr1.empty()&&c.sr2.empty()),"joint needs --sr1/--sr2; ont must not load SR");
    cpu_set_t cpu;CPU_ZERO(&cpu);require(sched_getaffinity(0,sizeof(cpu),&cpu)==0&&c.threads<=unsigned(CPU_COUNT(&cpu)),"Thread budget exceeds process affinity");
    return c;
}

std::string find_executable(const std::string& program) {
    auto usable=[](const fs::path& path) {
        return fs::is_regular_file(path)&&access(path.c_str(),X_OK)==0;
    };
    if(program.find('/')!=std::string::npos&&usable(program))return canonical_path(program);
    if(program.find('/')==std::string::npos) {
        const char* path=std::getenv("PATH");
        for(const auto& dir:fields(path?path:"",':')) {
            auto candidate=fs::path(dir.empty()?".":dir)/program;
            if(usable(candidate))return canonical_path(candidate);
        }
    }
    throw std::runtime_error("Cannot find executable "+program+"; add it to PATH or supply its absolute path");
}

std::vector<Spec> load_plan(const Config& c) {
    std::vector<Spec> result;if(c.plan.empty())return result;
    std::istringstream in(read_text(c.plan));std::string line;std::getline(in,line);
    require(line=="round\tkind\tfastq\tprovenance","Plan needs round/kind/fastq/provenance header");
    std::set<std::pair<unsigned,std::string>> unique;
    while(std::getline(in,line)) {
        auto f=fields(line);require(f.size()==4,"Malformed helper plan");auto n=integer(f[0],"round");require(n>=1&&n<=c.rounds,"Plan round outside configured range");
        require(f[1]=="ONT_COPY"||f[1]=="SR_HELPER"||f[1]=="NONE","Only copy/SR fixtures are supported in stage1");
        require(c.strategy=="joint"||f[1]!="SR_HELPER","SR helpers are forbidden in ont strategy");
        require(unique.emplace(n,f[1]).second,"Duplicate plan round/kind");
        Spec s{unsigned(n),f[1],f[2],f[3]};
        if(s.kind=="NONE")require(s.path=="-"&&s.provenance=="-","NONE must use -/-");
        else {auto base=fs::absolute(c.plan).parent_path();s.path=canonical_path(base/s.path);s.provenance=canonical_path(base/s.provenance);}
        result.push_back(s);
    }
    for(auto& s:result)require(s.kind=="NONE"||!unique.count({s.round,"NONE"}),"NONE cannot be mixed with helpers");
    std::sort(result.begin(),result.end(),[](const Spec&a,const Spec&b){return std::make_pair(a.round,a.kind)<std::make_pair(b.round,b.kind);});
    if(!result.empty())for(unsigned i=1;i<=result.back().round;++i)require(std::any_of(result.begin(),result.end(),[&](const Spec&s){return s.round==i;}),"Plan has a missing round; use explicit NONE");
    return result;
}

Stats validate_helpers(const Spec& s,const RawReadStore& raw,std::set<std::string>& used) {
    SegmentIndex parts_index;SourceReads corrected;
    if(s.kind=="ONT_HELPER"){
        parts_index=segment_index(s.path+".segments.tsv");corrected=source_reads(s.path+".sources.fastq.gz");
        std::set<std::string>verified;
        if(fs::exists(s.path+".source_edits.tsv")){auto rows=table_rows(s.path+".source_edits.tsv");require(!rows.empty(),"Missing corrected source header");
            for(size_t i=1;i<rows.size();++i){auto&v=rows[i];require(v.size()==4&&corrected.count(v[0])&&verified.insert(v[0]).second,"Invalid corrected source audit");auto original=raw.fetch(v[0]);auto chain=parse_edit_chain(v[1]);auto seq=chain.apply(original.sequence);if(chain.reversed())seq=reverse_complement(std::move(seq));auto&r=corrected.at(v[0]);
                require(digest(original.sequence)==v[2]&&digest(r.sequence)==v[3]&&seq==r.sequence&&r.quality==std::string(seq.size(),'5'),"Corrected source edit replay/quality mismatch");}
        }require(verified.size()==corrected.size(),"Unaudited corrected source");
    }
    std::istringstream input(read_text(s.provenance));std::string line;std::getline(input,line);
    require(line=="helper\tkind\tparent\tstart\tend\tstrand","Provenance schema mismatch");
    std::map<std::string,std::vector<std::string>> provenance;
    while(std::getline(input,line)) {auto f=fields(line);require(f.size()==6&&(f[1]==s.kind||(s.kind=="ONT_HELPER"&&(f[1]=="ONT_COPY"||f[1]=="ONT_EXTEND"))),"Wrong helper kind/provenance");require(provenance.emplace(f[0],f).second,"Duplicate provenance ID");}
    FastqReader reader(s.path);Read r;Stats stats;Hash ordered;
    while(reader.next(r)) {
        require(used.insert(r.name).second,"Read ID collision: "+r.name);
        auto it=provenance.find(r.name);require(it!=provenance.end(),"Helper missing provenance: "+r.name);auto f=it->second;
        uint64_t lo=integer(f[3],"start"),hi=integer(f[4],"end");require(hi>lo&&hi-lo==r.sequence.size(),"Helper source interval/length mismatch");
        require(f[5]=="+"||f[5]=="-","Invalid source strand");
        if(f[1]=="ONT_COPY") {
            require(f[5]=="+"&&lo==0,"Copy must preserve complete original orientation");auto parent=raw.fetch(f[2]);
            require(r.sequence==parent.sequence&&r.quality==parent.quality&&hi==parent.sequence.size(),"ONT copy changed original sequence/quality: "+r.name);
        }else if(f[1]=="ONT_EXTEND") {
            require(s.kind=="ONT_HELPER"&&lo==0&&f[5]=="+","Invalid extended helper provenance");
            require(parts_index.count(r.name),"Missing extended helper parts");auto&parts=parts_index.at(r.name);unsigned anchors=0;
            for(auto&p:parts)if(p.source==f[2]){require(p.begin<p.end&&p.strand=='+',"Path anchor must retain a nonempty interval in original orientation");++anchors;}
            require(anchors==1&&parts.size()>=2&&parts.size()<=3,"Extended helper needs one anchor and one or two neighbors");
            auto expected=spell_helper(parts,raw,corrected);require(expected.sequence==r.sequence&&expected.quality==r.quality,"Composite helper source mismatch");
        }else require(f[2].rfind("SR:",0)==0,"SR helper requires SR:template origin");
        ++stats.reads;stats.bases+=r.sequence.size();ordered.add(r.fastq());provenance.erase(it);
    }
    require(provenance.empty(),"Unused provenance records");stats.records=ordered.finish();return stats;
}

void validate_pair(const fs::path& one,const fs::path& two,const std::string& label,uint64_t limit=UINT64_MAX) {
    FastqReader left(one),right(two);Read a,b;uint64_t count=0;
    auto base=[](std::string name){if(name.size()>2&&name[name.size()-2]=='/'&&(name.back()=='1'||name.back()=='2'))name.resize(name.size()-2);return name;};
    while(count<limit){bool x=left.next(a),y=right.next(b);require(x==y,label+" paired files have different record counts");if(!x)break;require(base(a.name)==base(b.name),label+" pair IDs disagree");++count;}
    require(count>0,"Empty "+label+" input pair");
}

std::string file_json(const File& f){auto identity="{\"path\":"+quote(f.path)+",\"kind\":"+quote(f.kind)+",\"sha256\":"+quote(f.hash);if(f.kind=="RAW_ONT")return identity+",\"reads\":null,\"bases\":null,\"statistics_source\":\"raw_store/index.tsv and preparation.json\"}";return identity+",\"reads\":"+std::to_string(f.stats.reads)+",\"bases\":"+std::to_string(f.stats.bases)+",\"ordered_fastq_sha256\":"+quote(f.stats.records)+"}";}
std::string input_json(unsigned round,const std::vector<File>& files) {
    std::string text="{\"schema\":1,\"augmentation_round\":"+std::to_string(round)+",\"assembly_index\":"+std::to_string(round+1)+",\"files\":[";
    for(size_t i=0;i<files.size();++i)text+=(i?",":"")+file_json(files[i]);
    return text+"]}\n";
}

void verify_ledger(const fs::path& root,const fs::path& ledger) {
    std::istringstream in(read_text(ledger));std::string line;
    while(std::getline(in,line)){auto f=fields(line);require(f.size()==2,"Corrupt artifact ledger");fs::path rel=f[0];require(!rel.is_absolute()&&f[0].find("..") == std::string::npos,"Unsafe artifact path");require(sha256(root/rel)==f[1],"Committed artifact changed: "+f[0]);}
}

std::vector<File> commit_delta(const fs::path& rd,const std::vector<Spec>& specs,const std::map<std::string,Stats>& stats) {
    fs::path target=rd/"helpers";std::string identity;
    for(auto&s:specs)identity+=s.kind+"\t"+s.path+"\t"+(s.kind=="NONE"?"-":sha256(s.path)+"\t"+sha256(s.provenance))+"\n";
    std::string fingerprint=digest(identity);
    if(fs::exists(target/"HELPERS_DONE")) {
        require(read_text(target/"HELPERS_DONE")==fingerprint,"Committed helper source changed");verify_ledger(target,target/"artifacts.tsv");
    }else {
        if(fs::exists(target)) {unsigned n=1;while(fs::exists(rd/("uncommitted_helpers_"+std::to_string(n))))++n;fs::rename(target,rd/("uncommitted_helpers_"+std::to_string(n)));}
        fs::path pending=rd/("helpers.pending."+std::to_string(getpid()));require(!fs::exists(pending),"Preserve leftover helper staging directory");fs::create_directories(pending);
        std::string ledger;
        for(auto&s:specs)if(s.kind!="NONE") {
            std::string name=s.kind=="SR_HELPER"?"sr_helpers.fastq.gz":"ont_helpers.fastq.gz";
            gzFile out=gzopen((pending/name).c_str(),"wb2");require(out,"Cannot create helper delta");
            try {FastqReader reader(s.path);Read read;Hash ordered;while(reader.next(read)){write_gz(out,read.fastq());ordered.add(read.fastq());}require(ordered.finish()==stats.at(s.path).records,"Helper changed during import");int status=gzclose(out);out=nullptr;require(status==Z_OK,"Helper gzip close failed");}catch(...){if(out)gzclose(out);throw;}
            sync_file(pending/name);atomic_write(pending/(name+".provenance.tsv"),read_text(s.provenance));
            ledger+=name+"\t"+sha256(pending/name)+"\n";
            ledger+=name+".provenance.tsv\t"+sha256(pending/(name+".provenance.tsv"))+"\n";
            if(s.kind=="ONT_HELPER"){for(auto suffix:{std::string(".segments.tsv"),std::string(".sources.fastq.gz"),std::string(".source_edits.tsv")})if(fs::exists(s.path+suffix)){fs::copy_file(s.path+suffix,pending/(name+suffix));ledger+=name+suffix+"\t"+sha256(pending/(name+suffix))+"\n";}}
        }
        atomic_write(pending/"artifacts.tsv",ledger);atomic_write(pending/"HELPERS_DONE",fingerprint);fs::rename(pending,target);
    }
    std::vector<File> result;
    for(auto&s:specs)if(s.kind!="NONE") {auto p=target/(s.kind=="SR_HELPER"?"sr_helpers.fastq.gz":"ont_helpers.fastq.gz");if(stats.at(s.path).reads)result.push_back({canonical_path(p),s.kind,sha256(p),stats.at(s.path)});}
    return result;
}

int run_worker(const Config& c,const std::string& exe,const fs::path& rd,const std::vector<File>& files) {
    unsigned round=unsigned(integer(rd.filename().string().substr(6),"round"));
    bool final=(c.public_hybrid||!c.hic1.empty())&&round==c.rounds;
    bool compact=(c.public_hybrid||!c.hic1.empty())&&c.audit=="compact";
    bool hic=final&&!c.hic1.empty();
    std::string manifest=input_json(round,files);
    auto manifest_hash=digest(manifest);
    if(fs::exists(rd/"ASSEMBLY_DONE")) {
        auto done=fields(read_text(rd/"ASSEMBLY_DONE"));
        require(done.size()==2&&done[0]==manifest_hash&&done[1]==sha256(rd/"artifacts.tsv"),"Assembly checkpoint dependency mismatch");
        require(read_text(rd/"inputs.json")==manifest,"Input order/identity changed");verify_ledger(rd,rd/"artifacts.tsv");return 0;
    }
    atomic_write(rd/"inputs.json",manifest);
    unsigned attempt=1;fs::path run;do{run=rd/("attempt_"+std::to_string(attempt++));}while(fs::exists(run));
    fs::create_directories(run/"assembly");fs::create_directories(run/"observations");
    // Each name comes from provenance already validated against its complete
    // helper FASTQ and original read store, never from a prefix heuristic.
    std::set<std::string> protected_names;
    for(auto& file:files)if(file.kind!="RAW_ONT") {
        require(file.kind=="ONT_COPY"||file.kind=="ONT_HELPER"||file.kind=="SR_HELPER","Unknown helper input kind");
        auto provenance=table_rows(file.path+".provenance.tsv");
        require(!provenance.empty()&&provenance[0][0]=="helper"&&provenance.size()==file.stats.reads+1,"Helper policy/input provenance mismatch");
        for(size_t row=1;row<provenance.size();++row)require(protected_names.insert(provenance[row][0]).second,"Duplicate protected helper ID");
    }
    std::string protected_text;for(auto& name:protected_names)protected_text+=name+"\n";
    auto names_file=run/"observations/generated_helpers.names";
    atomic_write(names_file,protected_text);
    atomic_write(run/"observations/helper_chimera_policy.tsv","schema\t1\nenabled\t"+std::string(c.helper_protection?"1":"0")+
        "\nscope\tvalidated_generated_helpers\nnames\t"+names_file.string()+"\nnames_sha256\t"+digest(protected_text)+
        "\nrecords\t"+std::to_string(protected_names.size())+"\n");
    if(c.audit=="full")atomic_write(run/"observations/FULL_READ_AUDIT","enabled\n");
#ifdef HYBRID_NATIVE_STAGE2
    if(!final&&c.auto_options.ont_mode=="extend") {
        std::map<std::string,uint64_t> usage;
        for(auto&file:files)if(file.kind=="ONT_HELPER"||file.kind=="ONT_COPY") {
            fs::path segments=file.path+".segments.tsv";
            if(fs::exists(segments)) {
                auto rows=table_rows(segments);
                require(!rows.empty()&&rows[0].size()==9&&rows[0][2]=="source","Source-dose segment schema");
                for(size_t i=1;i<rows.size();++i)++usage[rows[i].at(2)];
            } else {
                for(auto&origin:origins(file.path+".provenance.tsv"))++usage[origin.parent];
            }
        }
        std::vector<std::string> rows;for(auto&item:usage)rows.push_back(item.first+"\t"+std::to_string(item.second));
        write_table(run/"observations/extend_source_usage.tsv","source\thelper_records",rows);
    }
    if(!final)stage2_context(c.auto_options,c.output,rd,run/"observations");
#endif
    auto prefix=run/"assembly"/((c.public_hybrid||!c.hic1.empty())?"asm":"HG002.asm");
    std::vector<std::string> argv{exe,"--hybrid-native-worker",(run/"observations").string(),std::to_string(c.memory_gb*(1ULL<<30))};
    if(compact)argv.push_back(final?"--worker-contigs-only":"--worker-unitigs-only");
    if(c.read_type=="ont")argv.push_back("--ont");
    argv.push_back("-r3");
    if(c.scaf)argv.push_back("--dual-scaf");
    if(c.telo){argv.push_back("--telo-m");argv.push_back(c.telo_motif);}
    argv.insert(argv.end(),c.native.begin(),c.native.end());argv.insert(argv.end(),{"-t",std::to_string(c.threads),"-o",prefix.string()});
    if(hic)argv.insert(argv.end(),{"--h1",c.hic1.string(),"--h2",c.hic2.string()});
    if(hic&&c.debug_primary_before_hic)argv.push_back("--debug-primary-before-hic");
    for(auto&f:files)argv.push_back(f.path);
    atomic_write(run/"command.json","{\"argv\":"+array(argv)+",\"memory_gb\":"+std::to_string(c.memory_gb)+",\"thread_budget\":"+std::to_string(c.threads)+"}\n");
    std::vector<char*> args;for(auto&v:argv)args.push_back(const_cast<char*>(v.c_str()));args.push_back(nullptr);
    posix_spawn_file_actions_t action;posix_spawn_file_actions_init(&action);
    int log=open((run/"assembly.log").c_str(),O_CREAT|O_WRONLY|O_EXCL,0600);require(log>=0,"Cannot create worker log");
    posix_spawn_file_actions_adddup2(&action,log,STDOUT_FILENO);posix_spawn_file_actions_adddup2(&action,log,STDERR_FILENO);posix_spawn_file_actions_addclose(&action,log);
    posix_spawnattr_t attr;posix_spawnattr_init(&attr);posix_spawnattr_setflags(&attr,POSIX_SPAWN_SETPGROUP);posix_spawnattr_setpgroup(&attr,0);
    pid_t pid=0;double start=now();int error=posix_spawn(&pid,exe.c_str(),&action,&attr,args.data(),environ);
    close(log);posix_spawn_file_actions_destroy(&action);posix_spawnattr_destroy(&attr);require(error==0,"Cannot launch native worker");child_pid=pid;
    if(interrupted)kill(-pid,SIGTERM);
    int status=0;struct rusage usage;pid_t waited;do{waited=wait4(pid,&status,0,&usage);}while(waited<0&&errno==EINTR);child_pid=0;require(waited==pid,"Worker wait failed");
    int exit=WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
    atomic_write(run/"performance.json","{\"exit\":"+std::to_string(exit)+",\"wall_seconds\":"+std::to_string(now()-start)+",\"user_seconds\":"+std::to_string(usage.ru_utime.tv_sec+usage.ru_utime.tv_usec/1e6)+",\"system_seconds\":"+std::to_string(usage.ru_stime.tv_sec+usage.ru_stime.tv_usec/1e6)+",\"max_rss_kb\":"+std::to_string(usage.ru_maxrss)+"}\n");
    require(exit==0&&!interrupted,"Native worker failed/interrupted; see "+run.string());
    std::vector<fs::path> required;
    if(final) {
        std::string base=prefix.string()+(hic?".hic":".bp");
        required.push_back(base+".p_ctg.gfa");
        for(unsigned hap=1;hap<=std::max(2U,c.haplotypes);++hap)
            required.push_back(base+".hap"+std::to_string(hap)+".p_ctg.gfa");
        if(hic)required.insert(required.end(),{base+".lk.bin",base+".mapping.p_utg.noseq.gfa"});
        if(hic&&c.debug_primary_before_hic)required.insert(required.end(),{base+".pre_hic.p_ctg.gfa",base+".pre_hic.p_ctg.gfa.provenance.json"});
    } else if(compact) {
        required.push_back(prefix.string()+".bp.p_utg.gfa");
    } else {
        required.insert(required.end(),{prefix.string()+".bp.p_ctg.gfa",prefix.string()+".bp.p_utg.noseq.gfa"});
    }
    if(!compact)required.insert(required.end(),{run/"observations/loaded_reads.tsv",run/"observations/preclean.json",run/"observations/putg.json"});
    required.insert(required.end(),{run/"performance.json",run/"observations/helper_chimera.json",run/"observations/helper_chimera_policy.tsv",names_file});
    if(fs::exists(run/"observations/count.json"))required.push_back(run/"observations/count.json");
#ifdef HYBRID_NATIVE_STAGE2
    if(c.auto_options.enabled&&!final){
        require(fs::exists(run/"observations/detection/selection.json"),"Missing native detector output");
        for(auto&entry:fs::recursive_directory_iterator(run/"observations"))if(entry.is_regular_file()&&
            std::find(required.begin(),required.end(),entry.path())==required.end())required.push_back(entry.path());
    }
#endif
    std::string ledger;for(auto&p:required){require(fs::is_regular_file(p),"Missing native result: "+p.string());sync_file(p);ledger+=fs::relative(p,rd).string()+"\t"+sha256(p)+"\n";}
    atomic_write(rd/"artifacts.tsv",ledger);atomic_write(rd/"ASSEMBLY_DONE",manifest_hash+"\t"+sha256(rd/"artifacts.tsv"));return 0;
}
void publish_fasta(const fs::path& source,const fs::path& dir,const std::string& label,bool public_hybrid) {
    auto fasta=dir/(label+".fasta"),marker=dir/(label=="primary"?"manifest.tsv":label+".manifest.tsv");
    if(public_hybrid) {
        auto graph=dir/(label+".gfa");
        if(fs::exists(graph))require(fs::equivalent(graph,source),"Final GFA link changed: "+graph.string());
        else fs::create_hard_link(source,graph);
    }
    if(fs::exists(marker)) {
        auto f=fields(read_text(marker));require(f.size()==3&&f[0]==canonical_path(source)&&f[1]==sha256(source)&&f[2]==sha256(fasta),"Final output checkpoint changed");return;
    }
    unsigned n=0;fs::path temp;do{temp=dir/(label+".fasta.pending_"+std::to_string(++n));}while(fs::exists(temp));
    std::ifstream in(source);std::ofstream out(temp);require(bool(in)&&bool(out),"Cannot extract final FASTA");
    std::string line;uint64_t sequences=0;while(std::getline(in,line)){if(line.rfind("S\t",0)!=0)continue;auto f=fields(line);require(f.size()>=3&&!f[2].empty()&&f[2]!="*","Contig segment lacks sequence");out<<'>'<<f[1]<<'\n'<<f[2]<<'\n';++sequences;}
    out.close();require(in.eof()&&bool(out),"Final FASTA extraction failed");
    require(!public_hybrid||label!="primary"||sequences,"Final primary graph has no sequences");
    sync_file(temp);fs::rename(temp,fasta);
    atomic_write(marker,canonical_path(source)+"\t"+sha256(source)+"\t"+sha256(fasta));
}

void publish_final(const Config& c) {
    auto rd=c.output/round_name(c.rounds);
    auto rows=table_rows(rd/"artifacts.tsv");
    auto dir=c.output/"final";fs::create_directories(dir);
    publish_fasta(rd/rows.at(0).at(0),dir,"primary",c.public_hybrid);
    if(c.public_hybrid||!c.hic1.empty()) {
        unsigned nonempty=0;
        const auto expected=std::max(2U,c.haplotypes);
        for(unsigned hap=1;hap<=expected;++hap) {
            auto label="hap"+std::to_string(hap);
            publish_fasta(rd/rows.at(hap).at(0),dir,label,true);
            if(fs::file_size(dir/(label+".fasta")))++nonempty;
        }
        require(c.haplotypes>2?nonempty==expected:nonempty>0,"Final haplotype FASTAs are incomplete");
        if(c.debug_primary_before_hic) {
            bool found=false;
            for(const auto& row:rows)if(fs::path(row.at(0)).filename().string().find(".pre_hic.p_ctg.gfa")!=std::string::npos&&fs::path(row.at(0)).extension()==".gfa") {
                publish_fasta(rd/row.at(0),dir,"primary_no_hic",true);found=true;
            }
            require(found,"Missing pre-Hi-C primary in committed artifact ledger");
        }
        if(!c.hic1.empty()) {
            std::string ledger;
            for(const auto& row:rows) {
                auto source=rd/row.at(0);auto name=source.filename().string();std::string label;
                if(name=="asm.hic.lk.bin")label="native_hic.lk.bin";
                else if(name=="asm.hic.mapping.p_utg.noseq.gfa")label="native_hic.unitigs.gfa";
                else continue;
                auto target=dir/label;
                if(fs::exists(target))require(fs::equivalent(source,target),"Final native Hi-C link changed");
                else fs::create_hard_link(source,target);
                ledger+=label+"\t"+row.at(1)+"\n";
            }
            require(!ledger.empty()&&fs::exists(dir/"native_hic.lk.bin")&&fs::exists(dir/"native_hic.unitigs.gfa"),"Missing final native Hi-C projection inputs");
            atomic_write(dir/"native_hic.manifest.tsv",ledger);
            atomic_write(dir/"hic_mapper.tsv","mapper\tlc-native-v1\nhaplotypes\t"+std::to_string(c.haplotypes)+"\n");
        }
    }
}

int scaffold_final(const Config& c, const fs::path& dir) {
    require(fs::is_regular_file(dir.parent_path()/"ASSEMBLY_DONE"),"LC assembly has no completion marker");
    const auto mapper=dir/"hic_mapper.tsv";
    if(fs::exists(mapper))
        require(read_text(mapper)=="mapper\tlc-native-v1\nhaplotypes\t2\n",
                "LC scaffolding requires an LC native Hi-C bundle from diploid phasing");
    else {
        for(const auto& entry:fs::directory_iterator(dir))
            require(!std::regex_match(entry.path().filename().string(),std::regex("hap([3-9]|[0-9]{2,})[.]gfa")),
                    "LC scaffolding requires diploid phasing");
    }
    const std::set<std::string> expected={"native_hic.lk.bin","native_hic.unitigs.gfa"};
    std::set<std::string> seen;
    for(const auto& row:table_rows(dir/"native_hic.manifest.tsv")) {
        require(row.size()==2&&expected.count(row[0])&&seen.insert(row[0]).second,"Invalid LC contact bundle manifest");
        require(sha256(dir/row[0])==row[1],"LC contact checksum mismatch: "+row[0]);
    }
    require(seen==expected,"LC contact bundle is incomplete");
    std::ifstream mapping(dir/"native_hic.unitigs.gfa");std::string schema;
    std::getline(mapping,schema);
    require(schema=="#hapfold_lc_native_hic_mapping_v1"||schema=="#leanasm_native_hic_mapping_v1",
            "LC scaffolding requires the LC mapper's original mapping graph");
    for(unsigned h=1;h<=2;++h) {
        const auto hap="hap"+std::to_string(h);
        const auto rows=table_rows(dir/(hap+".manifest.tsv"));
        require(rows.size()==1&&rows[0].size()==3&&sha256(dir/(hap+".gfa"))==rows[0][1],
                "Haplotype graph checksum mismatch: "+hap);
    }
    std::vector<std::string> options={"hapfold","scaffolding","--hap1",(dir/"hap1.gfa").string(),
        "--hap2",(dir/"hap2.gfa").string(),"--native-hic-cache",(dir/"native_hic.lk.bin").string(),
        "--native-unitigs",(dir/"native_hic.unitigs.gfa").string(),"--max-contigs","10000",
        "-o",c.scaffold_output.string(),"-t",std::to_string(c.threads)};
    if(c.telo)options.insert(options.end(),{"--telo-motif",c.telo_motif});
    options.insert(options.end(),c.scaffold_options.begin(),c.scaffold_options.end());
    if(c.resume&&fs::exists(c.scaffold_output/"run.json"))options.push_back("--resume");
    std::vector<char*> argv;
    for(auto& option:options)argv.push_back(option.data());
    argv.push_back(nullptr);
    return leanasm::scaffolding_main(int(options.size()),argv.data());
}
} // namespace

int controller_main(int argc,char** argv) {
    if(argc>1&&std::string(argv[1])=="--lc"&&
       (argc==2||(argc==3&&(std::string(argv[2])=="--help"||std::string(argv[2])=="-h")))) {
        std::cout <<
            "Usage: hapfold --lc [--ont] [--sr1 SR_R1 --sr2 SR_R2] --h1 HI_C_R1 --h2 HI_C_R2 -t N -o PREFIX LONG_READS\n"
            "       hapfold --lc --scaffolding --from PREFIX.lc/final -t N -o PREFIX\n"
            "HiFi is the default. --ul FILES supplies auxiliary ultralong reads.\n"
            "Short reads are optional. Supply both --sr1 and --sr2 to enable SR augmentation.\n"
            "Native hifiasm options include --n-hap, --hg-size, --hom-cov, --telo-m and --dual-scaf.\n"
            "LC options: --rounds N [3], --minia PATH, --minimap2 PATH, --resume.\n"
            "--scaffolding adds diploid LC scaffolding using final native Hi-C contacts.\n"
            "Scaffolding options: --ncrf PATH, --mcl-inflation 1.8, --endpoint-window 1000000, --confidence 1.2.\n";
        return 0;
    }
    if(argc>1&&std::string(argv[1])=="hybrid"&&
       (argc==2||(argc==3&&(std::string(argv[2])=="--help"||std::string(argv[2])=="-h")))) {
        std::cout <<
            "Usage: leanasm hybrid [--ont] LONG_READS --sr1 R1 --sr2 R2 -o DIR -t N\n"
            "       leanasm hybrid --ont ONT --sr1 R1 --sr2 R2 --h1 HIC_R1 --h2 HIC_R2 -o DIR -t N\n"
            "Inputs: plain or gzip FASTQ; defaults to HiFi. Both Hi-C mates are required together.\n"
            "R0 through the penultimate round export processed unitigs. Hi-C is used only in the final round.\n"
            "Dependencies: minia and minimap2 on PATH (or --minia PATH and --minimap2 PATH).\n"
            "Options: --rounds N [3], --resume, --memory-gb N [inherit], --hybrid-audit full,\n"
            "         --n-hap INT [2], --hg-size SIZE, --dual-scaf (alias --scaf), --telo-m MOTIF.\n"
            "         --ul FILES supplies auxiliary ultralong reads as a comma-separated list.\n"
            "         More than two haplotypes require HiFi and paired Hi-C, and exclude --dual-scaf.\n"
            "         Final FASTA and GFA are under DIR/final/.\n"
            "         --hom-cov INT overrides the native homozygous read coverage estimate.\n";
        return 0;
    }
    if(argc>1&&std::string(argv[1])=="--hybrid-help") {
        std::cout<<"LeanAsm 0.5.1: leanasm hybrid [--ont] READS --sr1 R1 --sr2 R2 -o DIR -t N\n"
            "Run leanasm hybrid --help for Hi-C, dependencies, and output layout.\n"
            "Legacy research interface:\n"
            "leanasm --lr RAW --strategy ont|joint -o DIR -t N\n"
            "--read-type ont|hifi [ont] (alias --hybrid-read-type); input must be FASTQ\n"
            "joint adds paired SR with --sr1 R1 --sr2 R2; strategy ont means long-read-only for either read type.\n"
            "--helper-chimera-protection on|off [on]; --no-helper-chimera-protection\n"
            "--scaf (native --dual-scaf); --telo (human CCCTAA); --telo-motif STR\n"
            "--debug-primary-before-hic retains pre-contact p_ctg as final/primary_no_hic.{gfa,fasta}; requires diploid Hi-C.\n"
            "Scaffolding/telomere protection are opt-in; both are enabled in the HG002 benchmark.\n"
            "--rounds 3 --budget ratio --ont-mode copy|extend --ont-select-ratio P/Q\n"
            "--sr-candidate-ratio P/Q; --extend-sequence raw|corrected [raw]\n"
            "Original long reads are used in every iteration; native correction remains 3 rounds.\n"
            "Compatibility options follow; --hybrid prefix is optional.\n"
            "--hybrid --hybrid-strategy ont|joint --lr RAW -o DIR -t N\n"
            "--hybrid-budget ratio --hybrid-ont-select-ratio P/Q --hybrid-sr-candidate-ratio P/Q\n"
            "--hybrid-ont-mode copy|extend [--hybrid-extend-config TSV]\n"
            "--hybrid-extend-sequence raw|corrected [raw]\n"
            "--hybrid-extend-min-overlap INT [500] --hybrid-extend-min-coverage FLOAT [0.7]\n"
            "Extend: bounded source-sequence CIGAR, effective min_identity/min_witnesses, BAC joint witnesses, source-dose audit.\n"
            "Historical copy regression: --budget legacy --hybrid-replay-policy POLICY --helper-chimera-protection off.\n"
            "--hybrid-raw-store-cache PATH (verified immutable raw store, optional)\n"
            "--hybrid-input-certificate TSV (opt-in prior audit reuse; size/mtime/ctime and evidence SHA checked)\n"
            "--hybrid-validated-sr-pair MARKER (requires both SR inputs bound by that certificate)\n"
            "--hybrid-raw-store-mode native|legacy [native: capture during initial native FASTQ ingestion]\n"
            "--hybrid-rounds 3 --hybrid-memory-gb 192 [--sr1 R1 --sr2 R2]\n"
            "--hybrid-copies-per-parent 2 --hybrid-max-copies-per-parent 4\n"
            "--hybrid-max-new-helper-bp-ratio 0.20 --hybrid-max-total-helper-bp-ratio 0.20\n"
            "--hybrid-replay-policy TSV; --hybrid-budget frozen-replay --hybrid-replay-manifest TSV\n"
            "--hybrid-sr-templates FA --hybrid-sr-template-manifest TSV (optional pure-SR cache)\n"
            "--hybrid-sr-index-cache DIR --hybrid-sr-index-manifest TSV (same templates and mapper; read-only reuse)\n"
            "--hybrid-raw-profile TSV --hybrid-raw-profile-manifest TSV (optional raw-only cache)\n"
            "--hybrid-minia PATH --hybrid-minimap2 PATH --hybrid-minia-memory-mb 5000\n"
            "--hybrid-resume --hybrid-prepare-only --hybrid-audit compact|full --native-arg ARG\n"
            "Automatic ratio budgeting is the default; --hybrid-plan explicitly selects the compatibility fixture interface.\n"
            "--hybrid-fetch STORE READ_ID : recover immutable original FASTQ\n";
        return 0;
#ifdef HYBRID_NATIVE_STAGE2
        std::cout<<"Stage2: add --hybrid-replay-policy POLICY.tsv for automatic legacy copy/joint rounds.\n"
            "Optional --hybrid-raw-profile PROFILE; joint --hybrid-sr-templates FA --hybrid-sr-template-manifest TSV\n"
            "or build pure-SR templates with --hybrid-minia PATH; --hybrid-minimap2 PATH.\n";
#endif
        std::cout<<"Stage1 native infrastructure (automatic detector/generator not yet installed).\n"
            "--hybrid --hybrid-strategy ont|joint --lr RAW -o DIRECTORY [-t N]\n"
            "[--sr1 R1 --sr2 R2] [--hybrid-rounds 3] [--hybrid-plan fixtures.tsv]\n"
            "[--hybrid-resume] [--hybrid-prepare-only] [--hybrid-memory-gb 16]\n"
            "[--hybrid-max-helper-bp-ratio 0.20] [--hybrid-audit compact|full] [--native-arg ARG ...]\n"
            "--hybrid-fetch STORE_DIRECTORY READ_ID : recover immutable original FASTQ\n";return 0;
    }
    if(argc>1&&std::string(argv[1])=="--hybrid-fetch") {
        require(argc==4,"--hybrid-fetch needs STORE READ_ID");RawReadStore store(argv[2]);auto f=fields(read_text(fs::path(argv[2])/"DONE"));require(f.size()==5,"Bad store marker");store.build_or_load({},f[1],true);std::cout<<store.fetch(argv[3]).fastq();return 0;
    }
    Config c=parse(argc,argv);
    if(!c.scaffold_from.empty())return scaffold_final(c,fs::canonical(c.scaffold_from));
    c.output=fs::absolute(c.output);fs::create_directories(c.output);Lock lock(c.output/"run.lock");
    if(!fs::exists(c.output/"run.json"))for(auto&entry:fs::directory_iterator(c.output))require(entry.path().filename()=="run.lock","Output contains unrelated files; choose a new directory");
    std::string exe=canonical_path("/proc/self/exe");std::map<std::string,std::string> hashes;std::map<std::string,Stamp> stamps;
    std::set<std::pair<uint64_t,uint64_t>> physical;
    std::map<std::string,std::vector<std::string>> certificates;
    std::set<std::string> reused;
    if(!c.input_certificate.empty()) {
        c.input_certificate=canonical_path(c.input_certificate);
        auto before=stamp(c.input_certificate);auto rows=table_rows(c.input_certificate);
        require(!rows.empty()&&rows[0]==fields("path\tsize\tmtime_ns\tctime_ns\tsha256\tevidence\tevidence_sha256"),"Input certificate schema");
        for(size_t i=1;i<rows.size();++i) {
            auto&row=rows[i];require(row.size()==7&&row[0]==canonical_path(row[0]),"Certificate path/schema");
            require(std::regex_match(row[4],std::regex("[0-9a-f]{64}")),"Certificate SHA256 format");
            auto proof=canonical_path(row[5]);auto proof_stamp=stamp(proof);
            require(sha256(proof)==row[6]&&proof_stamp==stamp(proof),"Prior input-audit evidence changed");
            hashes[proof]=row[6];stamps[proof]=proof_stamp;
            require(certificates.emplace(row[0],row).second,"Duplicate certified input");
        }
        hashes[c.input_certificate]=sha256(c.input_certificate);require(before==stamp(c.input_certificate),"Certificate changed while reading");stamps[c.input_certificate]=before;
    }
    auto add=[&](const fs::path&p,bool unique) {
        std::string path=canonical_path(p);
        if(hashes.count(path)){require(!unique,"Repeated input path: "+path);return path;}
        auto before=stamp(path);require(!unique||physical.insert({before.device,before.inode}).second,"Repeated input inode");
        auto cached=certificates.find(path);
        if(cached!=certificates.end()) {
            auto&v=cached->second;
            require(integer(v[1],"certified size")==before.size&&integer(v[2],"certified mtime")==uint64_t(before.sec)*1000000000+before.nsec&&
                    integer(v[3],"certified ctime")==uint64_t(before.csec)*1000000000+before.cnsec,"Certified input fingerprint changed: "+path);
            hashes[path]=v[4];reused.insert(path);
        } else hashes[path]=sha256(path);
        require(before==stamp(path),"Input changed during audit");stamps[path]=before;return path;
    };
    c.raw=add(c.raw,true);if(c.strategy=="joint"){c.sr1=add(c.sr1,true);c.sr2=add(c.sr2,true);}if(!c.plan.empty())c.plan=add(c.plan,false);
    if(!c.ultralong.empty()) {
        require(c.ultralong.back()!=',',"Empty UL read path");
        std::string native_ul;
        for(const auto& name:fields(c.ultralong,',')) {
            require(!name.empty(),"Empty UL read path");
            auto path=add(name,true);
            require(fs::is_regular_file(path)&&path.find(',')==std::string::npos,"Invalid UL read file: "+path);
            if(!native_ul.empty())native_ul+=',';
            native_ul+=path;
        }
        c.native.insert(c.native.end(),{"--ul",native_ul});
    }
    if(!c.hic1.empty()) {
        c.hic1=canonical_path(c.hic1);c.hic2=canonical_path(c.hic2);
        require(c.hic1.string().find(',')==std::string::npos&&c.hic2.string().find(',')==std::string::npos,
                "Supply one Hi-C FASTQ per mate with no comma in its path");
        validate_pair(c.hic1,c.hic2,"Hi-C",1000);
        c.hic1=add(c.hic1,true);c.hic2=add(c.hic2,true);
    }
    bool certified_raw_store=false;
    if(!c.raw_cache.empty()) {
        c.raw_cache=canonical_path(c.raw_cache);require(fs::is_directory(c.raw_cache)&&fs::exists(c.raw_cache/"DONE"),"Raw cache is not committed");add(c.raw_cache/"DONE",false);
        auto marker=fields(read_text(c.raw_cache/"DONE"));
        if(marker.size()==5&&marker[0]=="HYBRID_RAW_V2") {
            auto packed=canonical_path(c.raw_cache/"reads.packed");
            if(certificates.count(packed)){add(packed,false);require(hashes.at(packed)==marker[2],"Certified raw store digest/commit mismatch");certified_raw_store=true;}
        }
    }
    if(!c.sr_pair_certificate.empty()) {
        require(c.strategy=="joint"&&reused.count(c.sr1)&&reused.count(c.sr2),"Cached SR validation requires certified original SR files");
        c.sr_pair_certificate=add(c.sr_pair_certificate,false);
        require(read_text(c.sr_pair_certificate)==hashes.at(c.sr1)+"\t"+hashes.at(c.sr2),"Previous SR pair validation/input mismatch");
    }
#ifdef HYBRID_NATIVE_STAGE2
    if(c.auto_options.enabled){auto&o=c.auto_options;if(!o.policy.empty())o.policy=add(o.policy,false);Policy::load(o.policy);
        if(!o.budget.manifest.empty())o.budget.manifest=add(o.budget.manifest,false);
        if(!o.extend_config.empty())o.extend_config=add(o.extend_config,false);
        configured_extend(o);
        o.raw_hash=hashes.at(c.raw);o.native_args_hash=digest((c.read_type=="hifi"?"hifi\n":"")+array(c.native)+"\n"+leanasm_v04::policy().text());
        if(!o.profile.empty()){o.profile=add(o.profile,false);require(!o.profile_manifest.empty(),"Frozen profile requires an input/parameter provenance manifest");o.profile_manifest=add(o.profile_manifest,false);}
        if(c.strategy=="joint"){
            if(c.public_hybrid) {
                o.minimap=find_executable(o.minimap);
                if(o.templates.empty())o.minia=find_executable(o.minia);
            }
            o.sr1_hash=hashes.at(c.sr1);o.sr2_hash=hashes.at(c.sr2);o.minimap=add(o.minimap,false);
            if(o.templates.empty())o.minia=add(o.minia,false);
            else {o.templates=add(o.templates,false);require(!o.template_manifest.empty(),"Template manifest is required");o.template_manifest=add(o.template_manifest,false);}
            if(!o.sr_index_cache.empty()) {
                require(!o.templates.empty()&&!o.sr_index_manifest.empty(),"SR index cache needs frozen templates and manifest");
                o.sr_index_cache=canonical_path(o.sr_index_cache);o.sr_index_manifest=add(o.sr_index_manifest,false);
                std::map<std::string,std::string>meta;
                for(auto&row:table_rows(o.sr_index_manifest)){require(row.size()==2,"SR index manifest schema");meta[row[0]]=row[1];}
                require(meta["kind"]=="pure_SR_minimap2_indices"&&meta["templates_sha256"]==hashes.at(o.templates)&&
                        meta["minimap2_sha256"]==hashes.at(o.minimap),"SR index template/mapper lineage mismatch");
                for(auto preset:{o.read_preset(),std::string("asm10")}) {
                    auto path=add(o.sr_index_cache/(preset+".mmi"),false);
                    require(meta[preset+"_sha256"]==hashes.at(path),"SR index SHA256 mismatch");
                }
            }
        }
        else require(o.templates.empty()&&o.template_manifest.empty(),"ONT-only must not use SR templates");
    }
#endif
    auto specs=load_plan(c);for(auto&s:specs)if(s.kind!="NONE"){add(s.path,true);add(s.provenance,false);}
    std::ostringstream request;request<<"{\"schema\":1,\"implementation\":\"native-stage1\",\"binary_sha256\":"<<quote(sha256(exe))<<",\"assembler_sha256\":"<<quote(assembler_digest())<<",\"strategy\":"<<quote(c.strategy)<<",\"audit\":"<<quote(c.audit)<<",\"raw\":"<<quote(c.raw)<<",\"rounds\":"<<c.rounds<<",\"threads\":"<<c.threads<<",\"memory_gb\":"<<c.memory_gb<<",\"max_helper_bp_ratio\":"<<std::setprecision(17)<<c.max_helper_ratio<<",\"native_args\":"<<array(c.native)<<",\"input_sources\":[";
    bool first=true;for(auto&item:hashes){request<<(first?"":",")<<"{\"path\":"<<quote(item.first)<<",\"sha256\":"<<quote(item.second)<<"}";first=false;}request<<"]}\n";
#ifdef HYBRID_NATIVE_STAGE2
    if(c.auto_options.enabled){auto&o=c.auto_options;std::ostringstream options;options<<std::setprecision(17)<<o.budget.text()<<o.ont_mode<<'\n'<<configured_extend(o).text()<<o.copies_override<<'\t'<<o.cap_override<<'\t'<<o.max_new_bp_ratio<<'\t'<<o.max_total_bp_ratio<<'\n'<<c.raw_mode;
        auto text=request.str();text.replace(text.find("native-stage1"),13,"LeanAsm-v0.4");text.insert(text.size()-2,",\"v04_policy\":"+quote(leanasm_v04::policy().text()));text.insert(text.size()-2,",\"automatic_helper_generation\":true,\"effective_stage3_config\":"+quote(options.str())+",\"minia_memory_mb\":"+std::to_string(o.minia_memory_mb));request.str("");request<<text;}
#endif
    {auto text=request.str();text.insert(text.size()-2,",\"read_type\":"+quote(c.read_type)+",\"helper_chimera_protection\":"+std::string(c.helper_protection?"true":"false")+
        ",\"scaf\":"+std::string(c.scaf?"true":"false")+",\"telo\":"+std::string(c.telo?"true":"false")+",\"telo_motif\":"+quote(c.telo_motif));request.str("");request<<text;}
    if(c.public_hybrid) {
        auto text=request.str();
        text.insert(text.size()-2,",\"interface\":\"hybrid\",\"hic1\":"+quote(c.hic1.string())+
            ",\"hic2\":"+quote(c.hic2.string())+",\"hic_final_round_only\":true,\"n_hap\":"+std::to_string(c.haplotypes));
        request.str("");request<<text;
    }
    if(c.debug_primary_before_hic||(!c.public_hybrid&&!c.hic1.empty())) {
        auto text=request.str();
        std::string diagnostic=",\"debug_primary_before_hic\":"+std::string(c.debug_primary_before_hic?"true":"false");
        if(!c.public_hybrid)diagnostic+=",\"hic1\":"+quote(c.hic1.string())+",\"hic2\":"+quote(c.hic2.string());
        text.insert(text.size()-2,diagnostic);
        request.str("");request<<text;
    }
    bool owns=false;
    try {
        if(fs::exists(c.output/"run.json")){require(c.resume,"Output exists; use --hybrid-resume");require(read_text(c.output/"run.json")==request.str(),"Run inputs/config/binary changed; use a new output directory");}
        else {require(!c.resume,"No run to resume");atomic_write(c.output/"run.json",request.str());}
        owns=true;signal(SIGINT,signal_handler);signal(SIGTERM,signal_handler);
#ifdef HYBRID_NATIVE_STAGE2
        stage2_watch_child([](int pid){child_pid=pid;if(pid>0&&interrupted)kill(-pid,SIGTERM);});
#endif
        double begin=now();atomic_write(c.output/"CURRENT_STAGE","PREPARING_INPUTS\n");
        if(!c.raw_cache.empty()){auto link=c.output/"raw_store";if(fs::exists(link))require(canonical_path(link)==c.raw_cache,"Raw cache path changed");else fs::create_directory_symlink(c.raw_cache,link);}
        bool native_capture=false;
#ifdef HYBRID_NATIVE_STAGE2
        if(c.raw_mode=="native"&&c.auto_options.enabled&&!c.prepare_only&&!fs::exists(c.output/"raw_store/DONE")){
            require(c.raw_cache.empty(),"Shared raw cache cannot be initialized by a new run");
            atomic_write(c.output/"CURRENT_STAGE","round_00_ASSEMBLY_AND_RAW_CAPTURE\n");
            stage2_prepare(c.auto_options,c.output,c.raw,c.sr1,c.sr2,c.threads);
            std::vector<File> initial{{c.raw.string(),"RAW_ONT",hashes.at(c.raw),{0,0,""}}};
            auto rd=c.output/round_name(0);fs::create_directories(rd);run_worker(c,exe,rd,initial);
            require(fs::exists(c.output/"raw_store/DONE"),"Native assembly did not commit original reads");
            atomic_write(rd/"DONE",digest(input_json(0,initial)));native_capture=true;
        }
#endif
        RawReadStore raw(c.output/"raw_store");raw.build_or_load(c.raw,hashes.at(c.raw),c.resume||!c.raw_cache.empty()||native_capture,!native_capture&&!certified_raw_store);
        if(c.strategy=="joint"&&!fs::exists(c.output/"SR_INPUTS_VALIDATED")) {
            if(c.sr_pair_certificate.empty())validate_pair(c.sr1,c.sr2,"SR");
            atomic_write(c.output/"SR_INPUTS_VALIDATED",hashes.at(c.sr1)+"\t"+hashes.at(c.sr2));
        }
        atomic_write(c.output/"input_audit_reuse.json","{\"certified_files_reused\":"+std::to_string(reused.size())+
            ",\"raw_store_full_rescan_skipped\":"+(certified_raw_store?"true":"false")+
            ",\"raw_record_SHA_verified_on_fetch\":true,\"SR_pair_reused\":"+(c.sr_pair_certificate.empty()?"false":"true")+
            ",\"certificate\":"+quote(c.input_certificate.string())+",\"prior_SR_marker\":"+quote(c.sr_pair_certificate.string())+"}\n");
        std::set<std::string> names;uint64_t raw_bases=0;
        for(auto&e:raw.entries()){names.insert(e.name);raw_bases+=e.length;}
        std::map<std::string,Stats> stats;uint64_t helper_reads=0,helper_bases=0;
        for(auto&s:specs)if(s.kind!="NONE"){auto value=validate_helpers(s,raw,names);stats[s.path]=value;helper_reads+=value.reads;helper_bases+=value.bases;}
        require(raw.entries().size()+helper_reads<(1ULL<<28),"Native packed read ID limit exceeded");
        require(helper_bases<=static_cast<long double>(raw_bases)*c.max_helper_ratio,"Helper total bp safety budget exceeded");
        for(auto&item:stamps)require(item.second==stamp(item.first),"Source changed during preparation");
        atomic_write(c.output/"preparation.json","{\"raw_records\":"+std::to_string(raw.entries().size())+",\"raw_bases\":"+std::to_string(raw_bases)+",\"helper_records\":"+std::to_string(helper_reads)+",\"helper_bases\":"+std::to_string(helper_bases)+",\"seconds_this_invocation\":"+std::to_string(now()-begin)+",\"native_raw_capture_this_invocation\":"+(native_capture?"true":"false")+",\"helper_generator\":"+quote(c.auto_options.enabled?"native-cpp":"external-fixture")+",\"preloaded_helpers_only\":true}\n");
        atomic_write(c.output/"PREPARED",digest(request.str()));
#ifdef HYBRID_NATIVE_STAGE2
        if(c.auto_options.enabled)atomic_write(c.output/"algorithm.json","{\"engine\":\"full-native-replay\",\"detector\":\"legacy-thresholds\",\"budget\":"+quote(c.auto_options.budget.mode)+",\"ONT_generator\":"+quote(c.auto_options.ont_mode)+",\"SR_module_active\":"+(c.strategy=="joint"?"true":"false")+",\"SR_generator\":"+quote(c.strategy=="joint"?"pure-SR-novel-interval-five-layers":"not_applicable")+",\"automatic_stopping\":false,\"reference_used\":false}\n");
#endif
        if(c.prepare_only){atomic_write(c.output/"CURRENT_STAGE","PREPARED_NOT_ASSEMBLED\n");return 0;}
#ifdef HYBRID_NATIVE_STAGE2
        if(c.auto_options.enabled&&!native_capture){atomic_write(c.output/"CURRENT_STAGE","PREPARING_STAGE2\n");stage2_prepare(c.auto_options,c.output,c.raw,c.sr1,c.sr2,c.threads);}
#endif
        std::vector<File> files{{c.raw.string(),"RAW_ONT",hashes.at(c.raw),{raw.entries().size(),raw_bases,raw.ordered_fastq_hash()}}};
        for(unsigned round=0;round<=c.rounds;++round) {
            if(interrupted)throw std::runtime_error("Controller interrupted");
            std::vector<Spec> batch;for(auto&s:specs)if(s.round==round)batch.push_back(s);
#ifdef HYBRID_NATIVE_STAGE2
            if(round&&c.auto_options.enabled){
                atomic_write(c.output/"CURRENT_STAGE",round_name(round)+"_GENERATING\n");
                auto generated=stage2_generate(c.auto_options,c.output,c.output/round_name(round-1),c.output/round_name(round),raw,round,c.threads,c.strategy);
                for(auto&line:generated){auto f=fields(line);require(f.size()==3,"Bad native generator response");Spec s{round,f[0],f[1],f[2]};
                    if(s.kind!="NONE"){auto value=validate_helpers(s,raw,names);stats[s.path]=value;helper_reads+=value.reads;helper_bases+=value.bases;}batch.push_back(s);}
                require(raw.entries().size()+helper_reads<(1ULL<<28),"Native packed read ID limit exceeded");
                require(helper_bases<=static_cast<long double>(raw_bases)*c.max_helper_ratio,"Helper total bp safety budget exceeded");
            }
#endif
            if(round&&batch.empty()){atomic_write(c.output/"CURRENT_STAGE","WAITING_FOR_HELPER_GENERATOR\n");atomic_write(c.output/"state.json","{\"completed_augmentation_rounds\":"+std::to_string(round-1)+",\"status\":\"WAITING_FOR_HELPER_GENERATOR\",\"automatic_generation_implemented\":false}\n");return 3;}
            fs::path rd=c.output/round_name(round);fs::create_directories(rd);
            if(round){auto delta=commit_delta(rd,batch,stats);files.insert(files.end(),delta.begin(),delta.end());}
            for(auto&item:stamps)require(item.second==stamp(item.first),"Input source changed before worker");
            atomic_write(c.output/"CURRENT_STAGE",round_name(round)+"_ASSEMBLY\n");
            // NONE rounds are executed in stage1 to exercise real worker isolation.
            run_worker(c,exe,rd,files);
            if(c.public_hybrid&&round==c.rounds)
                for(auto& item:stamps)require(item.second==stamp(item.first),"Input source changed during final assembly");
            atomic_write(rd/"DONE",digest(input_json(round,files)));
            atomic_write(c.output/"state.json","{\"completed_augmentation_rounds\":"+std::to_string(round)+",\"status\":\"ROUND_COMMITTED\",\"reference_used\":false}\n");
        }
        publish_final(c);
        atomic_write(c.output/"ASSEMBLY_DONE",digest(request.str()));atomic_write(c.output/"CURRENT_STAGE","COMPLETE_EXTERNAL_HELPER_REPLAY\n");
#ifdef HYBRID_NATIVE_STAGE2
        if(c.auto_options.enabled)atomic_write(c.output/"CURRENT_STAGE","COMPLETE_NATIVE_HELPER_REPLAY\n");
#endif
        if(fs::exists(c.output/"FAILED"))fs::rename(c.output/"FAILED",c.output/("PREVIOUS_FAILED_"+std::to_string(uint64_t(now()))));
        // The assembly receipt stays valid if subsequent scaffolding fails.
    }catch(const std::exception&error){if(owns){
        if(fs::exists(c.output/"ASSEMBLY_DONE")) {
            unsigned n=1;fs::path old;do{old=c.output/("INVALIDATED_ASSEMBLY_DONE_"+std::to_string(n++));}while(fs::exists(old));
            fs::rename(c.output/"ASSEMBLY_DONE",old);
        }
        atomic_write(c.output/"FAILED",quote(error.what())+"\n");atomic_write(c.output/"CURRENT_STAGE","FAILED\n");
    }throw;}
    return c.scaffold?scaffold_final(c,c.output/"final"):0;
}
}
