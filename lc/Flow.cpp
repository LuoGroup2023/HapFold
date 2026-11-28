#include "SR.h"
#include "V04Policy.h"
#include "Extend.h"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <spawn.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>
extern char** environ;
namespace hybrid {
namespace {
std::function<void(int)>watch;
void external(const std::vector<std::string>&args,const fs::path&dir,const std::string&name){fs::create_directories(dir);auto marker=dir/(name+".DONE");std::string id=digest(array(args));if(fs::exists(marker)){require(read_text(marker)==id,"External stage configuration changed");return;}unsigned n=1;fs::path log;do{log=dir/(name+"."+std::to_string(n++)+".log");}while(fs::exists(log));
    atomic_write(dir/(name+".command.json"),"{\"argv\":"+array(args)+"}\n");std::vector<char*>argv;for(auto&a:args)argv.push_back(const_cast<char*>(a.c_str()));argv.push_back(nullptr);posix_spawn_file_actions_t act;posix_spawn_file_actions_init(&act);int fd=open(log.c_str(),O_WRONLY|O_CREAT|O_EXCL,0600);require(fd>=0,"Cannot open external log");posix_spawn_file_actions_adddup2(&act,fd,1);posix_spawn_file_actions_adddup2(&act,fd,2);posix_spawn_file_actions_addclose(&act,fd);posix_spawnattr_t attr;posix_spawnattr_init(&attr);posix_spawnattr_setflags(&attr,POSIX_SPAWN_SETPGROUP);posix_spawnattr_setpgroup(&attr,0);pid_t pid;auto start=std::chrono::steady_clock::now();int error=posix_spawn(&pid,args[0].c_str(),&act,&attr,argv.data(),environ);close(fd);posix_spawnattr_destroy(&attr);posix_spawn_file_actions_destroy(&act);require(!error,"External launch failed");if(watch)watch(pid);int status;struct rusage usage;pid_t result;do{result=wait4(pid,&status,0,&usage);}while(result<0&&errno==EINTR);if(watch)watch(0);require(result==pid,"External wait failed");int code=WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();atomic_write(dir/(name+".performance.json"),"{\"exit\":"+std::to_string(code)+",\"wall_seconds\":"+std::to_string(seconds)+",\"max_rss_kb\":"+std::to_string(usage.ru_maxrss)+"}\n");require(code==0,"External stage failed: "+name);atomic_write(marker,id);
}
void publish(const fs::path&p,const std::string&text){if(fs::exists(p))require(read_text(p)==text,"Committed stage2 metadata changed: "+p.string());else atomic_write(p,text);}
fs::path attempt(const fs::path&rd){require(fs::exists(rd/"ASSEMBLY_DONE"),"Previous native assembly is not committed");auto lines=table_rows(rd/"artifacts.tsv");require(!lines.empty(),"Empty assembly ledger");fs::path relative=lines[0][0];return rd/relative.begin()->string();}
void registry(const fs::path&p,const std::vector<Origin>&records){std::vector<std::string>rows;for(auto&r:records)rows.push_back(r.helper+"\t"+r.parent+"\t"+r.kind+"\t"+std::to_string(r.start)+"\t"+std::to_string(r.end)+"\t"+r.hash+"\t"+r.strand);write_table(p,"helper\tparent\tkind\traw_start\traw_end\tsequence_sha256\tstrand",rows);}
}
void stage2_watch_child(std::function<void(int)>value){watch=std::move(value);}
std::vector<fs::path> stage2_prepare(const AutoOptions&o,const fs::path&root,const fs::path&,const fs::path&r1,const fs::path&r2,unsigned threads){
    Policy policy=Policy::load(o.policy);if(o.copies_override)policy.copies=o.copies_override;if(o.cap_override)policy.cap=o.cap_override;
    fs::path dir=root/"stage2";fs::create_directories(dir);publish(dir/"policy.tsv",policy.text());
    publish(dir/"budget.tsv",o.budget.text());publish(dir/"extend_config.tsv",configured_extend(o).text());
    if(!fs::exists(dir/"empty_registry.tsv"))registry(dir/"empty_registry.tsv",{});
    if(!o.profile.empty()){std::map<std::string,std::string>meta;for(auto&r:table_rows(o.profile_manifest)){require(r.size()==2,"Profile manifest schema");meta[r[0]]=r[1];}require(meta["raw_sha256"]==o.raw_hash&&meta["profile_sha256"]==sha256(o.profile)&&meta["native_args_sha256"]==o.native_args_hash&&meta["scope"]=="raw_only","Raw profile lineage/config mismatch");std::vector<std::string>rows;for(auto&f:features(o.profile)){std::ostringstream row;row<<std::setprecision(17)<<f.name<<'\t'<<f.length<<'\t'<<f.mean<<'\t'<<f.high;rows.push_back(row.str());}fs::path tmp=dir/"profile_import.tsv";write_table(tmp,"read\tlength\tnative_mean_3_80\tnative_high_fraction",rows);publish(dir/"raw_features.tsv",read_text(tmp));publish(dir/"PROFILE_DONE",sha256(dir/"raw_features.tsv"));}
    else if(fs::exists(dir/"raw_features.tsv")){if(fs::exists(dir/"PROFILE_DONE"))require(sha256(dir/"raw_features.tsv")==read_text(dir/"PROFILE_DONE"),"Frozen raw profile changed");else{unsigned n=1;fs::path old;do{old=dir/("uncommitted_profile_"+std::to_string(n++));}while(fs::exists(old));fs::rename(dir/"raw_features.tsv",old);}}
    if(r1.empty())return {};
    fs::path templates=dir/"templates.fa";std::string sr1=o.sr1_hash.empty()?sha256(r1):o.sr1_hash,sr2=o.sr2_hash.empty()?sha256(r2):o.sr2_hash;
    if(!fs::exists(dir/"TEMPLATES_DONE")){
        fs::path source;
        if(!o.templates.empty()){require(!o.template_manifest.empty(),"SR template cache requires its pure-SR source manifest");std::map<std::string,std::string>m;for(auto&r:table_rows(o.template_manifest)){require(r.size()==2,"Template manifest schema");m[r[0]]=r[1];}require(m["kind"]=="pure_SR"&&m["R1_sha256"]==sr1&&m["R2_sha256"]==sr2&&m["templates_sha256"]==sha256(o.templates),"SR template/input lineage mismatch");source=o.templates;require(m["normalized"]=="1","Cache must preserve the frozen normalized template IDs");publish(templates,read_text(source));}
        else {fs::path previous;for(unsigned k:{41U,81U,121U}){std::vector<std::string>reads{canonical_path(r1),canonical_path(r2)};if(!previous.empty())for(int i=0;i<3;++i)reads.push_back(previous.string());std::string bank;for(auto&p:reads)bank+=p+"\n";auto prefix=dir/("minia.k"+std::to_string(k));atomic_write(prefix.string()+".reads.txt",bank);external({canonical_path(o.minia),"-in",prefix.string()+".reads.txt","-kmer-size",std::to_string(k),"-abundance-min","2","-out",prefix.string(),"-minimizer-size","10","-max-memory",std::to_string(o.minia_memory_mb),"-nb-cores",std::to_string(threads)},dir,"minia_k"+std::to_string(k));previous=prefix.string()+".contigs.fa";require(fs::exists(previous),"Minia contigs missing");}
            source=previous;std::string normalized;uint64_t count=0;std::vector<std::string>orig;
            for(auto&item:fasta(source)){size_t start=0;while(start<item.second.size()){start=item.second.find_first_of("ACGTacgt",start);if(start==std::string::npos)break;size_t end=item.second.find_first_not_of("ACGTacgt",start);if(end==std::string::npos)end=item.second.size();if(end-start>=leanasm_v04::policy().read_min){std::string name="template_"+std::to_string(++count);normalized+=">"+name+"\n"+item.second.substr(start,end-start)+"\n";orig.push_back(name+"\t"+item.first+"\t"+std::to_string(start)+"\t"+std::to_string(end));}start=end;}}
            require(count>0,"Pure SR assembler produced no >=1kb templates");publish(templates,normalized);write_table(dir/"template_sources.tsv","template\tsource\tstart\tend",orig);
        }
        for(auto&item:fasta(templates))require(item.second.size()>=leanasm_v04::policy().read_min&&item.second.find_first_not_of("ACGTacgt")==std::string::npos,"Invalid normalized SR template");
        publish(dir/"templates.manifest.tsv","kind\tpure_SR\nR1_sha256\t"+sr1+"\nR2_sha256\t"+sr2+"\ntemplates_sha256\t"+sha256(templates)+"\nnormalized\t1\nsource\t"+canonical_path(source)+"\n");publish(dir/"TEMPLATES_DONE",sha256(templates));
    }else require(read_text(dir/"TEMPLATES_DONE")==sha256(templates),"SR template cache changed");
    for(auto preset:{o.read_preset(),std::string("asm10")}) {
        auto index=dir/(preset+".mmi");
        if(!o.sr_index_cache.empty()) {
            auto source=fs::path(canonical_path(o.sr_index_cache/(preset+".mmi")));
            if(fs::exists(index))require(canonical_path(index)==source.string(),"Imported SR index path changed");
            else fs::create_symlink(source,index);
            std::map<std::string,std::string>meta;for(auto&row:table_rows(o.sr_index_manifest))meta[row[0]]=row[1];
            publish(index.string()+".sha256",meta.at(preset+"_sha256"));
            publish(dir/("index_"+preset+".IMPORTED.json"),"{\"source\":"+quote(source.string())+
                    ",\"sha256\":"+quote(meta.at(preset+"_sha256"))+",\"read_only_reuse\":true}\n");
        } else {
            external({canonical_path(o.minimap),"-x",preset,"-t",std::to_string(threads),"-d",index.string(),templates.string()},dir,"index_"+preset);
            require(fs::exists(index),"Missing SR minimap index");auto mark=index.string()+".sha256";
            if(fs::exists(mark))require(read_text(mark)==sha256(index),"SR index checksum mismatch");else atomic_write(mark,sha256(index));
        }
    }
    return {};
}
void stage2_context(const AutoOptions&o,const fs::path&root,const fs::path&rd,const fs::path&observations){
    if(!o.enabled)return;auto round=integer(rd.filename().string().substr(6),"round");fs::path reg=round?rd/"generator/registry.tsv":root/"stage2/empty_registry.tsv";
    atomic_write(observations/"stage2.tsv","root\t"+root.string()+"\nraw_store\t"+(root/"raw_store").string()+"\nraw_sha256\t"+o.raw_hash+"\npolicy\t"+(root/"stage2/policy.tsv").string()+"\nprofile\t"+(root/"stage2/raw_features.tsv").string()+"\nregistry\t"+reg.string()+"\nround\t"+std::to_string(round)+"\nstrategy\t"+o.strategy+"\nbudget\t"+(root/"stage2/budget.tsv").string()+"\nont_mode\t"+o.ont_mode+"\nextend_config\t"+(root/"stage2/extend_config.tsv").string()+"\n");
}
std::vector<std::string> stage2_generate(const AutoOptions&o,const fs::path&root,const fs::path&previous,
        const fs::path&next,RawReadStore&raw,unsigned round,unsigned threads,const std::string&strategy) {
    fs::path out=next/"generator";
    if(fs::exists(out)&&!fs::exists(out/"DONE")&&!fs::is_empty(out)) {
        unsigned n=1;fs::path old;
        do{old=next/("uncommitted_generator_"+std::to_string(n++));}while(fs::exists(old));
        fs::rename(out,old);
    }
    fs::create_directories(out);
    auto policy=Policy::load(root/"stage2/policy.tsv");auto run=attempt(previous);
    auto detect=run/"observations/detection",extension=run/"observations/extend";
    require(read_text(root/"stage2/PROFILE_DONE")==sha256(root/"stage2/raw_features.tsv"),"Raw profile changed");
    auto prior=round==1?root/"stage2/empty_registry.tsv":previous/"generator/registry.tsv";
    auto reg=origins(prior);std::set<std::string>ids;std::map<std::string,unsigned>dose;
    uint64_t old_bases=0,raw_bases=0;
    for(auto&r:reg){ids.insert(r.helper);old_bases+=r.end-r.start;if(r.kind!="SR_sequence"&&r.kind!="SR_HELPER")++dose[r.parent];}
    for(auto&e:raw.entries())raw_bases+=e.length;
    auto safety=[&](uint64_t added){
        atomic_write(out/"safety.json","{\"raw_bases\":"+std::to_string(raw_bases)+",\"previous_helper_bases\":"+std::to_string(old_bases)+
            ",\"proposed_new_bases\":"+std::to_string(added)+",\"max_new_ratio\":"+std::to_string(o.max_new_bp_ratio)+
            ",\"max_total_ratio\":"+std::to_string(o.max_total_bp_ratio)+",\"action\":\"fail_before_commit_if_exceeded\"}\n");
        require(added<=static_cast<long double>(raw_bases)*o.max_new_bp_ratio,"New helper bp safety budget exceeded; no helpers committed");
        require(old_bases+static_cast<long double>(added)<=static_cast<long double>(raw_bases)*o.max_total_bp_ratio,
                "Total helper bp safety budget exceeded; no helpers committed");
    };
    long double available=std::min(static_cast<long double>(raw_bases)*o.max_new_bp_ratio,
        static_cast<long double>(raw_bases)*o.max_total_bp_ratio-old_bases);
    require(available>=0,"Previous helpers exceed total bp safety budget");
    uint64_t allowed=uint64_t(std::min<long double>(available,UINT64_MAX));
    std::string dependency=sha256(detect/"selected_ONT.tsv")+sha256(detect/"selected_SR.tsv")+sha256(prior)+
        sha256(root/"stage2/policy.tsv")+sha256(root/"stage2/budget.tsv")+sha256(root/"stage2/extend_config.tsv")+o.ont_mode+(o.read_type=="hifi"?"\nhifi":"");
    if(o.ont_mode=="extend")dependency+=sha256(extension/"plan.tsv")+sha256(extension/"segments.tsv");
    auto specs=[&](){std::vector<std::string>result;
        for(auto kind:{std::string(o.ont_mode=="extend"?"ONT_HELPER":"ONT_COPY"),std::string("SR_HELPER")}) {
            auto file=out/(kind=="SR_HELPER"?"sr.fastq.gz":"ont.fastq.gz");
            if(fs::exists(file))result.push_back(kind+"\t"+file.string()+"\t"+file.string()+".provenance.tsv");
        }
        if(result.empty())result.push_back("NONE\t-\t-");return result;
    };
    if(fs::exists(out/"DONE")) {
        require(read_text(out/"DONE")==dependency,"Generator dependency changed");
        for(auto&r:table_rows(out/"artifacts.tsv")) {
            require(r.size()==2&&fs::path(r[0]).filename()==r[0],"Unsafe generator ledger");
            require(sha256(out/r[0])==r[1],"Generated artifact changed");
        }
        return specs();
    }
    auto selected=table_rows(detect/"selected_ONT.tsv");std::set<std::string>wanted;
    for(size_t i=1;i<selected.size();++i)wanted.insert(selected[i][0]);
    std::map<std::string,std::vector<std::string>>plans;SegmentIndex part_index;SourceReads corrected;
    if(o.ont_mode=="extend") {
        auto table=table_rows(extension/"plan.tsv");
        for(size_t i=1;i<table.size();++i)require(plans.emplace(table[i][0],table[i]).second,"Duplicate extend parent plan");
        require(plans.size()==wanted.size(),"Extend plan/selection mismatch");
        part_index=segment_index(extension/"segments.tsv");corrected=source_reads(extension/"sources.fastq.gz");
    }
    uint64_t planned_ont=0;
    for(auto&e:raw.entries())if(wanted.count(e.name)) {
        require(dose[e.name]<policy.cap,"Parent dose saturated");uint64_t length=e.length;
        if(o.ont_mode=="extend")length=integer(plans.at(e.name).at(6),"helper length");
        planned_ont+=length*std::min(policy.copies,policy.cap-dose[e.name]);
    }
    safety(planned_ont);
    std::vector<Origin>added;std::vector<std::string>provenance,segments;
    gzFile ont=gzopen((out/"ont.fastq.gz.partial").c_str(),"wb2");require(ont,"Cannot write ONT helpers");
    uint64_t actual_ont=0,extended_helpers=0;
    try {
        for(auto&e:raw.entries())if(wanted.count(e.name)) {
            Read read=raw.fetch(e.name);std::vector<Segment>parts{{e.name,0,e.length,'+'}};bool extend=false;
            if(o.ont_mode=="extend") {
                auto&plan=plans.at(e.name);parts=part_index.at(e.name);
                read=spell_helper(parts,raw,corrected);extend=plan[1]=="ONT_EXTEND";
                require(digest(read.sequence)==plan[3]&&digest(read.quality)==plan[4],"Extend spelling/source checksum mismatch");
            }
            unsigned copies=std::min(policy.copies,policy.cap-dose[e.name]);
            for(unsigned i=0;i<copies;++i) {
                char index[20];snprintf(index,sizeof index,"%02u",round);
                std::string name=(extend?"ext_":"iter_")+policy.tag+"_"+index+"_"+digest("20261024:"+e.name).substr(0,24)+"_c"+std::to_string(i+1);
                require(ids.insert(name).second,"Generated helper ID collision");Read copy{name,name,read.sequence,read.quality};
                write_gz(ont,copy.fastq());actual_ont+=read.sequence.size();extended_helpers+=extend;
                added.push_back({name,e.name,extend?"ONT_EXTEND":"original_full_length_exact_sequence_and_quality",digest(read.sequence),0,read.sequence.size(),'+'});
                provenance.push_back(name+"\t"+(extend?"ONT_EXTEND":"ONT_COPY")+"\t"+e.name+"\t0\t"+std::to_string(read.sequence.size())+"\t+");
                if(o.ont_mode=="extend") {
                    uint64_t pos=0;
                    for(unsigned j=0;j<parts.size();++j){auto&p=parts[j];segments.push_back(name+"\t"+std::to_string(j)+"\t"+p.source+"\t"+std::to_string(p.begin)+"\t"+std::to_string(p.end)+"\t"+p.strand+
                        "\t"+std::to_string(pos)+"\t"+std::to_string(pos+p.end-p.begin)+"\t"+p.basis);pos+=p.end-p.begin;}
                }
            }
        }
        int status=gzclose(ont);ont=nullptr;require(status==Z_OK,"ONT gzip close failed");
    }catch(...){if(ont)gzclose(ont);throw;}
    require(actual_ont==planned_ont,"ONT preflight size differs from generated reads");
    unsigned ont_count=added.size();
    if(ont_count) {
        fs::rename(out/"ont.fastq.gz.partial",out/"ont.fastq.gz");
        write_table(out/"ont.fastq.gz.provenance.tsv","helper\tkind\tparent\tstart\tend\tstrand",provenance);
        if(o.ont_mode=="extend"){
            write_table(out/"ont.fastq.gz.segments.tsv","helper\tpart\tsource\tsource_start\tsource_end\tstrand\thelper_start\thelper_end\tsequence_source",segments);
            fs::copy_file(extension/"source_edits.tsv",out/"ont.fastq.gz.source_edits.tsv");
            if(fs::exists(extension/"sources.fastq.gz"))fs::copy_file(extension/"sources.fastq.gz",out/"ont.fastq.gz.sources.fastq.gz");
        }
    }
    if(strategy=="joint") {
        std::set<std::string>sr_wanted;auto table=table_rows(detect/"selected_SR.tsv");
        for(size_t i=1;i<table.size();++i)sr_wanted.insert(table[i][0]);
        std::string records;for(auto&e:raw.entries())if(sr_wanted.count(e.name)){auto r=raw.fetch(e.name);r.header=r.name;records+=r.fastq();}
        auto queries=out/"queries.fastq";atomic_write(queries,records);auto dir=root/"stage2";
        external({canonical_path(o.minimap),"-x",o.read_preset(),"-c","--secondary=yes","-N","5","-t",std::to_string(threads),"-o",(out/"raw_ONT_to_SR.paf").string(),(dir/(o.read_preset()+".mmi")).string(),queries.string()},out,"map_ONT");
        external({canonical_path(o.minimap),"-x","asm10","-c","--secondary=yes","-N","5","-t",std::to_string(threads),"-o",(out/"graph_ends_to_SR.paf").string(),(dir/"asm10.mmi").string(),(detect/"anchors.fa").string()},out,"map_ends");
        auto sr=generate_sr(dir/"templates.fa",detect/"selected_SR.tsv",detect/"anchors.tsv",out/"raw_ONT_to_SR.paf",out/"graph_ends_to_SR.paf",reg,policy.sr_seed+round,out/"SR",allowed-actual_ont);
        if(!sr.empty()) {
            for(auto&r:sr)require(ids.insert(r.helper).second,"SR helper ID collision");
            fs::copy_file(out/"SR/new_helpers.fastq.gz",out/"sr.fastq.gz");
            publish(out/"sr.fastq.gz.provenance.tsv",read_text(out/"SR/provenance.tsv"));added.insert(added.end(),sr.begin(),sr.end());
        }
    }
    uint64_t bases=0;for(auto&r:added)bases+=r.end-r.start;safety(bases);
    reg.insert(reg.end(),added.begin(),added.end());registry(out/"registry.tsv",reg);
    atomic_write(out/"generation.json","{\"new_helpers\":"+std::to_string(added.size())+",\"new_ONT_helpers\":"+std::to_string(ont_count)+
        ",\"new_ONT_extend_helpers\":"+std::to_string(extended_helpers)+",\"new_SR_helpers\":"+std::to_string(added.size()-ont_count)+
        ",\"new_bases\":"+std::to_string(bases)+",\"cumulative_helpers\":"+std::to_string(reg.size())+
        ",\"independent_molecules_added\":0,\"reference_used\":false}\n");
    std::string ledger;
    for(auto name:{"registry.tsv","generation.json","safety.json","ont.fastq.gz","ont.fastq.gz.provenance.tsv","ont.fastq.gz.segments.tsv","ont.fastq.gz.sources.fastq.gz","ont.fastq.gz.source_edits.tsv","sr.fastq.gz","sr.fastq.gz.provenance.tsv"})
        if(fs::exists(out/name)){sync_file(out/name);ledger+=std::string(name)+"\t"+sha256(out/name)+"\n";}
    atomic_write(out/"artifacts.tsv",ledger);atomic_write(out/"DONE",dependency);return specs();
}
}
