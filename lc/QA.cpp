#include "Extend.h"
#include <iostream>
#include <random>

namespace hybrid {
int stage3_budget_main(int argc,char**argv) {
    require(argc==4,"--hybrid-budget-count RATIO ELIGIBLE_COUNT");
    auto f=Fraction::parse(argv[2]);auto count=integer(argv[3],"eligible count");
    std::cout<<"{\"ratio\":"<<quote(f.text())<<",\"eligible\":"<<count<<",\"selected\":"<<f.ceiling(count)<<"}\n";return 0;
}
int stage3_spell_main(int argc,char**argv) {
    require(argc==3,"--hybrid-stage3-selftest OUTPUT_DIRECTORY");fs::path root=argv[2];require(!fs::exists(root),"Selftest needs a new output directory");fs::create_directories(root);
    unsigned assertions=0;auto check=[&](bool value,const std::string&why){require(value,"Stage3 selftest: "+why);++assertions;};
    check(Fraction::parse("0.25").ceiling(5)==2,"decimal ceil");
    check(Fraction::parse("16000/55598").ceiling(55598)==16000,"rational exactness");
    check(Fraction::parse("1/3").ceiling(UINT64_MAX)==UINT64_MAX/3,"wide multiplication");
    check(Fraction::parse("0").ceiling(99)==0&&Fraction::parse("1").ceiling(99)==99,"ratio endpoints");
    BudgetConfig bc;bc.mode="ratio";bc.ont=fractions("1/2");bc.sr=fractions("1");
    std::vector<std::string>eo{"A","B"},es{"A","B","dose_saturated"};
    auto b=choose_budget(bc,eo,es,1,1);check(b.ont.size()==1&&b.sr.size()==3,"independent denominators");
    atomic_write(root/"budget.json",b.json);
    bc.ont=fractions("1");check(choose_budget(bc,eo,es,1,1).ont.size()==2,"ratio selection has no historical absolute cap");
    auto header="round\tONT_eligible\tSR_eligible\tONT_selected\tSR_selected\tONT_eligible_sha256\tSR_eligible_sha256\tONT_selected_sha256\tSR_selected_sha256";
    write_table(root/"frozen.tsv",header,{"1\t2\t3\t1\t3\t"+names_hash(eo)+"\t"+names_hash(es)+"\t"+names_hash(b.ont)+"\t"+names_hash(b.sr)});
    bc.mode="frozen-replay";bc.manifest=root/"frozen.tsv";
    check(choose_budget(bc,eo,es,0,0).ont==b.ont,"strict frozen replay");
    bool rejected=false;try{choose_budget(bc,{"B","A"},es,0,0);}catch(...){rejected=true;}check(rejected,"strict replay rejects changed IDs/order");
    EditChain chain;EditStep step;step.before=100;step.after=101;step.operations={{0,20,0},{2,3,0},{0,20,0},{3,2,0},{0,58,0}};
    chain.steps.push_back(step);EditStep flip;flip.before=flip.after=101;flip.reverse=true;chain.steps.push_back(flip);
    uint64_t mapped=0;
    check(chain.project(68,mapped)&&mapped==30,"reverse and insertion/deletion projection");
    check(!chain.project(80,mapped),"inserted boundary is ambiguous");
    check(!chain.project(58,mapped),"deleted boundary is ambiguous");
    uint64_t lo=0,hi=0;check(chain.boundary(58,lo,hi)&&hi>=lo&&hi-lo==2,"deletion boundary represented as interval");
    check(parse_edit_chain(chain.audit()).apply(std::string(100,'C'))==chain.apply(std::string(100,'C')),"edit audit roundtrip");
    check(ExtendConfig{}.min_overlap==leanasm_v04::policy().read_min&&ExtendConfig{}.sequence_source=="raw"&&ExtendConfig{}.min_witnesses==2,"v0.3.1 defaults");
    check(chain.apply(std::string(100,'C'))==reverse_complement(std::string(20,'C')+"AAA"+std::string(78,'C')),"complete edit replay");
    auto aln=precise_alignment("ACGTCGATCGGATC","ACGTCGATCGGATCTTTG",64,true);
    check(aln.valid&&aln.query_consumed==14&&aln.target_consumed==14,"exact query endpoint CIGAR");
    std::mt19937 rng(20261026);std::string genome;for(unsigned i=0;i<22000;++i)genome+="ACGT"[rng()%4];
    {
        auto c=ExtendConfig{};auto q=genome.substr(6000,2000);
        auto exact=verified_seam(q,q,c);check(exact.valid&&exact.identity==1&&exact.exact_anchor>=20,"exact bounded CIGAR seam");
        auto substitutions=q;for(unsigned i=25;i<substitutions.size();i+=50)substitutions[i]=substitutions[i]=='A'?'C':'A';
        c.min_identity=.99;check(!verified_seam(q,substitutions,c).valid,"identity parameter rejects lower identity");
        c.min_identity=.95;check(verified_seam(q,substitutions,c).valid,"identity parameter allows supported identity");
        auto inserted=q;inserted.insert(1000,"ACGTA");c.max_indel=2;
        check(!verified_seam(q,inserted,c).valid,"CIGAR indel threshold effective");c.max_indel=100;
        check(verified_seam(q,inserted,c).valid,"CIGAR supports an insertion at the old offset seam");
        auto sparse=q;for(unsigned i=9;i<sparse.size();i+=10)sparse[i]=sparse[i]=='A'?'C':'A';
        c.min_identity=.9;check(!verified_seam(q,sparse,c).valid,"no stable exact anchor is rejected");
        check(!verified_seam(q.substr(0,50),q.substr(0,50),c).valid,"seam minimum span enforced");
    }
    std::vector<std::string>names{"A","B","C","W1","W2","D","D2"};
    std::vector<unsigned>start{5000,9000,1000,4500,4300,5000,4800},length{8000,8000,8000,10000,10400,8000,8400};
    std::vector<bool>reverse{false,true,false,false,false,false,false};std::vector<Read>records;
    std::string fastq;
    for(unsigned i=0;i<names.size();++i){std::string seq=genome.substr(start[i],length[i]);
        if(i>=5)for(unsigned g:{7000,7500,11000,11500})seq[g-start[i]]=seq[g-start[i]]=='A'?'C':'A';
        if(reverse[i])seq=reverse_complement(std::move(seq));
        if(i==1)seq.insert(6200,"TGA"); // Raw insertion corrected away by the native edit map below.
        std::string quality;for(unsigned j=0;j<seq.size();++j)quality+=char(40+j%30);
        records.push_back({names[i],names[i],seq,quality});fastq+=records.back().fastq();}
    atomic_write(root/"raw.fastq",fastq);RawReadStore raw(root/"raw_store");raw.build_or_load(root/"raw.fastq",sha256(root/"raw.fastq"),false);
    auto spelled=spell_helper({{"B",5,100,'-'},{"A",0,8000,'+'}},raw);
    auto q=records[1].quality.substr(5,95);std::reverse(q.begin(),q.end());
    check(spelled.sequence.substr(0,95)==reverse_complement(records[1].sequence.substr(5,95))&&spelled.quality.substr(0,95)==q,"reverse segment quality provenance");
    All_reads r{};r.total_reads=names.size();std::vector<uint64_t>read_length(length.begin(),length.end()),read_size=read_length;
    std::vector<uint64_t>name_index{0};std::string all_names;for(auto&name:names){all_names+=name;name_index.push_back(all_names.size());}
    std::vector<uint8_t*>packed(names.size(),nullptr);std::vector<uint64_t*>nsite(names.size(),nullptr);std::vector<uint8_t>flags(names.size(),NON_TRIO);
    for(unsigned i=0;i<names.size();++i){packed[i]=static_cast<uint8_t*>(calloc(length[i]/4+1,1));auto seq=records[i].sequence;
        if(i==1)seq.erase(6200,3);
        ha_compress_base(packed[i],&seq[0],seq.size(),&nsite[i],0);}
    std::vector<std::vector<ma_hit_t>>fwd(names.size()),bad(names.size());
    auto make=[&](unsigned a,unsigned b){uint64_t lo=std::max(start[a],start[b]),hi=std::min(start[a]+length[a],start[b]+length[b]);ma_hit_t h{};
        uint64_t qs=lo-start[a],qe=hi-start[a],ts=lo-start[b],te=hi-start[b];
        if(reverse[a]){auto x=qs;qs=length[a]-qe;qe=length[a]-x;}
        if(reverse[b]){auto x=ts;ts=length[b]-te;te=length[b]-x;}
        h.qns=(uint64_t(a)<<32)|qs;h.qe=qe;h.tn=b;h.ts=ts;h.te=te;h.rev=reverse[a]^reverse[b];h.ml=1;h.no_l_indel=1;h.el=1;return h;};
    for(unsigned a=0;a<names.size();++a)for(unsigned b=0;b<names.size();++b)if(a!=b&&std::max(start[a],start[b])<std::min(start[a]+length[a],start[b]+length[b])) {
        auto h=make(a,b);if((a>=5)!=(b>=5)){h.ml=0;bad[a].push_back(h);}else fwd[a].push_back(h);}
    std::vector<ma_hit_t_alloc>sources(names.size()),opposite(names.size());
    for(unsigned i=0;i<names.size();++i){sources[i]={};sources[i].buffer=fwd[i].data();sources[i].length=sources[i].size=fwd[i].size();
        opposite[i]={};opposite[i].buffer=bad[i].data();opposite[i].length=opposite[i].size=bad[i].size();}
    r.read_sperate=packed.data();r.read_length=read_length.data();r.read_size=read_size.data();r.N_site=nsite.data();r.name=&all_names[0];r.name_index=name_index.data();r.trio_flag=flags.data();r.paf=sources.data();r.reverse_paf=opposite.data();
    std::vector<ma_sub_t>cuts(names.size());for(unsigned i=0;i<names.size();++i){cuts[i]={};cuts[i].e=length[i];}
    asm_opt.max_hang_Len=1000;asm_opt.max_hang_rate=.8;asm_opt.min_overlap_Len=50;
    write_table(root/"detection/selected_ONT.tsv","parent",{"A"});std::vector<EditChain>edits(names.size());std::vector<Feature>profile;
    EditStep correction;correction.before=8003;correction.after=8000;correction.operations={{0,6200,0},{3,3,0},{0,1800,0}};
    edits[1].steps.push_back(correction);
    for(unsigned i=0;i<names.size();++i)profile.push_back({names[i],length[i],10,0});
    {
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"extend");
        auto plan=table_rows(root/"extend/plan.tsv");check(plan.size()==2&&plan[1][1]=="ONT_EXTEND","de novo phased extension accepted");
        auto parts=read_segments(root/"extend/segments.tsv","A");auto h=spell_helper(parts,raw);
        check(parts.size()==3&&h.sequence==genome.substr(1000,16000),"raw CIGAR splice restores the known contiguous source and reverse neighbor");
        check(parts[1].begin>0&&parts[1].end<8000,"both splice cuts lie inside verified anchor overlap");
    }
    {
        auto config=ExtendConfig{};config.sequence_source="corrected";
        ExtendSnapshot snapshot(&r,raw,edits,config,profile);snapshot.write(cuts.data(),root/"detection",root/"corrected");
        auto parts=read_segments(root/"corrected/segments.tsv","A");auto sources=source_reads(root/"corrected/sources.fastq.gz");auto h=spell_helper(parts,raw,sources);
        check(h.sequence==genome.substr(1000,16000)&&h.quality==std::string(16000,'5'),"corrected helper removes raw insertion with explicit synthetic quality");
        for(auto&row:table_rows(root/"corrected/source_edits.tsv"))if(row[0]=="B")check(parse_edit_chain(row[1]).apply(records[1].sequence)==sources.at("B").sequence,"corrected donor replay");
    }
    {
        flags[0]=FATHER;flags[1]=flags[2]=MOTHER;
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"phase_conflict");
        check(table_rows(root/"phase_conflict/plan.tsv")[1][1]=="ONT_COPY","explicit phase conflict rejects extension");
        for(auto&f:flags)f=NON_TRIO;
    }
    {
        auto repetitive=profile;repetitive[1].high=repetitive[2].high=.3;
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},repetitive);snapshot.write(cuts.data(),root/"detection",root/"repeat_conflict");
        check(table_rows(root/"repeat_conflict/plan.tsv")[1][1]=="ONT_COPY","repeat ambiguity rejects extension");
    }
    {
        auto saved=opposite[0];auto conflict_hits=bad[0];auto h=make(0,1);h.ml=0;h.el=0;conflict_hits.push_back(h);opposite[0].buffer=conflict_hits.data();opposite[0].length=conflict_hits.size();
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"native_inconsistent");
        bool rejected=false;for(auto&row:table_rows(root/"native_inconsistent/evidence.tsv"))if(row[1]=="B")rejected=row[3]=="native_phase_conflict";
        check(rejected,"native inconsistent overlap is checked even without ml/el");opposite[0]=saved;
    }
    {
        for(auto&v:opposite)v.length=0;
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"unresolved");
        check(table_rows(root/"unresolved/plan.tsv")[1][1]=="ONT_EXTEND","lack of informative SNPs is not a conflict");
    }
    {
        for(auto&c:cuts)c.del=1;for(auto&s:sources)s.is_abnormal=2;
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"deleted_terminal");
        check(table_rows(root/"deleted_terminal/plan.tsv")[1][1]=="ONT_EXTEND","late graph deletion and terminal marker do not discard sequence evidence");
        for(auto&s:sources)s.is_abnormal=1;
        ExtendSnapshot oldflag(&r,raw,edits,ExtendConfig{},profile);oldflag.write(cuts.data(),root/"detection",root/"stale_internal_flag");
        check(table_rows(root/"stale_internal_flag/plan.tsv")[1][1]=="ONT_EXTEND","historical abnormal1 reevaluated with current coverage");
    }
    {
        auto c=ExtendConfig{};c.min_overlap=5000;ExtendSnapshot snapshot(&r,raw,edits,c,profile);snapshot.write(cuts.data(),root/"detection",root/"minimum_overlap");
        check(table_rows(root/"minimum_overlap/plan.tsv")[1][1]=="ONT_COPY","configurable overlap threshold enforced");
    }
    {
        auto saved=sources[0].length;std::vector<ma_hit_t>only;
        for(auto&h:fwd[0])if(h.tn==1||h.tn==2)only.push_back(h);sources[0].buffer=only.data();sources[0].length=only.size();
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"BAC_uncovered");
        check(table_rows(root/"BAC_uncovered/plan.tsv")[1][1]=="ONT_COPY","zero independent witnesses force copy fallback");
        sources[0].buffer=fwd[0].data();sources[0].length=saved;
    }
    {
        auto c=ExtendConfig{};c.min_witnesses=100;
        ExtendSnapshot snapshot(&r,raw,edits,c,profile);snapshot.write(cuts.data(),root/"detection",root/"insufficient_witnesses");
        check(table_rows(root/"insufficient_witnesses/plan.tsv")[1][1]=="ONT_COPY","min_witnesses is an actual generation gate");
    }
    {
        auto c=ExtendConfig{};c.min_BAC_witnesses=100;
        ExtendSnapshot snapshot(&r,raw,edits,c,profile);snapshot.write(cuts.data(),root/"detection",root/"BAC_no_joint_witnesses");
        check(read_segments(root/"BAC_no_joint_witnesses/segments.tsv","A").size()==2,"individually supported ends do not imply a BAC path");
    }
    {
        std::map<std::string,uint64_t>usage{{"A",8}};
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile,usage,1);snapshot.write(cuts.data(),root/"detection",root/"source_dose_saturated");
        check(table_rows(root/"source_dose_saturated/plan.tsv")[1][1]=="ONT_COPY","cumulative donor use is checked before another composite");
    }
    {
        auto bad_edits=edits;bad_edits[0].valid=false;
        ExtendSnapshot snapshot(&r,raw,bad_edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"invalid_edit_chain");
        check(table_rows(root/"invalid_edit_chain/plan.tsv")[1][1]=="ONT_COPY","invalid edit chain cannot spell an extended helper");
    }
    {
        // Native correction may reverse the stored sequence; spelling must still
        // follow the original biological read orientation and quality order.
        for(unsigned i=0;i<names.size();++i){auto seq=records[i].sequence;if(i==1)seq.erase(6200,3);seq=reverse_complement(std::move(seq));ha_compress_base(packed[i],&seq[0],seq.size(),&nsite[i],0);EditStep flip;flip.before=flip.after=length[i];flip.reverse=true;edits[i].steps.push_back(flip);}
        for(auto*lists:{&fwd,&bad})for(unsigned i=0;i<lists->size();++i)for(auto&h:lists->at(i)){
            auto qs=Get_qs(h),qe=h.qe,ts=h.ts,te=h.te;h.qns=(uint64_t(i)<<32)|(length[i]-qe);h.qe=length[i]-qs;h.ts=length[h.tn]-te;h.te=length[h.tn]-ts;
        }
        ExtendSnapshot snapshot(&r,raw,edits,ExtendConfig{},profile);snapshot.write(cuts.data(),root/"detection",root/"native_reversed");
        auto h=spell_helper(read_segments(root/"native_reversed/segments.tsv","A"),raw);
        check(h.sequence==genome.substr(1000,16000),"reversed native coordinates retain the CIGAR-verified contiguous raw spelling");
    }
    for(auto p:packed)free(p);for(auto p:nsite)free(p);
    atomic_write(root/"SELFTEST_PASS.json","{\"assertions\":"+std::to_string(assertions)+",\"success\":true,\"fixture_only\":true,\"reference_used_by_production\":false}\n");
    std::cout<<"v0.4 selftest PASS: "<<assertions<<" assertions\n";return 0;
}
}
