// LeanAsm 0.5 native constrained scaffolding.
// Algorithm attribution and BSD-3-Clause notices: scaffolding/THIRD_PARTY.md.
#include "native_stage1/Support.h"
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <tuple>
#include <sys/file.h>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>

namespace leanasm { namespace scaffold {
namespace fs=hybrid::fs;
using hybrid::require;
using hybrid::quote;
using Tree=boost::property_tree::ptree;
using Key=std::pair<int,int>;
using Links=std::map<Key,double>;
Key key(int a,int b){return std::minmax(a,b);}
struct Node {int id; bool reverse=false;};
using Path=std::vector<Node>;
using Paths=std::vector<Path>;
struct Contig {std::string name,hap,sha;uint64_t length=0,offset=0,ns=0;};
struct Config {
    fs::path assembly,hap1,hap2,bam,hic1,hic2,contacts,telomeres,unitigs,haplotypes,out;
    fs::path native_hits,native_unitigs,native_hap1,native_hap2;
    std::string projection_policy="inter";
    unsigned max_projection_candidates=8;
    uint64_t native_min_span=75;
    uint64_t initial_min_links=0; // 0: any positive direct contact; optional stricter floor.
    std::string minimap2="minimap2",samtools="samtools",samblaster="samblaster",ncrf="NCRF",motif="CCCTAA";
    double inflation=1.8,confidence=1.2,phase_weight=.1,pair_weight=0,reassign_ratio=1.2;
    uint64_t endpoint_window=1000000,backbone_min=10000000,terminal_window=1000,repeat_min=500,min_links=20;
    unsigned threads=8,max_contigs=5000;
    bool no_telomeres=false,resume=false,paths_only=false;
};
struct State {
    Config cfg;std::vector<Contig> seq;std::map<std::string,int> index;
    std::map<std::string,std::vector<int>> aliases;
    Links full,ends;std::vector<std::tuple<int,int,double>> full_order;
    std::set<Key> blocked;std::map<int,int> partners;std::set<int> telo;
    std::vector<std::vector<int>> groups;Paths paths;
    uint64_t reassignments=0,extensions=0;
    std::map<std::string,uint64_t> stats;
    std::ofstream decisions;
};
Tree json_read(const fs::path& p){Tree t;boost::property_tree::read_json(p.string(),t);return t;}
void write(const fs::path& p,const std::string& text){hybrid::atomic_write(p,text);}
void stage(const State& s,const std::string& name){write(s.cfg.out/"CURRENT_STAGE",name+"\n");}
std::string text(const fs::path& p){return hybrid::read_text(p);}
std::string self_binary(){char b[8192];auto n=readlink("/proc/self/exe",b,sizeof(b)-1);require(n>0&&n<int(sizeof(b)-1),"Cannot locate LeanAsm binary");b[n]=0;return b;}
std::string executable(std::string name){
    if(name.find('/')!=std::string::npos){require(access(name.c_str(),X_OK)==0,"Executable missing: "+name);return fs::canonical(name).string();}
    const char* env=std::getenv("PATH");std::istringstream in(env?env:"");std::string part;
    while(std::getline(in,part,':')){auto p=fs::path(part.empty()?".":part)/name;if(access(p.c_str(),X_OK)==0)return fs::canonical(p).string();}
    throw std::runtime_error("Executable not found: "+name);
}
std::vector<std::string> split(const std::string& line,char sep='\t'){
    std::vector<std::string> result;std::string part;bool quoted=false;
    for(size_t i=0;i<line.size();++i){char c=line[i];if(c=='"'&&sep==','){
        if(quoted&&i+1<line.size()&&line[i+1]=='"'){part+='"';++i;}else quoted=!quoted;
    }else if(c==sep&&!quoted){result.push_back(part);part.clear();}else if(c!='\r')part+=c;}
    require(!quoted,"Unterminated CSV string");result.push_back(part);return result;
}
uint64_t number(const std::string& s){return hybrid::integer(s,"scaffolding integer");}
double positive_weight(const std::string& s){size_t used=0;double x=std::stod(s,&used);require(used==s.size()&&std::isfinite(x)&&x>0,"Invalid contact weight");return x;}
int resolve(const State& s,const std::string& name){
    auto it=s.index.find(name);if(it!=s.index.end())return it->second;
    auto a=s.aliases.find(name);if(a!=s.aliases.end()&&a->second.size()==1)return a->second[0];
    std::vector<int> prefixed;for(auto prefix:{"H1__","H2__"}){auto p=s.index.find(std::string(prefix)+name);if(p!=s.index.end())prefixed.push_back(p->second);}
    require(prefixed.size()==1,"Unknown or ambiguous contig: "+name);return prefixed[0];
}
std::string end_name(const State& s,int e){return s.seq.at(e/2).name+(e%2?"_T":"_H");}
int parse_end(const State& s,const std::string& name){
    require(name.size()>2&&name[name.size()-2]=='_'&&(name.back()=='H'||name.back()=='T'),"Invalid endpoint: "+name);
    auto it=s.index.find(name.substr(0,name.size()-2));require(it!=s.index.end(),"Unknown endpoint: "+name);return 2*it->second+(name.back()=='T');
}
Key join(const Node& a,const Node& b){return key(2*a.id+!a.reverse,2*b.id+b.reverse);}
Path reverse(Path p){std::reverse(p.begin(),p.end());for(auto& n:p)n.reverse=!n.reverse;return p;}
double contact(const Links& m,int a,int b){auto it=m.find(key(a,b));return it==m.end()?0:it->second;}
bool conflict(const State& s,const Path& a,const Path& b){for(auto x:a)for(auto y:b)if(s.blocked.count(key(x.id,y.id)))return true;return false;}
struct Lines {
    gzFile file;explicit Lines(const fs::path& p):file(gzopen(p.c_str(),"rb")){require(file,"Cannot open "+p.string());}
    ~Lines(){gzclose(file);}
    bool next(std::string& line){line.clear();char b[65536];while(gzgets(file,b,sizeof(b))){size_t n=std::strlen(b);line.append(b,n);if(n&&b[n-1]=='\n'){line.pop_back();if(!line.empty()&&line.back()=='\r')line.pop_back();return true;}}
        int err=0;const char* message=gzerror(file,&err);require(err==Z_OK||err==Z_STREAM_END,message?message:"gzip read error");return !line.empty();}
};
using RecordFn=std::function<void(const std::string&,std::string&)>;
void records(const fs::path& p,const RecordFn& consume){
    Lines in(p);std::string line,name,seq;bool fasta=false,started=false;
    while(in.next(line)){
        if(line.empty())continue;
        if(!started){fasta=line[0]=='>';started=true;}
        if(fasta){if(line[0]=='>'){if(!name.empty())consume(name,seq);seq.clear();std::istringstream h(line.substr(1));h>>name;require(!name.empty(),"Empty FASTA ID");}
            else{require(!name.empty(),"Missing FASTA header");seq+=line;}}
        else if(line.rfind("S\t",0)==0){auto f=split(line);require(f.size()>=3&&f[2]!="*","GFA requires sequence-bearing S records");consume(f[1],f[2]);}
    }
    if(fasta&&!name.empty())consume(name,seq);
}
std::map<std::string,size_t> header(const std::string& line,char sep){auto f=split(line,sep);std::map<std::string,size_t> h;for(size_t i=0;i<f.size();++i)require(h.emplace(f[i],i).second,"Duplicate table column");return h;}
std::string cell(const std::vector<std::string>& f,const std::map<std::string,size_t>& h,const std::string& k){auto it=h.find(k);require(it!=h.end()&&it->second<f.size(),"Missing table field: "+k);return f[it->second];}
void prepare(State& s){
    std::ofstream out(s.cfg.out/"data/input.fa",std::ios::binary);require(bool(out),"Cannot write prepared FASTA");
    auto add=[&](const fs::path& p,const std::string& prefix,const std::string& hap){records(p,[&](const std::string& name,std::string& seq){
        Contig c;c.name=prefix+name;c.hap=hap;
        require(!seq.empty()&&!s.index.count(c.name),"Empty or duplicated sequence: "+c.name);
        for(char x:c.name)require(std::isalnum(static_cast<unsigned char>(x))||std::strchr("_.:+-",x),"Unsupported sequence ID");
        for(char& x:seq){x=std::toupper(static_cast<unsigned char>(x));require(std::strchr("ACGTRYSWKMBDHVN",x),"Invalid input DNA");c.ns+=x=='N';}
        if(c.hap.empty()&&(c.name.rfind("H1__",0)==0||c.name.rfind("H2__",0)==0))c.hap=c.name.substr(0,2);
        c.length=seq.size();c.sha=hybrid::digest(seq);int id=s.seq.size();s.index[c.name]=id;s.aliases[name].push_back(id);
        out<<'>'<<c.name<<'\n';c.offset=out.tellp();for(size_t k=0;k<seq.size();k+=100000)out<<seq.substr(k,100000)<<'\n';s.seq.push_back(c);
    });};
    if(!s.cfg.assembly.empty())add(s.cfg.assembly,"","");else{add(s.cfg.hap1,"H1__","H1");add(s.cfg.hap2,"H2__","H2");}
    require(!s.seq.empty(),"No assembly sequences");require(s.seq.size()<=s.cfg.max_contigs,"Dense MCL contig limit exceeded; adjust --max-contigs with adequate memory");
    if(!s.cfg.haplotypes.empty()){
        for(auto& c:s.seq)c.hap.clear();
        std::ifstream in(s.cfg.haplotypes);std::string line;require(bool(std::getline(in,line)),"Empty haplotype table");auto h=header(line,'\t');std::set<int> seen;
        while(std::getline(in,line))if(!line.empty()){auto f=split(line);int n=resolve(s,cell(f,h,"contig"));require(seen.insert(n).second,"Duplicated haplotype label");s.seq[n].hap=cell(f,h,"haplotype");require(!s.seq[n].hap.empty(),"Empty haplotype label");}
    }
    std::ofstream inventory(s.cfg.out/"sequence_identity.tsv");inventory<<"contig\tlength\tsequence_sha256\thaplotype\n";
    for(const auto& c:s.seq)inventory<<c.name<<'\t'<<c.length<<'\t'<<c.sha<<'\t'<<c.hap<<'\n';
    require(bool(out)&&bool(inventory),"Input preparation write failure");
}

// Algorithms are compiled into this object; no Python or external clustering process.
#include "ScaffoldAlgorithms.inc"

void pipeline(const State& s,const std::string& label,const std::vector<std::vector<std::string>>& commands,const fs::path& output,const fs::path& input={}){
    std::ostringstream log;log<<'[';for(size_t i=0;i<commands.size();++i)log<<(i?",":"")<<hybrid::array(commands[i]);log<<"]\n";write(s.cfg.out/"logs"/(label+".command.json"),log.str());
    int previous=input.empty()?open("/dev/null",O_RDONLY):open(input.c_str(),O_RDONLY);require(previous>=0,"Cannot open pipeline input");std::vector<pid_t> children;
    for(size_t i=0;i<commands.size();++i){int fds[2]={-1,-1};bool last=i+1==commands.size();if(!last)require(pipe(fds)==0,"pipe failed");
        int dst=last?open(output.c_str(),O_WRONLY|O_CREAT|O_TRUNC,0664):fds[1];require(dst>=0,"Cannot create pipeline output");
        pid_t pid=fork();require(pid>=0,"fork failed");if(pid==0){
            dup2(previous,STDIN_FILENO);dup2(dst,STDOUT_FILENO);int err=open((s.cfg.out/"logs"/(label+".log")).c_str(),O_WRONLY|O_CREAT|O_APPEND,0664);if(err>=0){dup2(err,STDERR_FILENO);close(err);}
            close(previous);close(dst);if(!last)close(fds[0]);std::vector<char*> argv;for(const auto& v:commands[i])argv.push_back(const_cast<char*>(v.c_str()));argv.push_back(nullptr);execvp(argv[0],argv.data());_exit(127);
        }
        children.push_back(pid);close(previous);close(dst);previous=last?-1:fds[0];
    }
    bool ok=true;for(auto pid:children){int status=0;require(waitpid(pid,&status,0)==pid,"waitpid failed");ok&=WIFEXITED(status)&&WEXITSTATUS(status)==0;}require(ok,"Pipeline failed: "+label+"; see logs");
}
void terminal_evidence(State& s){
    if(!s.cfg.telomeres.empty()){
        std::ifstream in(s.cfg.telomeres);std::string line;require(bool(std::getline(in,line)),"Missing telomere table header");auto h=header(line,'\t');
        while(std::getline(in,line))if(!line.empty()){auto f=split(line);int id=resolve(s,cell(f,h,"contig"));auto side=cell(f,h,"end");require(side=="start"||side=="end","Invalid terminal side");require(cell(f,h,"sequence_sha256")==s.seq[id].sha,"Telomere/assembly sequence mismatch");s.telo.insert(2*id+(side=="end"));}
    }else if(!s.cfg.no_telomeres){
        std::ofstream out(s.cfg.out/"data/terminal_windows.fa");std::ifstream fa(s.cfg.out/"data/input.fa",std::ios::binary);
        auto fetch=[&](const Contig& c,uint64_t start,uint64_t length){std::string seq;while(length){uint64_t n=std::min(length,100000-start%100000);fa.seekg(c.offset+start+start/100000);std::string b(n,' ');fa.read(&b[0],n);require(uint64_t(fa.gcount())==n,"Prepared FASTA read failure");seq+=b;length-=n;start+=n;}return seq;};
        for(size_t i=0;i<s.seq.size();++i){auto& c=s.seq[i];auto len=std::min(c.length,s.cfg.terminal_window);out<<">edge"<<2*i<<'\n'<<fetch(c,0,len)<<"\n>edge"<<2*i+1<<'\n'<<fetch(c,c.length-len,len)<<'\n';}out.close();
        auto ncrf=s.cfg.out/"data/ncrf.txt";pipeline(s,"ncrf",{{s.cfg.ncrf,"--stats=events","--minlength="+std::to_string(s.cfg.repeat_min),s.cfg.motif}},ncrf,s.cfg.out/"data/terminal_windows.fa");
        std::ifstream in(ncrf);std::string line;bool eof=false;std::vector<std::string> block;
        auto flush=[&](){if(block.empty())return;require(block.size()==2,"Incomplete NCRF alignment");std::istringstream row(block[0]);std::string n,sz,bp,range,dna;require(bool(row>>n>>sz>>bp>>range>>dna)&&n.rfind("edge",0)==0,"Invalid NCRF sequence row");int e=number(n.substr(4));require(e>=0&&e<int(2*s.seq.size()),"Unknown NCRF edge");s.telo.insert(e);block.clear();};
        while(std::getline(in,line)){if(line=="# ncrf end-of-file"){flush();eof=true;}else if(line.empty())flush();else if(line[0]!='#'){require(!eof,"NCRF text after EOF");block.push_back(line);}}flush();require(eof,"Truncated NCRF output");
    }
    std::ofstream out(s.cfg.out/"telomeres.tsv");out<<"contig\tend\tsequence_sha256\n";for(int e:s.telo)out<<s.seq[e/2].name<<'\t'<<(e%2?"end":"start")<<'\t'<<s.seq[e/2].sha<<'\n';
}
void import_contacts(State& s,const fs::path& file){
    auto t=json_read(file);require(t.get<std::string>("schema")=="1","Unsupported contacts schema");require(t.get<uint64_t>("endpoint_window")==s.cfg.endpoint_window,"Contact cache window mismatch");
    std::set<int> seen;for(const auto& row:t.get_child("sequence_identity")){auto it=s.index.find(row.first);require(it!=s.index.end(),"Unknown cached contig");int id=it->second;require(seen.insert(id).second,"Duplicate cached contig");require(row.second.get<uint64_t>("length")==s.seq[id].length&&row.second.get<std::string>("sha256")==s.seq[id].sha,"Contact cache sequence identity mismatch");}require(seen.size()==s.seq.size(),"Incomplete cache sequence inventory");
    auto load=[&](const std::string& field,bool end){for(const auto& row:t.get_child(field)){std::vector<std::string> f;for(const auto& v:row.second)f.push_back(v.second.get_value<std::string>());require(f.size()==3,"Invalid contact row");
        int a=end?parse_end(s,f[0]):resolve(s,f[0]),b=end?parse_end(s,f[1]):resolve(s,f[1]);double n=positive_weight(f[2]);require(a!=b,"Invalid/self contact");auto& dest=end?s.ends:s.full;require(dest.emplace(key(a,b),n).second,"Duplicated contact edge");if(!end)s.full_order.emplace_back(a,b,n);}};
    load("full",false);load("endpoints",true);
}
struct SamRead {std::string name,ref,mref;int flag=0,mapq=0,nm=-1;uint64_t pos=0,mpos=0,end=0;};
uint64_t reference_span(const std::string& cigar){uint64_t n=0,total=0;for(char c:cigar){if(std::isdigit(c))n=n*10+c-'0';else{require(n>0,"Invalid CIGAR");if(std::strchr("MDN=X",c))total+=n;else require(std::strchr("ISHP",c),"Unknown CIGAR operation");n=0;}}require(!n,"Truncated CIGAR");return total;}
void bam_contacts(State& s){
    fs::path bam=s.cfg.bam;auto ts=std::to_string(s.cfg.threads);
    if(bam.empty()){
        bam=s.cfg.out/"data/mapped.bam";
        pipeline(s,"map_hic",{{s.cfg.minimap2,"-I","16G","-ax","sr","-t",ts,(s.cfg.out/"data/input.fa").string(),s.cfg.hic1.string(),s.cfg.hic2.string()},
                 {s.cfg.samblaster},{s.cfg.samtools,"view","-b","-F","3340","-"}},bam);
    }
    auto grouped=s.cfg.out/"data/queryname.bam";
    pipeline(s,"queryname_sort",{{s.cfg.samtools,"sort","-n","-@",ts,"-T",(s.cfg.out/"data/sort_tmp").string(),"-o",grouped.string(),bam.string()}},s.cfg.out/"logs/queryname_sort.stdout");
    std::vector<std::string> argv{s.cfg.samtools,"view","-h",grouped.string()};write(s.cfg.out/"logs/read_bam.command.json",hybrid::array(argv)+"\n");
    int fds[2];require(pipe(fds)==0,"BAM pipe failed");pid_t pid=fork();require(pid>=0,"fork failed");if(pid==0){close(fds[0]);dup2(fds[1],STDOUT_FILENO);close(fds[1]);std::vector<char*> a;for(auto& v:argv)a.push_back(&v[0]);a.push_back(nullptr);execvp(a[0],a.data());_exit(127);}close(fds[1]);FILE* stream=fdopen(fds[0],"r");require(stream,"fdopen failed");
    char* buffer=nullptr;size_t cap=0;std::vector<SamRead> pair;std::set<int> sq;std::string last;
    auto consume=[&](){if(pair.empty())return;++s.stats["query_groups"];if(pair.size()!=2){++s.stats["unpaired_groups"];return;}auto& a=pair[0];auto& b=pair[1];
        for(auto* r:{&a,&b})if((r->flag&3340)||!(r->flag&1)||r->mapq<1||r->nm<0||r->nm>=3){++s.stats["filtered_pairs"];return;}
        require(bool(a.flag&64)!=bool(b.flag&64)&&bool(a.flag&128)!=bool(b.flag&128),"Invalid mate flags");
        if(a.ref==b.ref)return;
        require(a.mref==b.ref&&b.mref==a.ref&&a.mpos==b.pos&&b.mpos==a.pos,"Inconsistent mate coordinates");
        int x=resolve(s,a.ref),y=resolve(s,b.ref);s.full[key(x,y)]++;++s.stats["inter_contig_pairs"];int ends[2],i=0;
        for(auto r:{&a,&b}){int id=resolve(s,r->ref);require(r->end<=s.seq[id].length&&r->pos<r->end,"BAM interval outside assembly");double flank=std::min(double(s.cfg.endpoint_window),s.seq[id].length/2.0);uint64_t center=(r->pos+r->end)/2;ends[i++]=center<=flank?2*id:center>=s.seq[id].length-flank?2*id+1:-1;}
        if(ends[0]>=0&&ends[1]>=0)s.ends[key(ends[0],ends[1])]++;
    };
    try{while(::getline(&buffer,&cap,stream)>=0){std::string line(buffer);if(!line.empty()&&line.back()=='\n')line.pop_back();if(line.rfind("@SQ\t",0)==0){auto f=split(line);std::string name;uint64_t len=0;for(auto& v:f){if(v.rfind("SN:",0)==0)name=v.substr(3);if(v.rfind("LN:",0)==0)len=number(v.substr(3));}int id=resolve(s,name);require(s.seq[id].name==name&&s.seq[id].length==len&&sq.insert(id).second,"BAM header mismatch");continue;}if(line.empty()||line[0]=='@')continue;
        auto f=split(line);require(f.size()>=11,"Malformed SAM row");SamRead r;r.name=f[0];r.flag=number(f[1]);if(r.flag&(256|2048))continue;
        if(!last.empty()&&last!=r.name){consume();pair.clear();}last=r.name;r.ref=f[2];r.mapq=number(f[4]);r.pos=number(f[3]);if(r.pos)--r.pos;r.end=r.pos+(f[5]=="*"?0:reference_span(f[5]));r.mref=f[6]=="="?r.ref:f[6];r.mpos=number(f[7]);if(r.mpos)--r.mpos;for(size_t i=11;i<f.size();++i)if(f[i].rfind("NM:i:",0)==0)r.nm=number(f[i].substr(5));pair.push_back(r);
    }consume();require(sq.size()==s.seq.size(),"BAM header missing sequences");}
    catch(...){free(buffer);fclose(stream);kill(pid,SIGTERM);waitpid(pid,nullptr,0);throw;}
    free(buffer);fclose(stream);int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"samtools BAM reading failed");
    for(auto& r:s.full)s.full_order.emplace_back(r.first.first,r.first.second,r.second);
}
void save_contacts(const State& s){
    std::ofstream o(s.cfg.out/"data/contacts.json");o<<std::setprecision(17)<<"{\"schema\":\"1\",\"endpoint_window\":"<<s.cfg.endpoint_window<<",\"sequence_identity\":{";bool comma=false;
    for(const auto& c:s.seq){o<<(comma?",":"")<<quote(c.name)<<":{\"length\":"<<c.length<<",\"sha256\":"<<quote(c.sha)<<'}';comma=true;}o<<"},\"full\":[";comma=false;
    for(auto [a,b,n]:s.full_order){o<<(comma?",":"")<<'['<<quote(s.seq[a].name)<<','<<quote(s.seq[b].name)<<','<<n<<']';comma=true;}o<<"],\"endpoints\":[";comma=false;
    for(auto& row:s.ends){o<<(comma?",":"")<<'['<<quote(end_name(s,row.first.first))<<','<<quote(end_name(s,row.first.second))<<','<<row.second<<']';comma=true;}o<<"]}\n";require(bool(o),"Contact cache write failed");
}
#include "NativeHicProjection.inc"
void outputs(State& s){
    std::ofstream paths(s.cfg.out/"paths.json"),agp(s.cfg.out/"scaffolds.agp"),member(s.cfg.out/"membership.tsv"),joins(s.cfg.out/"junctions.tsv"),fa;
    if(!s.cfg.paths_only)fa.open(s.cfg.out/"scaffolds.fa",std::ios::binary);
    std::ifstream source(s.cfg.out/"data/input.fa",std::ios::binary);
    agp<<"##agp-version 2.1\n";member<<"scaffold\tcomponent\torientation\tstart_0\tend_0\n";joins<<std::setprecision(17)<<"scaffold\tleft_end\tright_end\tHiC_contacts\n";paths<<'[';
    uint64_t two=0,n0=0,total_bases=0,join_count=0;std::set<int> used;
    const std::string alphabet="ACGTRYSWKMBDHVN",complement="TGCAYRSWMKVHDBN";
    auto emit=[&](const Contig& c,bool rev){uint64_t consumed=0;while(consumed<c.length){uint64_t count=std::min(uint64_t(100000),c.length-consumed),start=rev?c.length-consumed-count:consumed,left=count,pos=start;std::string seq;
        while(left){uint64_t n=std::min(left,100000-pos%100000);source.seekg(c.offset+pos+pos/100000);std::string b(n,' ');source.read(&b[0],n);require(uint64_t(source.gcount())==n,"Prepared FASTA read failure");seq+=b;left-=n;pos+=n;}
        if(rev){std::reverse(seq.begin(),seq.end());for(char& c:seq)c=complement.at(alphabet.find(c));}fa<<seq<<'\n';consumed+=count;}};
    for(size_t i=0;i<s.paths.size();++i){const auto& p=s.paths[i];require(!p.empty(),"Empty output path");std::ostringstream id;id<<"scaffold_"<<std::setw(3)<<std::setfill('0')<<i+1;std::string name=id.str();uint64_t offset=0,ns=0;int part=0;Path before;
        paths<<(i?",":"")<<'[';if(!s.cfg.paths_only)fa<<'>'<<name<<'\n';
        for(size_t j=0;j<p.size();++j){auto n=p[j];const auto& c=s.seq[n.id];require(used.insert(n.id).second,"Duplicate output sequence");require(!conflict(s,before,Path{n}),"Allelic output path conflict");
            if(j){auto e=join(p[j-1],n);double count=contact(s.ends,e.first,e.second);require(count>0&&!s.telo.count(e.first)&&!s.telo.count(e.second),"Unsupported/locked output join");joins<<name<<'\t'<<end_name(s,e.first)<<'\t'<<end_name(s,e.second)<<'\t'<<count<<'\n';agp<<name<<'\t'<<offset+1<<'\t'<<offset+100<<'\t'<<++part<<"\tU\t100\tscaffold\tyes\tproximity_ligation\n";offset+=100;ns+=100;++join_count;if(!s.cfg.paths_only)fa<<std::string(100,'N')<<'\n';}
            paths<<(j?",":"")<<'['<<quote(c.name)<<','<<quote(n.reverse?"-":"+")<<']';member<<name<<'\t'<<c.name<<'\t'<<(n.reverse?'-':'+')<<'\t'<<offset<<'\t'<<offset+c.length<<'\n';agp<<name<<'\t'<<offset+1<<'\t'<<offset+c.length<<'\t'<<++part<<"\tW\t"<<c.name<<"\t1\t"<<c.length<<'\t'<<(n.reverse?'-':'+')<<'\n';if(!s.cfg.paths_only)emit(c,n.reverse);ns+=c.ns;offset+=c.length;total_bases+=c.length;before.push_back(n);
        }
        paths<<']';bool both=s.telo.count(2*p.front().id+p.front().reverse)&&s.telo.count(2*p.back().id+!p.back().reverse);two+=both;n0+=both&&ns==0;
    }
    paths<<"]\n";require(used.size()==s.seq.size(),"Lost input sequence");require(bool(paths)&&bool(agp)&&bool(member)&&bool(joins)&&(s.cfg.paths_only||bool(fa)),"Output write failure");
    std::ostringstream summary;summary<<"{\"implementation\":\"native_cxx\",\"algorithm\":\"homolog-pair constrained MCL and bidirected endpoint forest\",\"mcl_inflation\":"<<s.cfg.inflation<<",\"endpoint_window\":"<<s.cfg.endpoint_window<<",\"confidence\":"<<s.cfg.confidence<<",\"pair_weight\":"<<s.cfg.pair_weight<<",\"scaffolds\":"<<s.paths.size()<<",\"joins\":"<<join_count<<",\"input_sequences\":"<<s.seq.size()<<",\"input_bases\":"<<total_bases<<",\"added_Ns\":"<<100*join_count<<",\"two_telomere_scaffold_candidates\":"<<two<<",\"two_telomere_N0_contig_candidates\":"<<n0<<",\"allelic_exclusions\":"<<s.blocked.size()<<",\"partner_pairs\":"<<s.partners.size()/2<<",\"reassignment_moves\":"<<s.reassignments<<",\"extension_joins\":"<<s.extensions<<",\"reference_used\":false,\"structural_correctness_validated\":false,\"sequences_emitted\":"<<(s.cfg.paths_only?"false":"true")<<",\"allelic_constraints_enabled\":"<<(s.cfg.unitigs.empty()?"false":"true")<<"}\n";write(s.cfg.out/"summary.json",summary.str());
}
void help(){std::cout<<
"LeanAsm 0.5 native scaffolding\n"
"  leanasm scaffolding --hap1 HAP1.fa|gfa --hap2 HAP2.fa|gfa --hic1 R1.fq.gz --hic2 R2.fq.gz -o DIR\n"
"  leanasm scaffolding --assembly COMBINED.fa --bam HIC.bam -o DIR\n"
"  --contacts-json FILE   sequence-verified contact cache, alternative to BAM/Hi-C\n"
"  --native-hic-cache BIN --native-unitigs GFA   project native unitig Hi-C hits; no mapping\n"
"  --native-hap1-gfa GFA --native-hap2-gfa GFA   A-record sources when using --assembly\n"
"  --projection-policy inter|unique|fractional (default inter) --max-projection-candidates 8\n"
"  --native-min-span 75   minimum retained mapped span on each native end\n"
"  --initial-min-links N  optional initial contact floor (default 0: positive support)\n"
"  --unitig-map CSV       same-graph shared-unitig intervals for homolog exclusions\n"
"  --haplotypes TSV       contig/haplotype labels (automatic with --hap1/--hap2)\n"
"  --telomeres TSV        contig/end/sequence_sha256; otherwise run NCRF\n"
"  --no-telomeres         explicitly disable terminal locks\n"
"  --mcl-inflation 1.8 --endpoint-window 1000000 --confidence 1.2\n"
"  --backbone-min 10000000 --phase-weight 0.1 --pair-weight 0 --reassign-ratio 1.2\n"
"  --min-links 20         extra extension only; initial forest needs positive direct support\n"
"  --telo-motif CCCTAA --terminal-window 1000 --repeat-min 500\n"
"  --minimap2 PATH --samtools PATH --samblaster PATH --ncrf PATH\n"
"  -t 8 --max-contigs 5000 --resume --paths-only\n"
"No Python/clustering installation or reference is required. Terminal counts are candidates.\n";}
Config parse(int argc,char** argv){
    Config c;auto value=[&](int& i){require(i+1<argc,"Missing option value");return std::string(argv[++i]);};
    for(int i=2;i<argc;++i){std::string a=argv[i];
        if(a=="--assembly")c.assembly=value(i);else if(a=="--hap1")c.hap1=value(i);else if(a=="--hap2")c.hap2=value(i);
        else if(a=="--bam")c.bam=value(i);else if(a=="--contacts-json")c.contacts=value(i);else if(a=="--hic1"||a=="--h1")c.hic1=value(i);else if(a=="--hic2"||a=="--h2")c.hic2=value(i);
        else if(a=="--native-hic-cache")c.native_hits=value(i);else if(a=="--native-unitigs")c.native_unitigs=value(i);
        else if(a=="--native-hap1-gfa")c.native_hap1=value(i);else if(a=="--native-hap2-gfa")c.native_hap2=value(i);
        else if(a=="--projection-policy")c.projection_policy=value(i);else if(a=="--max-projection-candidates"){auto n=number(value(i));require(n<=1024,"Invalid projection cap");c.max_projection_candidates=n;}
        else if(a=="--native-min-span")c.native_min_span=number(value(i));
        else if(a=="--initial-min-links")c.initial_min_links=number(value(i));
        else if(a=="--unitig-map")c.unitigs=value(i);else if(a=="--haplotypes")c.haplotypes=value(i);else if(a=="--telomeres")c.telomeres=value(i);else if(a=="-o"||a=="--out")c.out=value(i);
        else if(a=="--minimap2")c.minimap2=value(i);else if(a=="--samtools")c.samtools=value(i);else if(a=="--samblaster")c.samblaster=value(i);else if(a=="--ncrf")c.ncrf=value(i);else if(a=="--telo-motif")c.motif=value(i);
        else if(a=="--mcl-inflation")c.inflation=std::stod(value(i));else if(a=="--confidence")c.confidence=std::stod(value(i));else if(a=="--phase-weight")c.phase_weight=std::stod(value(i));else if(a=="--pair-weight")c.pair_weight=std::stod(value(i));else if(a=="--reassign-ratio")c.reassign_ratio=std::stod(value(i));
        else if(a=="--endpoint-window")c.endpoint_window=number(value(i));else if(a=="--backbone-min")c.backbone_min=number(value(i));else if(a=="--terminal-window")c.terminal_window=number(value(i));else if(a=="--repeat-min")c.repeat_min=number(value(i));else if(a=="--min-links")c.min_links=number(value(i));
        else if(a=="--max-contigs"){auto n=number(value(i));require(n<=50000,"Invalid contig cap");c.max_contigs=n;}
        else if(a=="-t"||a=="--threads"){auto n=number(value(i));require(n<=1024,"Invalid thread count");c.threads=n;}
        else if(a=="--no-telomeres")c.no_telomeres=true;else if(a=="--paths-only")c.paths_only=true;else if(a=="--resume")c.resume=true;else throw std::runtime_error("Unknown scaffolding option: "+a);
    }
    require(!c.out.empty(),"Specify -o DIR");require(c.assembly.empty()?(!c.hap1.empty()&&!c.hap2.empty()):c.hap1.empty()&&c.hap2.empty(),"Use --assembly or both --hap1/--hap2");
    require(int(!c.bam.empty())+int(!c.contacts.empty())+int(!c.hic1.empty())+int(!c.native_hits.empty())==1,"Use exactly one of --bam, --contacts-json, --native-hic-cache or --hic1/--hic2");require(c.hic1.empty()==c.hic2.empty(),"Both Hi-C mates required");
    if(!c.native_hits.empty()){
        require(!c.native_unitigs.empty(),"Native Hi-C requires its exact mapping-unitig GFA");
        if(c.native_hap1.empty())c.native_hap1=c.hap1;
        if(c.native_hap2.empty())c.native_hap2=c.hap2;
        require(!c.native_hap1.empty()&&!c.native_hap2.empty(),"Native projection requires both hap GFA A-record sources");
    }else require(c.native_unitigs.empty()&&c.native_hap1.empty()&&c.native_hap2.empty(),"Native projection options require --native-hic-cache");
    require((c.projection_policy=="fractional"||c.projection_policy=="unique"||c.projection_policy=="inter")&&c.max_projection_candidates>0&&c.native_min_span>0,"Invalid projection policy/cap/span");
    require(!(c.no_telomeres&&!c.telomeres.empty()),"Conflicting telomere options");require(c.threads&&c.max_contigs&&c.endpoint_window&&c.backbone_min&&c.terminal_window&&c.repeat_min&&c.min_links,"Lengths/counts must be positive");require(c.repeat_min<=c.terminal_window,"Repeat minimum exceeds end window");
    for(double x:{c.inflation,c.confidence,c.phase_weight,c.pair_weight,c.reassign_ratio})require(std::isfinite(x),"Non-finite option");
    require(c.inflation>1&&c.confidence>=1&&c.phase_weight>=0&&c.phase_weight<=1&&c.pair_weight>=0&&c.reassign_ratio>=1,"Invalid MCL/confidence parameters");
    require(!c.motif.empty(),"Empty telomere motif");for(char& x:c.motif){x=std::toupper(x);require(std::strchr("ACGT",x),"Invalid telomere motif");}
    if(c.telomeres.empty()&&!c.no_telomeres)c.ncrf=executable(c.ncrf);
    if(c.contacts.empty()&&c.native_hits.empty())c.samtools=executable(c.samtools);
    if(!c.hic1.empty()){c.minimap2=executable(c.minimap2);c.samblaster=executable(c.samblaster);}
    c.out=fs::absolute(c.out);return c;
}
std::string fingerprint(const Config& c){
    std::ostringstream o;o<<std::setprecision(17)<<"{\"implementation\":\"native-cxx-v1\",\"binary_sha256\":"<<quote(hybrid::sha256(self_binary()))<<",\"parameters\":["<<c.inflation<<','<<c.confidence<<','<<c.phase_weight<<','<<c.pair_weight<<','<<c.reassign_ratio<<','<<c.endpoint_window<<','<<c.backbone_min<<','<<c.terminal_window<<','<<c.repeat_min<<','<<c.min_links<<','<<c.threads<<','<<c.max_contigs<<','<<c.paths_only<<','<<c.no_telomeres<<','<<quote(c.motif)<<"],\"inputs\":[";bool comma=false;
    for(auto p:{c.assembly,c.hap1,c.hap2,c.bam,c.hic1,c.hic2,c.contacts,c.telomeres,c.unitigs,c.haplotypes,c.native_hits,c.native_unitigs,c.native_hap1,c.native_hap2}){if(p.empty())continue;require(fs::is_regular_file(p),"Input missing: "+p.string());o<<(comma?",":"")<<'['<<quote(fs::canonical(p).string())<<','<<quote(hybrid::sha256(p))<<']';comma=true;}
    o<<"],\"native_projection_policy\":"<<quote(c.projection_policy)<<",\"max_projection_candidates\":"<<c.max_projection_candidates<<",\"native_min_span\":"<<c.native_min_span<<",\"initial_min_links\":"<<c.initial_min_links<<",\"tools\":[";comma=false;std::vector<std::string> tools;if(c.telomeres.empty()&&!c.no_telomeres)tools.push_back(c.ncrf);if(c.contacts.empty()&&c.native_hits.empty())tools.push_back(c.samtools);if(!c.hic1.empty()){tools.push_back(c.minimap2);tools.push_back(c.samblaster);}for(auto& p:tools){o<<(comma?",":"")<<'['<<quote(p)<<','<<quote(hybrid::sha256(p))<<']';comma=true;}o<<"]}\n";return o.str();
}
int main(int argc,char** argv){
    if(argc==2||(argc==3&&(std::string(argv[2])=="--help"||std::string(argv[2])=="-h"))){help();return 0;}
    if(argc==3&&std::string(argv[2])=="--version"){std::cout<<"LeanAsm 0.5.1 native scaffolding 1\n";return 0;}
    State s;s.cfg=parse(argc,argv);auto& c=s.cfg;std::string manifest=fingerprint(c);fs::create_directories(c.out);
    int lock=open((c.out/".lock").c_str(),O_RDWR|O_CREAT,0664);require(lock>=0&&flock(lock,LOCK_EX|LOCK_NB)==0,"Output is locked by another process");
    struct Lock {int fd;~Lock(){close(fd);}} guard{lock};auto receipt=c.out/"run.json";
    if(fs::exists(receipt)){require(c.resume,"Output already initialized; use identical options with --resume");require(text(receipt)==manifest,"Resume input/configuration/binary mismatch");if(fs::exists(c.out/"DONE.json")){auto done=json_read(c.out/"DONE.json");for(auto& row:done.get_child("outputs"))require(hybrid::sha256(c.out/row.first)==row.second.get_value<std::string>(),"Completed output hash mismatch: "+row.first);std::cout<<c.out.string()<<'\n';return 0;}}
    else {require(!c.resume,"No run to resume");for(auto& p:fs::directory_iterator(c.out))require(p.path().filename()==".lock","Output directory is not empty");for(auto name:{"data","logs","audit"})fs::create_directory(c.out/name);write(receipt,manifest);}
    std::map<fs::path,std::pair<uintmax_t,fs::file_time_type>> input_stats;for(auto p:{c.assembly,c.hap1,c.hap2,c.bam,c.hic1,c.hic2,c.contacts,c.telomeres,c.unitigs,c.haplotypes,c.native_hits,c.native_unitigs,c.native_hap1,c.native_hap2})if(!p.empty())input_stats[p]={fs::file_size(p),fs::last_write_time(p)};
    try{
        stage(s,"PREPARE_INPUTS");prepare(s);s.decisions.open(c.out/"constraint_rejections.tsv");s.decisions<<"left\tright\treason\n";
        stage(s,"TERMINAL_EVIDENCE");terminal_evidence(s);stage(s,"HIC_CONTACTS");
        const bool cached=c.resume&&fs::exists(c.out/"data/CONTACTS_DONE.json");
        if(!c.native_hits.empty()){
            stage(s,"PROJECT_NATIVE_UNITIG_HIC");
            auto index=native_unitig_index(s);
            native_build_projection(s,index);
            if(!cached)native_hic_contacts(s,index);
        }
        if(!c.contacts.empty())import_contacts(s,c.contacts);
        else if(cached){
            auto t=json_read(c.out/"data/CONTACTS_DONE.json");
            require(hybrid::sha256(c.out/"data/contacts.json")==t.get<std::string>("sha256"),"Corrupt contact cache");
            import_contacts(s,c.out/"data/contacts.json");
        }else if(c.native_hits.empty())bam_contacts(s);
        pair_evidence(s);
        save_contacts(s);write(c.out/"data/CONTACTS_DONE.json","{\"sha256\":"+quote(hybrid::sha256(c.out/"data/contacts.json"))+"}\n");
        stage(s,"PAIRED_MCL_GROUPING");s.groups=mcl_groups(s);reassign_small(s);stage(s,"BIDIRECTED_FOREST_SORT");sort_paths(s);extend_paths(s);s.decisions.close();
        stage(s,"OUTPUT_VALIDATION");outputs(s);for(auto& p:input_stats)require(fs::file_size(p.first)==p.second.first&&fs::last_write_time(p.first)==p.second.second,"Input changed during run");
        std::ostringstream done;done<<"{\"outputs\":{";bool comma=false;std::vector<std::string> files{"paths.json","scaffolds.agp","membership.tsv","junctions.tsv","summary.json","sequence_identity.tsv","telomeres.tsv","allelic_pairs.tsv","constraint_rejections.tsv","reassignments.tsv","extensions.tsv"};if(!c.paths_only)files.push_back("scaffolds.fa");for(auto& f:files){done<<(comma?",":"")<<quote(f)<<':'<<quote(hybrid::sha256(c.out/f));comma=true;}done<<"},\"reference_used\":false}\n";write(c.out/"DONE.json",done.str());stage(s,"COMPLETE");std::cout<<c.out.string()<<'\n';
    }catch(const std::exception& e){write(c.out/"audit"/("FAILED_"+std::to_string(std::chrono::system_clock::now().time_since_epoch().count())+".json"),"{\"error\":"+quote(e.what())+"}\n");stage(s,"FAILED");throw;}
    return 0;
}
} int scaffolding_main(int argc,char** argv){return scaffold::main(argc,argv);} }
