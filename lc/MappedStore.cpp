#include "ReadStore.h"
#include <algorithm>
#include <chrono>
#include <cstring>
#include <fcntl.h>
#include <sstream>
#include <sys/file.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace hybrid {
namespace {
constexpr uint64_t BLOCK=64ULL<<20;
void put64(std::string& s,uint64_t n){for(unsigned i=0;i<8;++i)s.push_back(char(n>>(i*8)));}
uint64_t get64(const char* p){uint64_t n=0;for(unsigned i=0;i<8;++i)n|=uint64_t(static_cast<unsigned char>(p[i]))<<(i*8);return n;}
void put32(std::string& s,uint32_t n){for(unsigned i=0;i<4;++i)s.push_back(char(n>>(i*8)));}
uint32_t get32(const char*p){uint32_t n=0;for(unsigned i=0;i<4;++i)n|=uint32_t(static_cast<unsigned char>(p[i]))<<(i*8);return n;}
double seconds(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
}

struct CaptureState {
    int fd=-1,lock=-1;void* map=nullptr;uint64_t offset=0,position=0,bases=0;
    std::string input_hash;Hash data_hash,ordered;std::ostringstream index;double start=seconds();bool failed=false;
    ~CaptureState(){if(map)munmap(map,BLOCK);if(fd>=0)close(fd);if(lock>=0)close(lock);}
    void append(const std::string& bytes){
        data_hash.add(bytes);size_t pos=0;
        while(pos<bytes.size()){
            if(!map||position-offset==BLOCK){if(map){require(munmap(map,BLOCK)==0,"Capture unmap failed");map=nullptr;}
                offset=position;require(ftruncate(fd,offset+BLOCK)==0,"Capture file growth failed");map=mmap(nullptr,BLOCK,PROT_READ|PROT_WRITE,MAP_SHARED,fd,offset);if(map==MAP_FAILED){map=nullptr;require(false,"Capture mmap failed");}}
            auto n=std::min<uint64_t>(bytes.size()-pos,BLOCK-(position-offset));memcpy(static_cast<char*>(map)+position-offset,bytes.data()+pos,n);position+=n;pos+=n;
        }
    }
};

void RawReadStore::begin_capture(const std::string& input_hash){
    require(!capture_&&entries_.empty(),"Raw capture already initialized");
    fs::create_directories(directory_.parent_path());
    auto state=std::make_shared<CaptureState>();state->lock=open((directory_.string()+".capture.lock").c_str(),O_CREAT|O_RDWR|O_CLOEXEC,0600);
    require(state->lock>=0&&flock(state->lock,LOCK_EX|LOCK_NB)==0,"Another native reader owns raw capture");
    require(!fs::exists(directory_/"DONE"),"Cannot overwrite committed immutable raw data");
    if(fs::exists(directory_)&&!fs::is_empty(directory_)){unsigned n=1;fs::path old;do{old=directory_.string()+".uncommitted_"+std::to_string(n++);}while(fs::exists(old));fs::rename(directory_,old);}
    if(!fs::is_directory(directory_))fs::create_directories(directory_);
    state->fd=open((directory_/"reads.packed.partial").c_str(),O_CREAT|O_EXCL|O_RDWR|O_CLOEXEC,0600);require(state->fd>=0,"Cannot create raw capture backing file");
    state->input_hash=input_hash;state->index<<"name\toffset\tpacked\tunpacked\tlength\tsha256\n";state->append("HYBRAW02");capture_=state;
    atomic_write(directory_/"CAPTURING","native first FASTQ length/count pass; no standalone decompression\n");
}

void RawReadStore::capture(const Read&r){
    require(bool(capture_),"No raw capture owner");auto&s=*capture_;auto L=r.sequence.size();
    struct Guard{CaptureState&s;bool success=false;~Guard(){if(!success)s.failed=true;}}guard{s};
    require(!r.name.empty()&&!r.header.empty()&&L>0&&L<(1ULL<<27)&&r.quality.size()==L,"Invalid native FASTQ record: "+r.name);
    require(entries_.size()<(1ULL<<28)-1&&names_.emplace(r.name,entries_.size()).second,"Duplicate raw read ID: "+r.name);
    std::string bits((L+3)/4,'\0'),exceptions;uint64_t count=0;bool ascii=false;
    static const std::string escaped="NacgtnRYSWKMBDHVryswkmbdhv";
    for(uint64_t i=0;i<L;++i){auto c=r.sequence[i];unsigned v;
        switch(c){case 'A':v=0;break;case 'C':v=1;break;case 'G':v=2;break;case 'T':v=3;break;default:v=4;}
        if(v<4)bits[i/4]|=char(v<<((i%4)*2));
        else {require(escaped.find(c)!=std::string::npos,"Invalid raw DNA character: "+r.name);if(!ascii){put64(exceptions,i);exceptions.push_back(c);++count;if(bits.size()+8+exceptions.size()>=L){ascii=true;exceptions.clear();}}}
    }
    std::string seq;
    if(ascii)seq=r.sequence;else{seq=std::move(bits);put64(seq,count);seq+=exceptions;}
    std::string runs;bool rle=true;
    for(size_t p=0;p<L;){unsigned char q=r.quality[p];require(q>=33&&q<=126,"Invalid raw quality: "+r.name);size_t e=p+1;while(e<L&&r.quality[e]==r.quality[p])++e;
        if(runs.size()+5>=L){rle=false;break;}put32(runs,e-p);runs.push_back(q);p=e;}
    // The fast RLE decision may stop early; validate all remaining quality bytes.
    for(unsigned char q:r.quality)require(q>=33&&q<=126,"Invalid raw quality: "+r.name);
    const auto&qual=rle?runs:r.quality;std::string record;
    put64(record,r.header.size());put64(record,L);put64(record,seq.size());put64(record,qual.size());put64(record,(ascii?1:0)|(rle?2:0));record+=r.header;record+=seq;record+=qual;
    auto text=r.fastq();s.ordered.add(text);Entry e{r.name,digest(text),s.position,record.size(),text.size(),L};s.append(record);s.bases+=L;
    s.index<<e.name<<'\t'<<e.offset<<'\t'<<e.packed<<'\t'<<e.unpacked<<'\t'<<e.length<<'\t'<<e.hash<<'\n';entries_.push_back(std::move(e));guard.success=true;
}

void RawReadStore::finish_capture(){
    require(bool(capture_)&&!capture_->failed&&!entries_.empty(),"Empty or failed native raw capture");auto&s=*capture_;
    if(s.map){require(munmap(s.map,BLOCK)==0,"Capture final unmap failed");s.map=nullptr;}
    require(ftruncate(s.fd,s.position)==0&&fsync(s.fd)==0,"Capture checkpoint sync failed");close(s.fd);s.fd=-1;
    fs::rename(directory_/"reads.packed.partial",directory_/"reads.packed");atomic_write(directory_/"index.tsv",s.index.str());ordered_=s.ordered.finish();mapped_format_=true;
    atomic_write(directory_/"native_capture.json","{\"format\":\"HYBRID_RAW_V2\",\"capture_stage\":\"native_first_length_count_pass\",\"records\":"+std::to_string(entries_.size())+",\"bases\":"+std::to_string(s.bases)+",\"stored_bytes\":"+std::to_string(s.position)+",\"seconds\":"+std::to_string(seconds()-s.start)+",\"standalone_fastq_passes\":0,\"zlib_compression_calls\":0,\"read_mapping_window_bytes\":"+std::to_string(BLOCK)+",\"sequence_quality_header_lossless\":true}\n");
    atomic_write(directory_/"DONE","HYBRID_RAW_V2\t"+s.input_hash+"\t"+s.data_hash.finish()+"\t"+sha256(directory_/"index.tsv")+"\t"+ordered_);
    fs::remove(directory_/"CAPTURING");capture_.reset();
}

void RawReadStore::close_mapping()const{if(mapped_){munmap(mapped_,map_length_);mapped_=nullptr;map_length_=0;}}
Read RawReadStore::fetch_mapped(const Entry&e)const{
    std::lock_guard<std::mutex> lock(map_mutex_);
    if(descriptor_<0){descriptor_=open((directory_/"reads.packed").c_str(),O_RDONLY|O_CLOEXEC);require(descriptor_>=0,"Cannot open immutable mapped reads");struct stat st;require(fstat(descriptor_,&st)==0&&st.st_size>=8,"Bad mapped store size");file_length_=st.st_size;char magic[8];require(pread(descriptor_,magic,8,0)==8&&!memcmp(magic,"HYBRAW02",8),"Bad mapped store magic");}
    require(e.offset<=file_length_&&e.packed<=file_length_-e.offset&&e.packed>=40,"Mapped entry outside file");
    if(!mapped_||e.offset<map_offset_||e.offset+e.packed>map_offset_+map_length_){close_mapping();map_offset_=(e.offset/BLOCK)*BLOCK;map_length_=std::min<uint64_t>(file_length_-map_offset_,std::max<uint64_t>(BLOCK,e.offset+e.packed-map_offset_));mapped_=mmap(nullptr,map_length_,PROT_READ,MAP_SHARED,descriptor_,map_offset_);if(mapped_==MAP_FAILED){mapped_=nullptr;require(false,"Read-only raw mmap failed");}}
    const char*p=static_cast<const char*>(mapped_)+e.offset-map_offset_;uint64_t H=get64(p),L=get64(p+8),S=get64(p+16),Q=get64(p+24),flags=get64(p+32);
    require(flags<=3&&L==e.length&&H<=e.packed-40&&S<=e.packed-40-H&&Q==e.packed-40-H-S,"Corrupt mapped record lengths");
    Read r;r.name=e.name;r.header.assign(p+40,H);const char*seq=p+40+H;const char*qual=seq+S;
    if(flags&1){require(S==L,"Bad raw ASCII sequence size");r.sequence.assign(seq,L);}
    else{auto B=(L+3)/4;require(S>=B+8,"Short packed sequence");r.sequence.resize(L);for(uint64_t i=0;i<L;++i)r.sequence[i]="ACGT"[(static_cast<unsigned char>(seq[i/4])>>((i%4)*2))&3];auto n=get64(seq+B);require(n<=(S-B-8)/9&&S==B+8+n*9,"Bad sequence exceptions");for(uint64_t i=0;i<n;++i){auto at=get64(seq+B+8+i*9);require(at<L,"Sequence exception outside read");r.sequence[at]=seq[B+8+i*9+8];}}
    if(flags&2){require(Q%5==0,"Bad quality RLE");for(uint64_t i=0;i<Q;i+=5){auto n=get32(qual+i);require(n>0&&n<=L-r.quality.size(),"Quality run outside read");r.quality.append(n,qual[i+4]);}require(r.quality.size()==L,"Quality length mismatch");}
    else{require(Q==L,"Bad raw quality size");r.quality.assign(qual,Q);}
    require(digest(r.fastq())==e.hash,"Immutable raw record checksum mismatch");return r;
}
}
