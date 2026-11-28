#include "ReadStore.h"
#include <sstream>
#include <fcntl.h>
#include <unistd.h>
#include <cerrno>
namespace hybrid {
RawReadStore::~RawReadStore(){close_mapping();if(descriptor_>=0)close(descriptor_);}
void RawReadStore::build_or_load(const fs::path& input,const std::string& input_hash,bool resume,bool verify_data) {
    if(!fs::is_directory(directory_))fs::create_directories(directory_);
    fs::path data=directory_/"reads.zblocks",index=directory_/"index.tsv",done=directory_/"DONE";
    if(fs::exists(done)) {
        require(resume,"Raw store already exists; use --hybrid-resume");
        auto f=fields(read_text(done));require(f.size()==5&&(f[0]=="HYBRID_RAW_V1"||f[0]=="HYBRID_RAW_V2")&&f[1]==input_hash,"Raw store input mismatch");ordered_=f[4];
        mapped_format_=f[0]=="HYBRID_RAW_V2";if(mapped_format_)data=directory_/"reads.packed";
        require((!verify_data||f[2]==sha256(data))&&f[3]==sha256(index),"Raw store checksum mismatch");
        std::istringstream in(read_text(index));std::string line;std::getline(in,line);
        require(line=="name\toffset\tpacked\tunpacked\tlength\tsha256","Raw index schema mismatch");
        while(std::getline(in,line)) {auto x=fields(line);require(x.size()==6,"Corrupt raw index");
            Entry e;e.name=x[0];e.offset=integer(x[1],"offset");e.packed=integer(x[2],"packed");e.unpacked=integer(x[3],"unpacked");e.length=integer(x[4],"length");e.hash=x[5];
            require(names_.emplace(e.name,entries_.size()).second,"Duplicate raw ID");entries_.push_back(e);}
        return;
    }
    if(fs::exists(data)||fs::exists(index)||fs::exists(directory_/"reads.zblocks.partial")) {
        require(resume,"Uncommitted raw store; resume the same run");unsigned n=1;
        fs::path old;do{old=directory_.string()+".uncommitted_"+std::to_string(n++);}while(fs::exists(old));
        fs::rename(directory_,old);fs::create_directories(directory_);
    }
    fs::path tmp=directory_/"reads.zblocks.partial";
    std::vector<char> output_buffer(4U<<20);std::ofstream out;
    out.rdbuf()->pubsetbuf(output_buffer.data(),output_buffer.size());out.open(tmp,std::ios::binary);
    require(bool(out),"Cannot create raw store");uint64_t next_offset=8;
    out.write("HYBRAW01",8);std::ostringstream idx;idx<<"name\toffset\tpacked\tunpacked\tlength\tsha256\n";
    FastqReader reader(input);Read read;Hash ordered;
    while(reader.next(read)) {
        require(entries_.size()<(1ULL<<28)-1,"Native read ID capacity exceeded");
        require(names_.emplace(read.name,entries_.size()).second,"Duplicate raw read ID: "+read.name);
        std::string text=read.fastq();ordered.add(text);uLongf size=compressBound(text.size());std::string packed(size,'\0');
        require(compress2(reinterpret_cast<Bytef*>(&packed[0]),&size,reinterpret_cast<const Bytef*>(text.data()),text.size(),2)==Z_OK,"Raw compression failed");packed.resize(size);
        Entry e;e.name=read.name;e.offset=next_offset;e.packed=size;e.unpacked=text.size();e.length=read.sequence.size();e.hash=digest(text);
        require(UINT64_MAX-next_offset>=packed.size(),"Raw store offset overflow");next_offset+=packed.size();
        out.write(packed.data(),packed.size());require(bool(out),"Raw store write failed");
        idx<<e.name<<'\t'<<e.offset<<'\t'<<e.packed<<'\t'<<e.unpacked<<'\t'<<e.length<<'\t'<<e.hash<<'\n';entries_.push_back(e);
    }
    require(!entries_.empty(),"Raw ONT input is empty");out.close();require(bool(out),"Raw store close failed");
    fs::rename(tmp,data);sync_file(data);atomic_write(index,idx.str());ordered_=ordered.finish();
    atomic_write(done,"HYBRID_RAW_V1\t"+input_hash+"\t"+sha256(data)+"\t"+sha256(index)+"\t"+ordered_);
}
Read RawReadStore::fetch(const std::string& name)const {
    auto it=names_.find(name);require(it!=names_.end(),"Unknown raw parent: "+name);const Entry& e=entries_[it->second];
    if(mapped_format_)return fetch_mapped(e);
    if(descriptor_<0)descriptor_=open((directory_/"reads.zblocks").c_str(),O_RDONLY|O_CLOEXEC);
    require(descriptor_>=0,"Cannot open raw block store");
    std::string packed(e.packed,'\0'),text(e.unpacked,'\0');size_t done=0;
    while(done<packed.size()){ssize_t n=pread(descriptor_,&packed[done],packed.size()-done,e.offset+done);if(n<0&&errno==EINTR)continue;require(n>0,"Truncated raw block");done+=n;}
    uLongf size=text.size();require(uncompress(reinterpret_cast<Bytef*>(&text[0]),&size,reinterpret_cast<const Bytef*>(packed.data()),packed.size())==Z_OK&&size==e.unpacked,"Raw decompression failed");
    require(digest(text)==e.hash,"Raw record checksum mismatch");auto lines=fields(text,'\n');require(lines.size()==5,"Raw record corrupt");
    Read result;result.header=lines[0].substr(1);result.name=name;result.sequence=lines[1];result.quality=lines[3];return result;
}
}
