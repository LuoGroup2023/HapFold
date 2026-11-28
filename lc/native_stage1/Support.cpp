#include "Support.h"
#include <algorithm>
#include <cerrno>
#include <fcntl.h>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

namespace hybrid {
void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
static std::string hex(const unsigned char* bytes) {
    std::ostringstream out;
    for (unsigned i=0; i<SHA256_DIGEST_LENGTH; ++i)
        out << std::hex << std::setw(2) << std::setfill('0') << unsigned(bytes[i]);
    return out.str();
}
Hash::Hash() { SHA256_Init(&context); }
void Hash::add(const std::string& value) { SHA256_Update(&context,value.data(),value.size()); }
std::string Hash::finish() { unsigned char out[SHA256_DIGEST_LENGTH]; SHA256_Final(out,&context); return hex(out); }
std::string digest(const std::string& value) { Hash hash; hash.add(value); return hash.finish(); }
std::string sha256(const fs::path& path) {
    std::ifstream in(path,std::ios::binary); require(bool(in),"Cannot hash "+path.string());
    Hash hash; char buffer[1<<16];
    while (in.read(buffer,sizeof buffer) || in.gcount()) SHA256_Update(&hash.context,buffer,in.gcount());
    require(in.eof(),"Hash read error: "+path.string()); return hash.finish();
}
std::string quote(const std::string& value) {
    std::ostringstream out; out << '"';
    for (unsigned char c:value) {
        if(c=='"'||c=='\\') out << '\\' << c;
        else if(c<32) out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << unsigned(c);
        else out << c;
    }
    return out.str()+'"';
}
std::string array(const std::vector<std::string>& values) {
    std::string out="["; for(size_t i=0;i<values.size();++i) out+=(i?",":"")+quote(values[i]); return out+"]";
}
std::string read_text(const fs::path& path) {
    std::ifstream in(path,std::ios::binary); require(bool(in),"Cannot read "+path.string());
    std::ostringstream out; out<<in.rdbuf(); require(!in.bad(),"Read error: "+path.string()); return out.str();
}
void sync_file(const fs::path& path) {
    int fd=open(path.c_str(),O_RDONLY);require(fd>=0,"Cannot open file for sync");
    int status=fsync(fd);close(fd);require(status==0,"File sync failed: "+path.string());
}
void atomic_write(const fs::path& path,const std::string& value) {
    fs::create_directories(path.parent_path());
    fs::path tmp=path.string()+".partial."+std::to_string(getpid());
    int fd=open(tmp.c_str(),O_CREAT|O_EXCL|O_WRONLY,0600);
    require(fd>=0,"Cannot create temporary file: "+tmp.string());
    size_t pos=0;
    try {
        while(pos<value.size()) { ssize_t n=write(fd,value.data()+pos,value.size()-pos); if(n<0&&errno==EINTR)continue; require(n>0,"Write failed");pos+=n; }
        require(fsync(fd)==0,"File fsync failed");close(fd);fd=-1;
        fs::rename(tmp,path);
        int dir=open(path.parent_path().c_str(),O_RDONLY|O_DIRECTORY);
        require(dir>=0,"Directory open failed"); int result=fsync(dir);close(dir);require(result==0,"Directory fsync failed");
    } catch(...) {if(fd>=0)close(fd);fs::remove(tmp);throw;}
}
std::vector<std::string> fields(const std::string& line,char delimiter) {
    std::vector<std::string> out; size_t start=0;
    for(;;) {size_t end=line.find(delimiter,start);out.push_back(line.substr(start,end-start));if(end==std::string::npos)break;start=end+1;}
    return out;
}
std::string canonical_path(const fs::path& path) {
    auto value=fs::canonical(path).string();
    require(value.find_first_of("\t\r\n")==std::string::npos,"Path contains unsupported control characters");return value;
}
uint64_t integer(const std::string& text,const std::string& label) {
    require(!text.empty()&&text.find_first_not_of("0123456789")==std::string::npos,"Invalid integer: "+label);
    size_t used=0; auto value=std::stoull(text,&used); require(used==text.size(),"Invalid integer: "+label);return value;
}
FastqReader::FastqReader(const fs::path& path):path_(path.string()) {
    require(fs::is_regular_file(path),"FASTQ must be a regular file: "+path_);
    file_=gzopen(path.c_str(),"rb");require(file_,"Cannot open FASTQ: "+path_);
}
FastqReader::~FastqReader() {if(file_)gzclose(file_);}
bool FastqReader::line(std::string& value) {
    value.clear();
    for(;;) {
        size_t end=buffer_.find('\n',position_);
        if(end!=std::string::npos) {value+=buffer_.substr(position_,end-position_);position_=end+1;break;}
        value+=buffer_.substr(position_); buffer_.clear();position_=0;
        char block[1<<16]; int n=gzread(file_,block,sizeof block);
        if(n<=0) {int err=0;const char* reason=gzerror(file_,&err);require(n==0&&(err==Z_OK||err==Z_STREAM_END),"Gzip error: "+path_+": "+reason);if(value.empty())return false;break;}
        buffer_.assign(block,n);
    }
    if(!value.empty()&&value.back()=='\r')value.pop_back();
    return true;
}
bool FastqReader::next(Read& read) {
    std::string text;
    if(!line(text))return false;
    require(text.size()>1&&text[0]=='@',"Expected FASTQ header: "+path_);
    read=Read();read.header=text.substr(1); read.name=read.header.substr(0,read.header.find_first_of(" \t"));
    require(!read.name.empty(),"Empty read ID");bool plus=false;
    while(line(text)) {if(!text.empty()&&text[0]=='+'){plus=true;break;}read.sequence+=text;}
    require(plus&&!read.sequence.empty(),"Missing sequence/+ line: "+read.name);
    require(read.sequence.size()<(1ULL<<27),"Read exceeds native packed coordinate capacity: "+read.name);
    require(read.sequence.find_first_not_of("ACGTNacgtnRYSWKMBDHVryswkmbdhv")==std::string::npos,"Invalid DNA character: "+read.name);
    while(read.quality.size()<read.sequence.size()&&line(text))read.quality+=text;
    require(read.quality.size()==read.sequence.size(),"FASTQ sequence/quality length mismatch: "+read.name);
    for(unsigned char q:read.quality)require(q>=33&&q<=126,"Invalid quality: "+read.name);
    return true;
}
std::string Read::fastq()const {return "@"+header+"\n"+sequence+"\n+\n"+quality+"\n";}
void write_gz(gzFile file,const std::string& value) {
    require(value.size()<unsigned(INT32_MAX),"FASTQ record too large");
    require(gzwrite(file,value.data(),unsigned(value.size()))==int(value.size()),"Gzip write failed");
}
}
