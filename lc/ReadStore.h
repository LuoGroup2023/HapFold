#pragma once
#include "native_stage1/Support.h"
#include <unordered_map>
#include <memory>
#include <mutex>
namespace hybrid {
struct Entry {std::string name, hash;uint64_t offset=0, packed=0, unpacked=0, length=0;};
struct CaptureState;
class RawReadStore {
    fs::path directory_;
    std::vector<Entry> entries_;
    std::unordered_map<std::string,size_t> names_;
    std::string ordered_;
    mutable int descriptor_=-1;
    bool mapped_format_=false;
    mutable void* mapped_=nullptr;
    mutable uint64_t map_offset_=0,map_length_=0,file_length_=0;
    mutable std::mutex map_mutex_;
    std::shared_ptr<CaptureState>capture_;
    void close_mapping()const;
    Read fetch_mapped(const Entry& entry)const;
public:
    explicit RawReadStore(fs::path directory):directory_(std::move(directory)){}
    ~RawReadStore();
    RawReadStore(const RawReadStore&)=delete;
    RawReadStore& operator=(const RawReadStore&)=delete;
    void build_or_load(const fs::path& input,const std::string& input_hash,bool resume,bool verify_data=true);
    void begin_capture(const std::string& input_hash);
    void capture(const Read& read);
    void finish_capture();
    Read fetch(const std::string& name) const;
    bool contains(const std::string& name)const {return names_.count(name);}
    const std::vector<Entry>& entries()const{return entries_;}
    fs::path directory()const{return directory_;}
    const std::string& ordered_fastq_hash()const{return ordered_;}
};
}
