#pragma once
#include "Process_Read.h"
#include "Support.h"
namespace hybrid {
// Borrowed views: callbacks must not mutate or retain pointers past the call.
struct ObserverHooks {
    void (*count)(const void*,const int64_t*,size_t,const All_reads*) = nullptr;
    void (*loaded)(const All_reads*) = nullptr;
    void (*overlaps)(const All_reads*) = nullptr;
    void (*putg)(const ma_ug_t*,const ma_sub_t*,const All_reads*) = nullptr;
};
void install_observer(const fs::path& directory);
void register_hooks(const ObserverHooks& hooks);
void observe_count(const void* table,const int64_t* histogram,size_t size,const All_reads* reads);
void observe_loaded(const All_reads* reads);
void observe_overlaps(const All_reads* reads);
void observe_putg(const ma_ug_t* graph,const ma_sub_t* cut,const All_reads* reads);
}
