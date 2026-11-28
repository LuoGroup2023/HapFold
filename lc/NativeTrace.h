#pragma once
#include <cstdint>
namespace hybrid {
// Borrowed immutable edit operations; called before native sequence mutation.
void native_edit_trace(uint64_t id,const uint16_t* trace,uint64_t count,uint64_t old_length);
void native_reverse_trace(uint64_t id,uint64_t length);
}
