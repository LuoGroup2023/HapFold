#pragma once
#include <cstddef>
namespace hybrid {
// Called by the native FASTQ parser on its first length/count pass only.
void capture_raw_record(const char* name,size_t name_len,const char* comment,size_t comment_len,
                        int separator,const char* sequence,size_t length,const char* quality,size_t quality_len);
void capture_raw_finish();
void capture_raw_error(int parser_code);
}
