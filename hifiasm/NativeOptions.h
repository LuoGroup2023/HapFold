#pragma once

#include <string>
#include <vector>

struct NativeOption {
    std::string name;
    std::string value;
    bool takes_value;
};

// Decode a single native option token (including clustered short flags).
// The return value is the first unused argv index, or -1 for invalid syntax.
int read_native_options(int argc, char** argv, int first, std::vector<NativeOption>& out);
int parse_native_haplotypes(const char* value);
