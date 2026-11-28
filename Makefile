# SRC_DIR = src
# LIB_DIR = lib

# CFLAGS = -g -gdwarf-3 -fpermissive -Wall -O0 #-O2
# CC = g++


# INCLUDES = -I. -I$(SRC_DIR)


# UTILS_OBJS = hash.o dict.o array.o utils.o
# CORE_OBJS = kthread.o bbf.o htab.o bseq.o misc.o kalloc.o paf.o \
#             mapping.o seqio.o seqhash.o $(UTILS_OBJS)


# OBJS = $(addprefix $(SRC_DIR)/, $(CORE_OBJS))


# PROG = HapFold


# LIBS = -lm -lz -lpthread $(LIB_DIR)/libminimap2.a $(LIB_DIR)/libz.a

# ifneq ($(asan),)
#     CFLAGS += -fsanitize=address
#     LIBS += -fsanitize=address
# endif

# .PHONY: all clean

# all: $(PROG)


# $(SRC_DIR)/%.o: $(SRC_DIR)/%.cpp
# 	$(CC) -c $(CFLAGS) $(INCLUDES) $< -o $@


# $(SRC_DIR)/%.o: $(SRC_DIR)/%.c
# 	$(CC) -c $(CFLAGS) $(INCLUDES) $< -o $@


# main.o: main.cpp
# 	$(CC) -c $(CFLAGS) $(INCLUDES) $< -o $@


# $(PROG): $(OBJS) main.o
# 	$(CC) $(CFLAGS) $^ $(LIBS) -o $@

# clean:
# 	rm -fr gmon.out $(SRC_DIR)/*.o *.o ext/*.o a.out $(PROG) *~ *.dSYM session*



# ============================================================
# Project directories
# ============================================================

SRC_DIR       := src
HIFIASM_DIR   := hifiasm
LIB_DIR       := lib
BUILD_DIR     := build

HF_OBJ_DIR    := $(BUILD_DIR)/hapfold
HA_OBJ_DIR    := $(BUILD_DIR)/hifiasm

PROG          := HapFold
CLI           := hapfold


# ============================================================
# Compilers and tools
# ============================================================

CXX           := g++
CC            := gcc
AR            := ar

#
# 暂时保留 HapFold 当前使用 g++ 编译 .c 文件的行为，
# 避免改变已有 C/C++ linkage。
#
HF_CC         := $(CXX)


# ============================================================
# Compile flags
# ============================================================

HF_CXXFLAGS   := -g -gdwarf-3 -fpermissive -Wall -O0
HA_CXXFLAGS   := -g -O3 -msse4.2 -mpopcnt \
                 -fomit-frame-pointer -Wall -fPIC -fvisibility=hidden

DEPFLAGS      := -MMD -MP

HF_INCLUDES   := -I. -I$(SRC_DIR)
LC_DIR        := lc
LC_OBJ_DIR    := $(BUILD_DIR)/lc
LC_NAMES      := Budget Controller Detector EditMap Extend Flow HelperChimeraPolicy IO \
                 Main MappedStore Native QA ReadStore SR Scaffolding \
                 native_stage1/Support native_stage1/HybridObservers
LC_OBJS       := $(addprefix $(LC_OBJ_DIR)/,$(addsuffix .o,$(LC_NAMES)))
HA_INCLUDES   := -I$(HIFIASM_DIR) -I$(LC_DIR)
LC_FLAGS      := -DHYBRID_NATIVE_STAGE1 -DHYBRID_NATIVE_STAGE2 -DHYBRID_NATIVE_STAGE3 \
                 -DLEANASM_V03 -DLEANASM_V031


# ============================================================
# HapFold objects
# ============================================================

HF_UTIL_NAMES := hash.o dict.o array.o utils.o

HF_CORE_NAMES := \
	kthread.o \
	bbf.o \
	htab.o \
	bseq.o \
	misc.o \
	kalloc.o \
	paf.o \
	mapping.o \
	seqio.o \
	seqhash.o \
	sys.o \
	$(HF_UTIL_NAMES)

HF_OBJS       := $(addprefix $(HF_OBJ_DIR)/,$(HF_CORE_NAMES))
HF_MAIN_OBJ   := $(HF_OBJ_DIR)/main.o


# ============================================================
# hifiasm objects
# ============================================================

HA_ALL_NAMES := \
	CommandLines.o \
	Process_Read.o \
	Assembly.o \
	Hash_Table.o \
	POA.o \
	Correct.o \
	Levenshtein_distance.o \
	Overlaps.o \
	Trio.o \
	kthread.o \
	Purge_Dups.o \
	htab.o \
	hist.o \
	sketch.o \
	anchor.o \
	extract.o \
	sys.o \
	hic.o \
	rcut.o \
	horder.o \
	ecovlp.o \
	tovlp.o \
	inter.o \
	kalloc.o \
	gfa_ut.o \
	gchain_map.o \
	ksw2_extz2_sse.o

#
# hifiasm 必须使用它自己的完整实现。同名文件不代表 ABI 兼容；
# 通过隐藏符号的共享库将它与 HapFold 的同名全局符号隔离。
#
HA_OBJS       := $(addprefix $(HA_OBJ_DIR)/,$(HA_ALL_NAMES))
HA_MAIN_OBJ   := $(HA_OBJ_DIR)/main.o

HA_SHARED_LIB := $(BUILD_DIR)/libhifiasm_embedded.so


# ============================================================
# Libraries
# ============================================================

#
# 不再同时使用 -lz 和 lib/libz.a，避免重复或版本混用。
#
# 如果本地 libz.a 有问题，可改为：
#
# LIBS := $(LIB_DIR)/libminimap2.a -lz -lpthread -lm
#
LIBS := \
	$(LIB_DIR)/libminimap2.a \
	$(LIB_DIR)/libz.a \
	-lpthread \
	-lm


# ============================================================
# AddressSanitizer
# ============================================================

ifneq ($(asan),)
	HF_CXXFLAGS += -fsanitize=address \
	               -fno-omit-frame-pointer
	HA_CXXFLAGS += -fsanitize=address \
	               -fno-omit-frame-pointer
	LIBS        += -fsanitize=address
endif


# ============================================================
# Targets
# ============================================================

.PHONY: all clean check-shared standalone-hifiasm

all: $(PROG) $(CLI)

$(CLI): $(PROG)
	ln -sf $(PROG) $@


# ============================================================
# Build directories
# ============================================================

$(BUILD_DIR):
	mkdir -p $@

$(HF_OBJ_DIR):
	mkdir -p $@

$(HA_OBJ_DIR):
	mkdir -p $@


# ============================================================
# HapFold compilation rules
# ============================================================

$(HF_OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp | $(HF_OBJ_DIR)
	$(HF_CC) \
		$(HF_CXXFLAGS) \
		$(DEPFLAGS) \
		$(HF_INCLUDES) \
		-c $< \
		-o $@

$(HF_OBJ_DIR)/%.o: $(SRC_DIR)/%.c | $(HF_OBJ_DIR)
	$(HF_CC) \
		$(HF_CXXFLAGS) \
		$(DEPFLAGS) \
		$(HF_INCLUDES) \
		-c $< \
		-o $@

$(HF_MAIN_OBJ): main.cpp \
                $(HIFIASM_DIR)/hifiasm_entry.h \
                | $(HF_OBJ_DIR)
	$(CXX) \
		$(HF_CXXFLAGS) \
		$(DEPFLAGS) \
		$(HF_INCLUDES) \
		-c $< \
		-o $@


# ============================================================
# hifiasm compilation rules
# ============================================================

$(HA_OBJ_DIR)/%.o: $(HIFIASM_DIR)/%.cpp | $(HA_OBJ_DIR)
	$(CXX) \
		$(HA_CXXFLAGS) \
		-std=c++17 \
		$(LC_FLAGS) \
		$(DEPFLAGS) \
		$(HA_INCLUDES) \
		-c $< \
		-o $@

$(LC_OBJ_DIR)/%.o: $(LC_DIR)/%.cpp
	mkdir -p $(dir $@)
	$(CXX) $(HA_CXXFLAGS) -std=c++17 $(LC_FLAGS) $(DEPFLAGS) $(HA_INCLUDES) -c $< -o $@

$(HA_OBJ_DIR)/%.o: $(HIFIASM_DIR)/%.c | $(HA_OBJ_DIR)
	$(CC) \
		$(HA_CXXFLAGS) \
		$(DEPFLAGS) \
		$(HA_INCLUDES) \
		-c $< \
		-o $@

$(HA_MAIN_OBJ): $(HIFIASM_DIR)/hifiasm_main.cpp \
                $(HIFIASM_DIR)/hifiasm_entry.h \
                | $(HA_OBJ_DIR)
	$(CXX) \
		$(HA_CXXFLAGS) \
		$(DEPFLAGS) \
		$(HA_INCLUDES) \
		-c $< \
		-o $@


# ============================================================
# Embedded hifiasm shared library
# ============================================================

$(HA_SHARED_LIB): $(HA_OBJS) $(HA_MAIN_OBJ) $(LC_OBJS) | $(BUILD_DIR)
	$(CXX) -shared -Wl,-Bsymbolic \
		$^ \
		-lz -lpthread -lm -lcrypto -lstdc++fs -ldl \
		-o $@


# ============================================================
# Final HapFold executable
# ============================================================

$(PROG): \
	$(HF_OBJS) \
	$(HF_MAIN_OBJ) \
	$(HA_SHARED_LIB)

	$(CXX) \
		$(HF_CXXFLAGS) \
		$(HF_OBJS) \
		$(HF_MAIN_OBJ) \
		-Wl,--start-group \
		$(LIBS) \
		-Wl,--end-group \
		-L$(BUILD_DIR) -lhifiasm_embedded \
		-Wl,-rpath,'$$ORIGIN/$(BUILD_DIR)' \
		-o $@


# ============================================================
# Compare shared modules before linking
# ============================================================

check-shared:
	@echo "===== kthread headers ====="
	-diff -u $(SRC_DIR)/kthread.h \
	         $(HIFIASM_DIR)/kthread.h

	@echo "===== kalloc headers ====="
	-diff -u $(SRC_DIR)/kalloc.h \
	         $(HIFIASM_DIR)/kalloc.h

	@echo "===== htab headers ====="
	-diff -u $(SRC_DIR)/htab.h \
	         $(HIFIASM_DIR)/htab.h

	@echo "===== source checksums ====="
	-sha256sum \
		$(SRC_DIR)/kthread.c \
		$(HIFIASM_DIR)/kthread.cpp \
		$(SRC_DIR)/kalloc.c \
		$(HIFIASM_DIR)/kalloc.cpp \
		$(SRC_DIR)/htab.cpp \
		$(HIFIASM_DIR)/htab.cpp \
		$(SRC_DIR)/sys.cpp \
		$(HIFIASM_DIR)/sys.cpp


# ============================================================
# Optional standalone hifiasm
# ============================================================

standalone-hifiasm: $(HIFIASM_DIR)/hifiasm

$(HIFIASM_DIR)/hifiasm: $(HIFIASM_DIR)/standalone.cpp $(HIFIASM_DIR)/hifiasm_entry.h $(HA_SHARED_LIB)
	$(CXX) $(HA_CXXFLAGS) $< -L$(BUILD_DIR) -lhifiasm_embedded \
		-Wl,-rpath,'$$ORIGIN/../$(BUILD_DIR)' -o $@


# ============================================================
# Dependencies
# ============================================================

DEPS := \
	$(HF_OBJS:.o=.d) \
	$(HF_MAIN_OBJ:.o=.d) \
	$(HA_OBJS:.o=.d) \
	$(LC_OBJS:.o=.d) \
	$(HA_MAIN_OBJ:.o=.d)

-include $(DEPS)


# ============================================================
# Clean
# ============================================================

clean:
	rm -rf \
		$(BUILD_DIR) \
		$(PROG) \
		$(CLI) \
		$(HIFIASM_DIR)/hifiasm \
		gmon.out \
		a.out \
		*.dSYM \
		session* \
		*~
