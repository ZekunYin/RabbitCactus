CC ?= gcc
ISA ?= native
ifeq ($(ISA),scalar)
    ISA_FLAGS := -mno-sse3
else ifeq ($(ISA),avx2)
    ISA_FLAGS := -mavx2 -mbmi2 -mpopcnt
else
    ISA_FLAGS := -march=native
endif

ASM_NO_VPCLMUL  := $(shell printf 'void f(void){__asm__("vpclmulqdq $$0,%%zmm0,%%zmm0,%%zmm0");}\n' | $(CC) -mavx512vl -mvpclmulqdq -x c -c - -o /dev/null 2>/dev/null || echo -DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_VPCLMULQDQ)
ASM_NO_AVX512VN := $(shell printf 'void f(void){__asm__("vpdpbusd %%zmm0,%%zmm0,%%zmm0");}\n' | $(CC) -mavx512vnni -x c -c - -o /dev/null 2>/dev/null || echo -DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_AVX512VNNI)
ASM_NO_AVXVNNI  := $(shell printf 'void f(void){__asm__("{vex} vpdpbusd %%ymm0,%%ymm0,%%ymm0");}\n' | $(CC) -mavxvnni -x c -c - -o /dev/null 2>/dev/null || echo -DLIBDEFLATE_ASSEMBLER_DOES_NOT_SUPPORT_AVX_VNNI)
ASM_COMPAT_DEFS := $(ASM_NO_VPCLMUL) $(ASM_NO_AVX512VN) $(ASM_NO_AVXVNNI)

CFLAGS ?= -O3 $(ISA_FLAGS) $(ASM_COMPAT_DEFS) -DNDEBUG -fPIC -I. -Ilib -w
AR ?= ar

SRCS := \
    lib/adler32.c \
    lib/crc32.c \
    lib/deflate_compress.c \
    lib/deflate_decompress.c \
    lib/gzip_compress.c \
    lib/gzip_decompress.c \
    lib/utils.c \
    lib/zlib_compress.c \
    lib/zlib_decompress.c \
    $(wildcard lib/x86/*.c) \
    $(wildcard lib/arm/*.c)

OBJS := $(SRCS:.c=.o)

.PHONY: all clean

all: libdeflate.a

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

libdeflate.a: $(OBJS)
	rm -f $@
	$(AR) rcs $@ $(OBJS)

clean:
	rm -f $(OBJS) libdeflate.a
