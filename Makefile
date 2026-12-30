CC     ?= cc
CFLAGS := -std=c11 -O2 -Wall -Wextra -Werror -Wconversion -Wno-sign-conversion -Iinclude
ASAN_FLAGS := -fsanitize=address,undefined -fno-omit-frame-pointer -g
LIB    := -lm
SRCS   := src/novsa_dsp.c src/novsa_sync.c src/novsa_ctrl.c src/novsa_pdsch.c src/novsa_turbo.c \
          src/nodss_nr_vsa.c src/nodss_mbsfn.c
OBJS   := $(patsubst src/%.c,build/%.o,$(SRCS))

.PHONY: all verify p10 bss test asan clean

all: build/nodss_verify

build/%.o: src/%.c include/novsa.h include/nodss.h
	@mkdir -p build
	$(CC) $(CFLAGS) -c $< -o $@

build/nodss_verify: $(OBJS) tools/nodss_verify.c include/novsa.h include/nodss.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(OBJS) tools/nodss_verify.c -o build/nodss_verify $(LIB)

build/nodss_verify_asan: $(SRCS) tools/nodss_verify.c include/novsa.h include/nodss.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(ASAN_FLAGS) $(SRCS) tools/nodss_verify.c -o build/nodss_verify_asan $(LIB)

build/json_contract: $(OBJS) tests/json_contract.c
	$(CC) $(CFLAGS) $(OBJS) tests/json_contract.c -o $@ $(LIB)

build/json_contract_asan: $(SRCS) tests/json_contract.c include/nodss.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(ASAN_FLAGS) $(SRCS) tests/json_contract.c -o $@ $(LIB)

p10:
	@python3 -c 'import glob,re,sys; bad=0; wh=0; ml=0; files=sorted(glob.glob("src/*.c")); \
	[None for f in files for lines in [open(f).read().splitlines()] for st in [[k for k,l in enumerate(lines) if l=="{"]] for en in [[k for k,l in enumerate(lines) if l=="}"]] for s in st for e in [next((x for x in en if x>s), s)] if (e-s+1>60 and (print(f"P10_LONG_FN {f}:{s+1}: {e-s+1} lines") or True))]; \
	bad=sum(1 for f in files for lines in [open(f).read().splitlines()] for st in [[k for k,l in enumerate(lines) if l=="{"]] for en in [[k for k,l in enumerate(lines) if l=="}"]] for s in st for e in [next((x for x in en if x>s), s)] if e-s+1>60); \
	wh=sum(len(re.findall(r"\bwhile\s*\(", open(f).read())) for f in files); \
	ml=sum(len(re.findall(r"\b(malloc|calloc|realloc|free)\s*\(", open(f).read())) for f in files); \
	print(f"P10_FN_LEN_CHECK bad={bad} while={wh} alloc={ml}"); sys.exit(1 if (bad or wh or ml) else 0)'

bss: $(OBJS)
	@size $(OBJS)

test: build/nodss_verify build/json_contract p10 bss
	python3 tests/independent_3gpp_ref.py ./build/nodss_verify
	./build/json_contract

asan: build/nodss_verify_asan build/json_contract_asan
	python3 tests/independent_3gpp_ref.py ./build/nodss_verify_asan
	./build/json_contract_asan

clean:
	rm -rf build

.PHONY: tx_test
tx_test:
	$(CC) -std=c11 -O1 -g -Wall -Wextra -Werror -Wpedantic -Wconversion -Wshadow -fsanitize=address,undefined -Iinclude src/softsim_gate.c src/nodss_ul_probe.c tests/test_tx_variant.c -lm -o /tmp/NoDSS_tx_test
	/tmp/NoDSS_tx_test
	rm -f /tmp/NoDSS_tx_test
