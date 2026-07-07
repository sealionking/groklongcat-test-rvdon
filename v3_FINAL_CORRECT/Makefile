# Makefile v2 — RVDon + Kahan LJ-MD Test Harness
MODE       ?= sim
BUILD_DIR  ?= build
RESULTS    ?= results
CC         ?= gcc
CFLAGS     ?= -O2 -std=c11 -Iinclude -Wno-unused-function
LDFLAGS    ?= -lm

SRCS := src/lj_system.c src/integrator.c src/benchmark.c
OBJS := $(SRCS:src/%.c=$(BUILD_DIR)/%.o)

TARGET := $(BUILD_DIR)/md_bench

.PHONY: all run clean
all: $(BUILD_DIR) $(RESULTS) $(TARGET)

$(BUILD_DIR) $(RESULTS):
	@mkdir -p $@

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

$(BUILD_DIR)/%.o: src/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -c -o $@ $<

run: all
	./$(TARGET) --atoms 64 --steps 5000 --mode all --outdir $(RESULTS)

clean:
	rm -rf $(BUILD_DIR) $(RESULTS)
