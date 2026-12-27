# FLINT >= 3.0 (with Arb), LAPACKE. If FLINT is not in a default location:
#   make FLINT_DIR=/path/to/flint
CC      ?= gcc
CFLAGS  ?= -O2 -std=gnu11 -Wall -Wno-stringop-overread
CPPFLAGS += -Iinclude
LDLIBS   = -lflint -llapacke -llapack -lblas -lgmp -lm
ifdef FLINT_DIR
CPPFLAGS += -I$(FLINT_DIR)/include
LDFLAGS  += -L$(FLINT_DIR)/lib -Wl,-rpath,$(FLINT_DIR)/lib
endif

BUILD = build
OBJ   = $(patsubst src/%.c,$(BUILD)/%.o,$(wildcard src/*.c))
APPS  = $(patsubst apps/%.c,$(BUILD)/%,$(wildcard apps/*.c))

all: $(APPS)

$(BUILD)/libmst.a: $(OBJ)
	$(AR) rcs $@ $^

$(BUILD)/%.o: src/%.c include/mst.h include/mst_internal.h | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(BUILD)/%: apps/%.c $(BUILD)/libmst.a
	$(CC) $(CPPFLAGS) $(CFLAGS) $< $(BUILD)/libmst.a $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD)/test_mst: tests/test_mst.c $(BUILD)/libmst.a
	$(CC) $(CPPFLAGS) $(CFLAGS) $< $(BUILD)/libmst.a $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD):
	mkdir -p $@

test: $(BUILD)/test_mst
	$(BUILD)/test_mst

clean:
	rm -rf $(BUILD)

.PHONY: all test clean
