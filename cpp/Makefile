# FLINT >= 3.0 (with Arb) and Eigen 3. If FLINT is not in a default location:
#   make FLINT_DIR=/path/to/flint
CXX      ?= g++
CXXFLAGS ?= -O3 -std=c++20 -Wall
CPPFLAGS += -Iinclude
LDLIBS    = -lflint -lgmp -lm
ifdef FLINT_DIR
CPPFLAGS += -I$(FLINT_DIR)/include
LDFLAGS  += -L$(FLINT_DIR)/lib -Wl,-rpath,$(FLINT_DIR)/lib
endif

BUILD = build
APPS  = $(patsubst apps/%.cpp,$(BUILD)/%,$(wildcard apps/*.cpp))

all: $(APPS)

$(BUILD)/%: apps/%.cpp $(wildcard include/*.hpp) | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD):
	mkdir -p $@

clean:
	rm -rf $(BUILD)

.PHONY: all clean
