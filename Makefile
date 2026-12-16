# Build the cohomCalg command line tool and its bundled PolyLib.
CFLAGS   ?= -O3
CXXFLAGS ?= -O3
PYTHON   ?= python3
ifeq ($(OS),Windows_NT)
EXEEXT   ?= .exe
endif

TARGET := bin/cohomcalg$(EXEEXT)
SOURCES := $(wildcard source/*.cpp)
POLYLIB := $(wildcard source/polylib_mod/*.c)
OBJECTS := $(SOURCES:source/%.cpp=build/%.o) $(POLYLIB:source/%.c=build/%.o)
INCLUDES := -Isource -Isource/polylib_mod -DPOLYLIB_BITS=64

.PHONY: all test clean
all: $(TARGET)

test: all
	$(PYTHON) tests/regression.py -v

# Set LDFLAGS=-static to build a standalone executable with musl or MinGW-w64.
$(TARGET): $(OBJECTS) | bin
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -lpthread -o $@

build/%.o: source/%.cpp Makefile | build
	$(CXX) $(INCLUDES) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

build/polylib_mod/%.o: source/polylib_mod/%.c Makefile | build/polylib_mod
	$(CC) $(INCLUDES) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

bin build build/polylib_mod:
	mkdir -p $@

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.d) $(TARGET)

-include $(OBJECTS:.o=.d)
