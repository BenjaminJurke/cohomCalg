# Build the cohomCalg command line tool and its bundled PolyLib.
CFLAGS   ?= -O3
CXXFLAGS ?= -O3
PYTHON   ?= python3
TYPST    ?= typst
VERAPDF  ?= verapdf
ifeq ($(OS),Windows_NT)
EXEEXT   ?= .exe
endif

TARGET := bin/cohomcalg$(EXEEXT)
MANUAL := dist/cohomcalg-manual.pdf
SOURCES := $(wildcard source/*.cpp)
POLYLIB := $(wildcard source/polylib_mod/*.c)
OBJECTS := $(SOURCES:source/%.cpp=build/%.o) $(POLYLIB:source/%.c=build/%.o)
INCLUDES := -Isource -Isource/polylib_mod -DPOLYLIB_BITS=64
# The code needs C++11, which is not the default of every compiler.
CXXSTD   := -std=gnu++11

.PHONY: all test manual check-manual clean
all: $(TARGET)

test: all
	$(PYTHON) tests/regression.py -v

# Use only the bundled Libertinus Mono and Typst's embedded fonts.
manual: manual/fonts/LibertinusMono-Regular.otf
	mkdir -p dist
	$(TYPST) compile --root . --ignore-system-fonts --font-path manual/fonts --pdf-standard a-2u manual/manual.typ $(MANUAL)

check-manual: manual
	$(VERAPDF) --flavour 2u --format text $(MANUAL)

# Set LDFLAGS=-static to build a standalone executable with musl or MinGW-w64.
$(TARGET): $(OBJECTS) | bin
	$(CXX) $(LDFLAGS) $^ $(LDLIBS) -lpthread -o $@

build/%.o: source/%.cpp Makefile | build
	$(CXX) $(CXXSTD) $(INCLUDES) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

build/polylib_mod/%.o: source/polylib_mod/%.c Makefile | build/polylib_mod
	$(CC) $(INCLUDES) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

bin build build/polylib_mod:
	mkdir -p $@

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.d) $(TARGET) $(MANUAL)

-include $(OBJECTS:.o=.d)
