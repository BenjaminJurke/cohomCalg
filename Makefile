# Build the cohomCalg command line tool and its bundled PolyLib.
CFLAGS   ?= -O3
CXXFLAGS ?= -O3
PYTHON   ?= python3
TYPST    ?= typst
VERAPDF  ?= verapdf
ifeq ($(OS),Windows_NT)
EXEEXT   ?= .exe
endif

BUILD  := build
TARGET := bin/cohomcalg$(EXEEXT)
MANUAL := dist/cohomcalg-manual.pdf
SOURCES := $(wildcard source/*.cpp)
POLYLIB := $(wildcard source/polylib_mod/*.c)
OBJECTS := $(SOURCES:source/%.cpp=$(BUILD)/%.o) $(POLYLIB:source/%.c=$(BUILD)/%.o)
INCLUDES := -Isource -Isource/polylib_mod -DPOLYLIB_BITS=64
# The code needs C++11, which is not the default of every compiler.
CXXSTD   := -std=gnu++11 -pthread

# Set SANITIZE=thread to look for data races instead of memory errors and undefined behavior.
# The assertions check vector indices, which can be wrong within the allocated memory.
SANITIZE ?= address,undefined
SANFLAGS := -O1 -g -fno-omit-frame-pointer -D_GLIBCXX_ASSERTIONS -fsanitize=$(SANITIZE) -fno-sanitize-recover=all
SANBUILD := build/sanitize/$(SANITIZE)

.PHONY: all test sanitize manual check-manual clean
all: $(TARGET)

test: all
	$(PYTHON) tests/regression.py -v

# Run the tests with an instrumented program, which does not replace the normal one. The first
# report ends it with exit code 99. The default of 1 would look like an error in the input.
sanitize:
	COHOMCALG=$(SANBUILD)/cohomcalg ASAN_OPTIONS=exitcode=99 \
	UBSAN_OPTIONS=print_stacktrace=1:exitcode=99 TSAN_OPTIONS=exitcode=99:halt_on_error=1 \
	$(MAKE) test BUILD=$(SANBUILD) TARGET=$(SANBUILD)/cohomcalg \
	CFLAGS="$(SANFLAGS)" CXXFLAGS="$(SANFLAGS)" LDFLAGS="-fsanitize=$(SANITIZE)"

# Use only the bundled Libertinus Mono and Typst's embedded fonts.
manual: manual/fonts/LibertinusMono-Regular.otf
	mkdir -p dist
	$(TYPST) compile --root . --ignore-system-fonts --font-path manual/fonts --pdf-standard a-2u manual/manual.typ $(MANUAL)

check-manual: manual
	$(VERAPDF) --flavour 2u --format text $(MANUAL)

# Set LDFLAGS=-static to build a standalone executable with musl or MinGW-w64.
$(TARGET): $(OBJECTS) | bin
	$(CXX) $(LDFLAGS) -pthread $^ $(LDLIBS) -o $@

$(BUILD)/%.o: source/%.cpp Makefile | $(BUILD)
	$(CXX) $(CXXSTD) $(INCLUDES) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILD)/polylib_mod/%.o: source/polylib_mod/%.c Makefile | $(BUILD)/polylib_mod
	$(CC) $(INCLUDES) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

bin $(BUILD) $(BUILD)/polylib_mod:
	mkdir -p $@

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.d) $(TARGET) $(MANUAL)
	rm -rf build/sanitize

-include $(OBJECTS:.o=.d)
