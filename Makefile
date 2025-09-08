# Cross-platform Makefile for Latent Profile Analysis
# Enhanced version supporting macOS, Linux, and Windows
# Original by Mark Newman, enhanced for cross-platform compatibility

# Detect operating system
UNAME_S := $(shell uname -s 2>/dev/null || echo "Windows")
UNAME_M := $(shell uname -m 2>/dev/null || echo "unknown")

# Base configuration
CC = gcc
CFLAGS = -O2 -fPIC
LIBS = -lm
GSL_CFLAGS = 
GSL_LIBS = -lgsl -lgslcblas

# Platform-specific configuration
ifeq ($(UNAME_S),Darwin)
    # macOS configuration - try multiple methods to find GSL
    $(info Detected macOS ($(UNAME_M)))
    
    # Try Homebrew first (most common on macOS)
    GSL_PREFIX := $(shell brew --prefix gsl 2>/dev/null)
    ifneq ($(GSL_PREFIX),)
        $(info Found GSL via Homebrew: $(GSL_PREFIX))
        GSL_CFLAGS = -I$(GSL_PREFIX)/include
        GSL_LIBS = -L$(GSL_PREFIX)/lib -lgsl -lgslcblas
    else
        # Try pkg-config
        GSL_CFLAGS := $(shell pkg-config --cflags gsl 2>/dev/null)
        GSL_LIBS := $(shell pkg-config --libs gsl 2>/dev/null)
        ifneq ($(GSL_CFLAGS),)
            $(info Found GSL via pkg-config)
        else
            # Try MacPorts
            ifneq ($(wildcard /opt/local/include/gsl),)
                $(info Found GSL via MacPorts)
                GSL_CFLAGS = -I/opt/local/include
                GSL_LIBS = -L/opt/local/lib -lgsl -lgslcblas
            else
                $(info GSL not found via standard methods, trying defaults)
                GSL_LIBS = -lgsl -lgslcblas
            endif
        endif
    endif
    
    DYLIB_EXT = so
    SHARED_FLAG = -shared
    
    # Check if real GCC is available (needed for nested functions in blpa.c)
    GCC_REAL := $(shell which gcc-15 2>/dev/null || which gcc-14 2>/dev/null || which gcc-13 2>/dev/null || which gcc-12 2>/dev/null || which gcc-11 2>/dev/null)
    ifneq ($(GCC_REAL),)
        CC = $(GCC_REAL)
        $(info Using real GCC for nested function support: $(GCC_REAL))
    else
        $(info Warning: macOS clang detected. blpa.c may not compile due to nested functions.)
        $(info Consider installing GCC via: brew install gcc)
    endif
    
else ifeq ($(UNAME_S),Linux)
    # Linux configuration
    $(info Detected Linux ($(UNAME_M)))
    
    # Try pkg-config first
    GSL_CFLAGS := $(shell pkg-config --cflags gsl 2>/dev/null)
    GSL_LIBS := $(shell pkg-config --libs gsl 2>/dev/null)
    ifneq ($(GSL_CFLAGS),)
        $(info Found GSL via pkg-config)
    else
        $(info GSL pkg-config not found, using defaults)
        GSL_LIBS = -lgsl -lgslcblas
    endif
    
    DYLIB_EXT = so
    SHARED_FLAG = -shared
    
else ifneq ($(findstring MINGW,$(UNAME_S)),)
    # Windows with MinGW/MSYS2
    $(info Detected Windows MinGW/MSYS2)
    
    # Try pkg-config first
    GSL_CFLAGS := $(shell pkg-config --cflags gsl 2>/dev/null)
    GSL_LIBS := $(shell pkg-config --libs gsl 2>/dev/null)
    ifneq ($(GSL_CFLAGS),)
        $(info Found GSL via pkg-config)
    else
        # Try common MinGW paths
        ifneq ($(wildcard /mingw64/include/gsl),)
            $(info Found GSL in /mingw64)
            GSL_CFLAGS = -I/mingw64/include
            GSL_LIBS = -L/mingw64/lib -lgsl -lgslcblas
        else
            $(info GSL not found, using defaults)
            GSL_LIBS = -lgsl -lgslcblas
        endif
    endif
    
    DYLIB_EXT = dll
    SHARED_FLAG = -shared
    CC = gcc
    
else ifeq ($(OS),Windows_NT)
    # Windows (fallback)
    $(info Detected Windows)
    GSL_CFLAGS = 
    GSL_LIBS = -lgsl -lgslcblas
    DYLIB_EXT = dll
    SHARED_FLAG = -shared
    
else
    # Default fallback for other Unix-like systems
    $(info Detected other Unix-like system: $(UNAME_S))
    GSL_CFLAGS := $(shell pkg-config --cflags gsl 2>/dev/null)
    GSL_LIBS := $(shell pkg-config --libs gsl 2>/dev/null)
    ifeq ($(GSL_LIBS),)
        GSL_LIBS = -lgsl -lgslcblas
    endif
    DYLIB_EXT = so
    SHARED_FLAG = -shared
endif

# Final compiler flags
ALL_CFLAGS = $(CFLAGS) $(GSL_CFLAGS)
ALL_LIBS = $(LIBS) $(GSL_LIBS)

# Targets
all: libemlpa.$(DYLIB_EXT) libblpa.$(DYLIB_EXT)

libemlpa.$(DYLIB_EXT): emlpa.c Makefile
	$(CC) $(ALL_CFLAGS) $(SHARED_FLAG) -o $@ emlpa.c $(ALL_LIBS)

libblpa.$(DYLIB_EXT): blpa.c Makefile
	@echo "Building libblpa with $(CC)..."
	@$(CC) $(ALL_CFLAGS) $(SHARED_FLAG) -o $@ blpa.c $(ALL_LIBS) || { \
		echo ""; \
		echo "ERROR: Failed to compile blpa.c"; \
		echo "This is likely due to nested function support in blpa.c"; \
		echo ""; \
		if [ "$(UNAME_S)" = "Darwin" ]; then \
			echo "macOS Solution:"; \
			echo "  brew install gcc"; \
			echo "  make clean && make"; \
			echo ""; \
			echo "Alternative: Use only EM algorithm (libemlpa.so is working)"; \
		else \
			echo "Try installing a newer GCC version"; \
		fi; \
		echo ""; \
		exit 1; \
	}

# Maintain compatibility with original .so targets (only if needed)
ifneq ($(DYLIB_EXT),so)
libemlpa.so: libemlpa.$(DYLIB_EXT)
	cp libemlpa.$(DYLIB_EXT) libemlpa.so

libblpa.so: libblpa.$(DYLIB_EXT)
	cp libblpa.$(DYLIB_EXT) libblpa.so
endif

# Cleanup
clean:
	rm -f libemlpa.* libblpa.*

# Dependency checking
check:
	@echo "=== Dependency Check ==="
	@echo "Platform: $(UNAME_S) $(UNAME_M)"
	@echo "Compiler: $(CC)"
	@echo "GSL CFLAGS: $(GSL_CFLAGS)"
	@echo "GSL LIBS: $(GSL_LIBS)"
	@echo ""
	@echo "Checking compiler..."
	@command -v $(CC) >/dev/null 2>&1 || { \
		echo "ERROR: $(CC) not found"; \
		echo "Please install a C compiler"; \
		exit 1; \
	}
	@echo "✓ Compiler $(CC) found"
	@echo ""
	@echo "Checking GSL headers..."
	@echo "#include <gsl/gsl_rng.h>" | $(CC) $(GSL_CFLAGS) -E -xc - >/dev/null 2>&1 || { \
		echo "ERROR: GSL headers not found"; \
		echo ""; \
		echo "Installation instructions:"; \
		echo "  macOS:           brew install gsl"; \
		echo "  Ubuntu/Debian:   sudo apt-get install libgsl-dev"; \
		echo "  Fedora/RHEL:     sudo yum install gsl-devel"; \
		echo "  Windows/MSYS2:   pacman -S mingw-w64-x86_64-gsl"; \
		echo ""; \
		exit 1; \
	}
	@echo "✓ GSL headers found"
	@echo ""
	@echo "Checking GSL libraries..."
	@echo "int main(){return 0;}" | $(CC) $(GSL_CFLAGS) -xc - $(ALL_LIBS) -o /tmp/gsl_test.$$$$ 2>/dev/null && rm -f /tmp/gsl_test.$$$$ || { \
		echo "ERROR: GSL libraries not found or not linkable"; \
		echo "Headers found but libraries missing or incompatible"; \
		exit 1; \
	}
	@echo "✓ GSL libraries found and linkable"
	@echo ""
	@echo "All dependencies satisfied! Ready to build."

# Help
help:
	@echo "Latent Profile Analysis - Cross-Platform Build System"
	@echo "====================================================="
	@echo ""
	@echo "Detected Configuration:"
	@echo "  Platform:    $(UNAME_S) $(UNAME_M)"
	@echo "  Compiler:    $(CC)"
	@echo "  Library Ext: $(DYLIB_EXT)"
	@echo "  GSL CFLAGS:  $(GSL_CFLAGS)"
	@echo "  GSL LIBS:    $(GSL_LIBS)"
	@echo ""
	@echo "Available Targets:"
	@echo "  make          - Build shared libraries"
	@echo "  make check    - Check all dependencies"
	@echo "  make clean    - Remove built libraries"
	@echo "  make help     - Show this help message"
	@echo ""
	@echo "Quick Start:"
	@echo "  1. make check    # Verify dependencies"
	@echo "  2. make          # Build libraries"
	@echo "  3. Install uv and run with uv for Python"
	@echo "     curl -LsSf https://astral.sh/uv/install.sh | sh"
	@echo "     uv run em_wine.py    # Test with example"

# Compatibility targets (maintain original interface)
emlpa: libemlpa.$(DYLIB_EXT)
blpa: libblpa.$(DYLIB_EXT)

.PHONY: all clean check help emlpa blpa