# =============================================================================
# Numerical Methods Solver Lab - build file
#
# Single-file C programs, no external dependencies beyond the Win32 API.
# Requires a MinGW GCC (this project was developed with the GCC 4.6 bundled
# with GFortran 4.6). Run with GNU make / mingw32-make:
#
#     make            # build every app into build/
#     make ode_gui    # build just the ODE / state-space simulator
#     make clean      # remove build/
# =============================================================================

CC      := gcc
CSTD    := -std=c99
# -O2                      optimised release build
# -fstack-protector        stack canaries (see docs/SECURITY_REPORT.md).
#                          Use -fstack-protector-strong on GCC >= 4.9.
# -mwindows                GUI subsystem, no console window behind the app
# --nxcompat/--dynamicbase DEP + ASLR exploit mitigations
CFLAGS  := $(CSTD) -O2 -fstack-protector
LIBS    := -lgdi32 -luser32 -lm
LDFLAGS := -mwindows -Wl,--nxcompat,--dynamicbase

BUILD   := build

# Flagship + sibling GUI apps (src/*.c) and the legacy console versions.
GUI_APPS    := ode_gui eq_gui interp_gui diffint_gui pde_gui
LEGACY_APPS := ode_solver ode_euler

.PHONY: all clean $(GUI_APPS) $(LEGACY_APPS)

all: $(GUI_APPS) $(LEGACY_APPS)

$(GUI_APPS): %: src/%.c | $(BUILD)
	$(CC) $(CFLAGS) $< -o $(BUILD)/$@.exe $(LIBS) $(LDFLAGS)

$(LEGACY_APPS): %: src/legacy/%.c | $(BUILD)
	$(CC) $(CFLAGS) $< -o $(BUILD)/$@.exe $(LIBS) $(LDFLAGS)

$(BUILD):
	mkdir -p $(BUILD)

clean:
	rm -rf $(BUILD)
