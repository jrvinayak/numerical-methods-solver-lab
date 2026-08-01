# Numerical Methods Solver Lab

> Native Windows GUI apps that turn classical numerical-analysis theory into
> interactive, plot-as-you-go solvers — written in plain C on the raw Win32 API,
> no frameworks, no dependencies.

**Headline app:** an **ODE / state-space simulator** with **17 hand-implemented
integrators** — from forward Euler to adaptive Dormand–Prince `ode45` — that
integrates `x' = Ax + Bu`, `y = Cx + Du` live and overlays runs so you can *see*
the difference between methods.

<p>
  <img alt="Language: C99" src="https://img.shields.io/badge/language-C99-blue">
  <img alt="Platform: Windows" src="https://img.shields.io/badge/platform-Windows%20(Win32%20API)-0078D6">
  <img alt="Dependencies: none" src="https://img.shields.io/badge/dependencies-none-brightgreen">
  <img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green">
  <img alt="Built with Claude Code" src="https://img.shields.io/badge/built%20with-Claude%20Code-D97757">
</p>

---

## Why this project

I know the numerical methods — the point of this repo is showing I can take that
solver knowledge and ship it as real, usable software. Each app is a single C
file that talks directly to the Win32 API: I own the message loop, the GDI
plotting, the text-box parsing, and every line of the numerics. No SciPy, no
MATLAB, no plotting library doing the interesting part for me.

The suite was built with **[Claude Code](https://claude.com/claude-code)** as a
pair-programmer: I drove the mathematical design and the solver choices; Claude
Code accelerated the Win32 boilerplate, the refactors, and a full pre-release
security review (see [`docs/SECURITY_REPORT.md`](docs/SECURITY_REPORT.md)).

## Screenshots

> _Drop PNGs into [`docs/screenshots/`](docs/screenshots/) and link them here._

| ODE simulator (live plot + solver dropdown) | Method comparison (held overlays) |
|---|---|
| _`docs/screenshots/ode_gui.png`_ | _`docs/screenshots/ode_compare.png`_ |

---

## ⭐ Flagship — `ode_gui` : LTI state-space simulator

Simulate any linear time-invariant system entirely in one window:

```
x' = A x + B u(t)          (state equation)
y  = C x + D u(t)          (output equation)
```

Type the `A, B, C, D` matrices and initial state `x0` into the control panel,
define the input `u(t)` as a piecewise-linear breakpoint table, pick a solver,
hit **RUN**, and watch every output curve draw live on the right. Tick **HOLD**
and run again with a different method or step size to overlay the results and
compare accuracy and stability by eye.

### 17 solvers, all written from scratch

| Family | Methods |
|---|---|
| **Explicit fixed-step** | Forward Euler · RK2 · RK3 · RK4 · RK5 · Adams–Bashforth 4 |
| **Implicit fixed-step** | Backward Euler · Trapezoidal · TR-BDF2 · Radau IIA · Gear/BDF2 · Adams–Moulton PECE (ABM4) · Milne–Simpson predictor–corrector · implicit extrapolation |
| **Adaptive (error-controlled)** | `ode45` — Dormand–Prince 4(5) · `ode23` — Bogacki–Shampine 2(3) · `ode23t` — adaptive trapezoidal |

- **One generic Newton–Raphson** solves the nonlinear stage equations for
  *every* implicit method, via residual callbacks — so backward Euler,
  trapezoidal, Radau and BDF2 all reuse the same core.
- **Adaptive solvers pick their own step size** from the rel/abs tolerance
  boxes; the `dt` box is only their *initial* step.
- **A solver registry** (name + function pointer + flags) drives a
  method-agnostic simulation loop: the driver just calls "advance one step"
  repeatedly and never knows which scheme it is running.

### Architecture

`main()` only builds the window and pumps the message loop; all the work is
wired through **input → solver → output callbacks** dispatched by the window
procedure — a clean separation that makes the solver core independent of the
GUI. Under the hood the file is organized in numbered sections: linear algebra,
system model, Newton–Raphson, fixed-step solvers, adaptive solvers with error
control, the solver registry, growable run logging, and the GDI plot plumbing.

**Earlier iterations** of this app live in [`src/legacy/`](src/legacy/) and show
the progression from a first Euler prototype to the full solver library:
`ode_euler.c` → `ode_solver.c` (console + GUI hybrid) → `ode_gui.c` (the
single-window app above).

---

## The rest of the suite

Same philosophy — single C file, Win32 GUI, live plot, "hold to compare" —
applied across a numerical-methods course:

| App | Domain | Methods implemented |
|---|---|---|
| [`ode_gui.c`](src/ode_gui.c) ⭐ | ODEs / state-space | 17 integrators (see above) |
| [`eq_gui.c`](src/eq_gui.c) | Equations & eigenvalues | False position, Newton–Raphson, fixed-point; Gauss elimination / Gauss–Jordan / inverse; Jacobi & Gauss–Seidel; eigenvalue methods |
| [`interp_gui.c`](src/interp_gui.c) | Interpolation & approximation | Lagrange, Newton divided / forward / backward differences, natural & clamped cubic splines |
| [`diffint_gui.c`](src/diffint_gui.c) | Differentiation & integration | Finite-difference derivatives of tabulated data; keypad-entered `f(x)` integration |
| [`pde_gui.c`](src/pde_gui.c) | Linear 2nd-order PDEs | Finite-difference solver for Laplace, Poisson, heat and wave equations on a rectangle |

Several apps share reusable building blocks — an **expression-engine keypad**
for typing `f(x)`, the **GDI plot panel**, and the **hold/overlay** comparison
workflow.

---

## Repository layout

```
.
├── src/
│   ├── ode_gui.c        ⭐ flagship ODE / state-space simulator (17 solvers)
│   ├── eq_gui.c            equations, linear systems, eigenvalues
│   ├── interp_gui.c        interpolation & approximation
│   ├── diffint_gui.c       numerical differentiation & integration
│   ├── pde_gui.c           2nd-order PDEs by finite differences
│   └── legacy/             earlier ODE prototypes + a toolchain sanity check
│       ├── ode_solver.c
│       ├── ode_euler.c
│       └── hello.c
├── docs/
│   ├── SECURITY_REPORT.md  pre-distribution security review of ode_gui.exe
│   └── screenshots/
├── Makefile             build with GNU make / mingw32-make
├── build.bat            build on Windows (cmd)
└── LICENSE
```

---

## Build & run

**Requirements:** a MinGW GCC on Windows. Developed with the **GCC 4.6** bundled
inside GFortran 4.6 (`C:\Program Files (x86)\GFortran\4.6\bin`); any modern
MinGW-w64 works too. The only libraries linked are Windows' own `gdi32`,
`user32` and the C math lib — **nothing to install.**

### With make

```bash
make            # build every app into build/
make ode_gui    # build just the flagship
make clean
```

### On Windows (cmd)

```bat
build.bat            :: build everything into build\
build.bat ode_gui    :: build just the flagship
```

### Or a single file by hand

```bash
gcc -std=c99 -O2 -fstack-protector src/ode_gui.c -o ode_gui.exe ^
    -lgdi32 -luser32 -lm -mwindows -Wl,--nxcompat,--dynamicbase
```

> `-fstack-protector`, `-mwindows`, `--nxcompat` and `--dynamicbase` are the
> hardening flags from the security review (DEP, ASLR, stack canaries, and no
> stray console window). On GCC ≥ 4.9 use `-fstack-protector-strong`.

Then run the produced `.exe` from `build/`. Compiled binaries are **not** checked
in (see [`.gitignore`](.gitignore)) — build them yourself in seconds.

---

## Security

`ode_gui.exe` was given a pre-distribution security review: input-handling
audit, binary-mitigation check, and a rebuild that adds DEP, ASLR and stack
canaries. Verdict: no exploitable input-handling vulnerabilities; the only
residual is that the binaries are **unsigned** (expect a SmartScreen prompt).
Full writeup in [`docs/SECURITY_REPORT.md`](docs/SECURITY_REPORT.md).

## Built with Claude Code

This project was developed with [Claude Code](https://claude.com/claude-code)
as an AI pair-programmer — used for Win32 scaffolding, refactoring the solver
registry, and the security review — while the numerical design and solver
selection were mine.

## Author

**Ramanuja Jagananthan**

## License

Released under the [MIT License](LICENSE).
