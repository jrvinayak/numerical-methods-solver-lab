# Security Inspection Report — `ode_gui.exe`

| | |
|---|---|
| **Subject** | `ode_gui.exe` (built from `ode_gui.c`), plus the four sibling apps rebuilt with the same fixes |
| **Location** | `C:\d\claude\prj1` |
| **Date of inspection** | 2026-07-05 |
| **Purpose** | Pre-distribution review: "Is there a vulnerability I should know before shipping to others?" |
| **Verdict** | No exploitable input-handling vulnerabilities in the source. The original binary shipped with **zero exploit mitigations** (no DEP, no ASLR, no stack cookies); this was fixed by rebuilding. Remaining risk: the executable is **unsigned** (SmartScreen warning, AV false positives). |

---

## 1. Nature of the file inspected

`ode_gui.exe` is a native Windows GUI application written in a single C source file
(`ode_gui.c`, ~1,600 lines). It simulates LTI state-space systems
(`x' = Ax + Bu`, `y = Cx + Du`) with 17 ODE solvers (fixed-step, implicit and
adaptive), drawn live into a GDI plot.

**Original binary characteristics (before fixes):**

| Property | Value |
|---|---|
| Format | PE32, 32-bit x86 |
| Compiler | GCC 4.6.2 (MinGW, bundled with GFortran 4.6, released 2011) |
| Subsystem | 3 = console (a console window opened behind the GUI) |
| Linked runtime | `msvcrt.dll` (system CRT) + statically linked libgcc |
| Imports | `KERNEL32.dll`, `USER32.dll`, `GDI32.dll`, `msvcrt.dll` only |
| Signature | None (unsigned) |

**Attack surface assessment.** The program reads input **only from its own GUI text
boxes**. It opens no files, no network sockets, no command-line arguments, no named
pipes/IPC, and no registry data. Consequently there is no channel through which a
*remote or third-party* attacker can deliver malicious input; the only party who can
feed it data is the local user operating it. This makes the realistic severity of any
memory bug "local crash," not "compromise." The inspection therefore focused on
(a) robustness of the input parsing, and (b) the binary-level hardening that protects
recipients if a bug is ever found later.

---

## 2. Vulnerability classes expected (threat model)

For a C Win32 GUI program of this type, the classes worth checking are:

1. **Stack/heap buffer overflows** in the text-to-matrix parsers (classic `strcpy`/unbounded `sscanf` mistakes).
2. **Format-string vulnerabilities** (user text reaching a `printf`-family format argument).
3. **Integer overflows** feeding allocations or loop bounds.
4. **Unbounded memory growth / DoS** from adversarial numeric settings (tiny `dt`, huge `sim time`).
5. **Truncation-without-termination** pitfalls of old MinGW `snprintf`/`strncat` usage.
6. **Missing binary mitigations** — DEP/NX, ASLR (+ `.reloc` section), stack canaries, high-entropy VA; expected to be absent from a 2011 toolchain.
7. **DLL dependency / DLL-planting issues** — MinGW builds frequently import `libgcc_s_dw2-1.dll`, which is missing on recipients' machines and loadable from the exe's directory.
8. **Distribution trust** — unsigned binaries trigger SmartScreen and AV false positives.

---

## 3. Tests run, and results

### 3.1 Source-code audit (manual review of `ode_gui.c`)

| Check | Result |
|---|---|
| Text-box reads | ✅ Safe — all use `GetWindowTextA(hwnd, buf, size)` with explicit buffer sizes |
| Matrix parser `parse_bracket_matrix()` | ✅ Safe — copies at most `sizeof(work)` bytes, bounds-checks every element write against `max_elems`, validates row/column consistency |
| Dimension checks in `cb_collect_inputs()` | ✅ Safe — A forced square ≤ 10×10, B/C/D cross-checked against inferred n/m/p before `memcpy` |
| Format strings | ✅ Safe — every `cb_status()`/`snprintf` call has a **literal** format string; user text is only ever an argument |
| `strncat` in `cb_run()` | ✅ Correct idiom: `strncat(tail, one, sizeof(tail)-strlen(tail)-1)` |
| Sample log growth (`runlog_push`) | ✅ Bounded — hard cap `MAX_SAMPLES` (2,000,000), `realloc` failure handled gracefully ("sample cap hit") |
| Integer overflow | ⚠️ Minor, not exploitable — `(int)(sim_time/dt)` overflows `int` for absurd inputs (e.g. 1e18/1e-9); in practice the loop simply does not run. Robustness nit, no memory effect |
| NaN/Inf inputs | ⚠️ Cosmetic — nonsense values produce garbage plots, never out-of-bounds access |
| Old-CRT `snprintf` semantics | ✅ Not an issue — MinGW runtime supplies C99-compliant (null-terminating) `snprintf`/`vsnprintf` |

**Conclusion:** no exploitable memory-safety or injection defect found in the input paths.

### 3.2 Binary (PE header) inspection — *the significant findings*

Parsed the PE headers directly with PowerShell (script in §5.2).

| Property | Original exe | Meaning |
|---|---|---|
| `DllCharacteristics` | **`0x0000`** | Every mitigation off |
| DEP / NXCOMPAT (0x0100) | ❌ absent | Data pages executable — trivial shellcode execution if any bug is found |
| ASLR / DYNAMICBASE (0x0040) | ❌ absent | Fixed load address, trivially predictable |
| `.reloc` section | ❌ stripped | ASLR impossible even if the bit were set |
| Stack canaries (`__stack_chk`) | ❌ none | No overflow detection |
| Subsystem | 3 (console) | Stray console window — quality, not security |

### 3.3 Import-table parse (DLL dependency check)

A raw string scan showed `libgcc_s_dw2-1.dll` inside the binary — a potential shipping
blocker (it would load on this PC only because the GFortran `bin` dir is on PATH).
Parsing the **actual import directory** resolved it: the import table contains only
`GDI32.dll, KERNEL32.dll, msvcrt.dll, USER32.dll`. The DLL name was an inert embedded
string; libgcc is statically linked. **No dependency or DLL-planting issue.** ✅

### 3.4 Toolchain capability probes

Tested what the old GCC 4.6 could enable: `-fstack-protector` works (emits
`__stack_chk`), `-Wl,--nxcompat,--dynamicbase` accepted, and `-Wl,--pic-executable`
produces a real `.reloc` section (genuine ASLR). Used for an interim hardened 32-bit
build, then superseded by the modern-toolchain rebuild (§4).

### 3.5 Numerical regression tests (headless harnesses)

Each app's solvers are pure C functions, so test programs `#include` the app source
(with `main` renamed) and check results against analytic values. Run before and after
the rebuild — **identical results on both compilers**:

- Newton–Raphson root of `x³−x−2` in 4 iterations; false position and fixed-point converge to the same root
- `‖A·A⁻¹ − I‖max ≈ 7e-18`; Jacobi (29 sweeps) vs Gauss–Seidel (16) as theory predicts
- Power method eigenvalue = `(5+√5)/2` to 10 digits
- Romberg exact to 1e-14; 3-point Gauss–Legendre exact for a degree-5 polynomial
- Heat/wave/Laplace FDM solutions match analytic solutions at discretization accuracy; SOR (240 sweeps) < Gauss–Seidel (1985) < Jacobi (3724)

### 3.6 Launch smoke tests

Every rebuilt exe started, created its main window, and ran until killed — checked
after each rebuild stage.

---

## 4. Fixes made

**Fix 1 — interim: hardened 32-bit rebuild** with the existing GCC 4.6
(`-fstack-protector -mwindows -Wl,--pic-executable,--nxcompat,--dynamicbase`).

**Fix 2 — final: modern 64-bit toolchain.** Downloaded **w64devkit v2.8.0** (portable
MinGW-w64, **GCC 16.1.0**, 57 MB, no installer) into `.tools\w64devkit` and rebuilt
**all five apps** (`ode_gui`, `eq_gui`, `interp_gui`, `diffint_gui`, `pde_gui`):

```
gcc -std=c99 -O2 -fstack-protector-strong app.c -o app.exe ^
    -lgdi32 -luser32 -mwindows -Wl,--nxcompat,--dynamicbase,--high-entropy-va
```

> Gotcha found during the rebuild: the GFortran 4.6 directory on PATH shadowed the new
> assembler (`Error: bad register name %rax`). The w64devkit `bin` directory must be
> **first** on PATH when building.

**Verified state of every shipped exe after the fix:**

| Property | Before | After |
|---|---|---|
| Architecture | 32-bit PE32 | **x64 PE32+** |
| DEP / NXCOMPAT | ❌ | ✅ |
| ASLR + `.reloc` | ❌ | ✅ with **high-entropy VA** |
| Stack canaries | ❌ | ✅ (`-fstack-protector-strong`) |
| Subsystem | console | GUI (no stray console) |
| Imports | system DLLs only | system DLLs only (`+ADVAPI32` for canary seeding) |
| Numerics | verified | verified identical |

---

## 5. Tools and commands used

### 5.1 Build

```powershell
# old toolchain (original + interim hardened build)
& "C:\Program Files (x86)\GFortran\4.6\bin\gcc.exe" -std=c99 app.c -o app.exe -lgdi32 -luser32

# final shipping build (w64devkit bin must be FIRST on PATH)
$env:PATH = "C:\d\claude\prj1\.tools\w64devkit\bin;" + $env:PATH
gcc -std=c99 -O2 -fstack-protector-strong app.c -o app.exe `
    -lgdi32 -luser32 -mwindows "-Wl,--nxcompat,--dynamicbase,--high-entropy-va"
```

### 5.2 PE header inspection (no external tools needed)

```powershell
$b  = [IO.File]::ReadAllBytes('ode_gui.exe')
$pe = [BitConverter]::ToInt32($b, 0x3C)                    # e_lfanew
[BitConverter]::ToUInt16($b, $pe + 4)                      # Machine: 0x014C=x86, 0x8664=x64
[BitConverter]::ToUInt16($b, $pe + 24)                     # Magic: 0x10B=PE32, 0x20B=PE32+
[BitConverter]::ToUInt16($b, $pe + 24 + 68)                # Subsystem: 2=GUI, 3=console
$dllch = [BitConverter]::ToUInt16($b, $pe + 24 + 70)       # DllCharacteristics
[bool]($dllch -band 0x0040)   # ASLR (DYNAMICBASE)
[bool]($dllch -band 0x0100)   # DEP  (NXCOMPAT)
[bool]($dllch -band 0x0020)   # High-entropy VA (x64)
```

Plus: section-table walk for `.reloc`, import-directory walk (data directory 1;
offset `opt+104` for PE32, `opt+120` for PE32+) for true DLL imports, and an ASCII
scan for `__stack_chk` to confirm canaries. Equivalent off-the-shelf tools:
`dumpbin /headers /imports` (VS), `objdump -x` (w64devkit), or winchecksec.

### 5.3 Testing

```powershell
# headless numeric harnesses (include the app source with main renamed)
#   #define main app_main
#   #include "C:/d/claude/prj1/ode_gui.c"
gcc -std=c99 test_eq.c -o test_eq.exe -lgdi32 -luser32 ; .\test_eq.exe

# launch smoke test
$p = Start-Process .\ode_gui.exe -PassThru
Start-Sleep -Milliseconds 1500
-not $p.HasExited            # still running = window up, no crash
Stop-Process -Id $p.Id
```

### 5.4 Toolchain acquisition

```powershell
Invoke-RestMethod 'https://api.github.com/repos/skeeto/w64devkit/releases/latest'
Invoke-WebRequest <asset url> -OutFile w64devkit-sfx.exe
.\w64devkit-sfx.exe -y "-oC:\d\claude\prj1\.tools"          # self-extracting 7z
```

---

## 6. Residual risks and recommendations

1. **Unsigned executables** (the one remaining shipping issue). Recipients will see a
   SmartScreen "Windows protected your PC" prompt, and unsigned MinGW exes are common
   antivirus false-positive targets. Options:
   - *Azure Trusted Signing* (~$10/mo, individuals with verifiable identity history) or
     *Certum Open Source Code Signing* (~€70 + token) or an OV cert from
     Sectigo/DigiCert (~$100–400/yr, hardware token). Then:
     `signtool sign /fd SHA256 /tr http://timestamp.digicert.com /td SHA256 /a ode_gui.exe`
   - For small-scale sharing: skip signing, publish SHA-256 hashes
     (`Get-FileHash ode_gui.exe`) and tell recipients to use "More info → Run anyway".
   - A self-signed certificate does **not** help SmartScreen.
2. **64-bit only**: the new exes will not run on 32-bit Windows (rare in 2026). Keep the
   GCC 4.6 interim recipe if a 32-bit build is ever needed.
3. **Minor robustness nits** (non-security): clamp `sim_time/dt` before the `int` cast;
   optionally validate numeric fields for NaN/Inf and report instead of plotting garbage.
4. If the apps ever gain **file loading, command-line, or network input**, the threat
   model changes materially — re-audit the parsers at that point (they become the
   attack surface).
