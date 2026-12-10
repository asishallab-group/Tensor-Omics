
# Tensor Omics

## About

Tensor Omics is a high-performance framework for explainable, geometry-based analysis of multimodal omics and related high-dimensional datasets. Instead of relying on black-box models, it treats expression profiles, clinical measures, or socioeconomic indicators as vectors in semantically meaningful spaces (e.g. tissues, disease stages, conditions). By measuring distances, angles, projections, and trajectories in these spaces, Tensor Omics enables direct comparison of activity across genes, paralogs, sexes, species, or patient groups. This geometric approach makes complex multivariate patterns interpretable and reproducible while remaining robust to sparsity and noise.

Designed for distributed high-performance computing, Tensor Omics is implemented in Fortran and C, using data-oriented parallel kernels and compiler-driven optimization (including vectorization and multicore execution when enabled). This makes the algorithms naturally decomposable into largely independent tasks, suitable for federated datasets where privacy and efficiency are critical. Scientific use cases include: detecting disease biomarkers and subtype-specific trajectories in medical data; quantifying divergence and neofunctionalization of gene duplicates in plant and animal transcriptomes; and reconstructing global gender-equality trajectories from socioeconomic indicators. Across these domains, Tensor Omics provides a unified, geometry-driven methodology for discovering explanatory patterns in heterogeneous, high-dimensional data.

### Key Features

* **Geometry-based analysis**: distances, angles, projections, and trajectory shifts are used as primary primitives.
* **Explainable outputs**: results are interpretable in terms of vector geometry rather than opaque model coefficients.
* **Multi-modal integration**: unifies transcriptomics, proteomics, metabolomics, clinical, or socioeconomic data within one framework.
* **Parallel and federated**: implemented in Fortran/C with data-oriented parallel kernels and compiler-level optimization for efficient large-scale computation on distributed datasets.
* **Robust to sparsity and noise**: percentile-based empirical thresholds and local geometric measures enable stability.
* **Broad applications**: demonstrated on medical biomarker discovery, gene duplication outcomes, developmental trajectories, and socioeconomic indicators.

*Tensor Omics shows that geometry, when treated not as preprocessing but as the central instrument of analysis, can open entirely new ways to read complex biological and social data — simple, transparent, and surprisingly powerful.*

Please read the manuscript `./misc/Tensor_Omics_Methods.pdf` for a detailed method description.

The **user manual**, a cookbook of analysis recipes, is `./misc/tox-manual/tox_manual.pdf`; CI builds it on `main` from its LaTeX sources in `misc/tox-manual/`. The older API-reference manual remains on the [`general_documentation`](https://github.com/asishallab-group/Tensor-Omics/tree/general_documentation) branch at `misc/tox_manual.pdf`.

### Project Structure

This repository contains the source code, methods, snippets, and tests for the **Tensor Omics (TOX)** project.

```
/build
  └── ...       # Compiled Fortran binaries and intermediate build files

/doc
  └── ...       # Documentation generated automatically using FORD (Fortran documentation tool)

/external
  └── ...       # Third-party Fortran sources (e.g. LOESS) and compiled external libraries

/material
  └── ...       # Example/reference datasets (.tsv) used by tests and demos

/misc
  └── ...       # Tensor Omics documentation, coding guides and helper dockerfile to compile the project

/python
  └── ...       # Python scripts that execute pipeline logic and invoke subroutines

/r
  └── ...       # R package that executes pipeline logic and invokes subroutines

/snippets
  └── ...       # Code templates or reusable short logic blocks

/src
  ├── tox/      # the hand-written `_impl` modules -- the source of truth for the generated API
  ├── generated/# NOTHING here is hand-written; the generator owns it
  └── ...       # Fortran backend

/test
  └── ...       # Fortran testing

/helper
  ├── codegen/                  # the Fortran wrapper / C / Python / R / snippet generator
  └── generate_code.py          # its entry point

build.sh            # Generate the bindings, then build the shared library with fpm.toml's profiles
build_utils.sh      # Shared helper functions used by the build and test scripts
fpm.toml            # the build configuration (profiles and features), also holds the FORD config
codegen_guide.md    # How to write Fortran the code generator can wrap -- read before adding a procedure
authors.h           # Author metadata macros used in the FORD documentation
test_runner.sh      # Compile and run Fortran unit tests
run_all_tests.sh    # Run the full test suite (Fortran + Python + R)
```

* **`/build`** stores shared libraries, compiled objects, and binary files resulting from Fortran compilation. It keeps the repository clean by separating source from compiled code. `build.sh` copies the library it built to `build/libtensor_omics.so` (and with `--r-shlib` puts `build/tensoromics.so` beside it), where Python and R look for it.
* **`/doc`** contains auto-generated documentation built using [FORD](https://github.com/Fortran-FOSS-Programmers/ford) from annotated Fortran source files.
* **`/external`** bundles third-party Fortran sources (e.g. the LOESS routines in `external/loess_netlib/`) that `build.sh` installs as static libraries into `build/external/<compiler family>/lib`, where the link looks for them.
* **`/material`** holds example and reference datasets (`.tsv`) used by the tests and usage demonstrations.
* **`/misc`** contains the team's coding guidelines (`misc/Fortran_Coding_Guides.pdf`), the detailed method description (`misc/Tensor_Omics_Methods.pdf`), and the Dockerfile (`misc/gfortran.docker`) used to compile the project without installing anything beyond Docker. CI builds these PDFs and the user manual (`misc/tox-manual/tox_manual.pdf`) from their LaTeX sources on `main` (`.github/scripts/committed_pdfs.sh`), so edit the `.tex` files and do not commit a PDF.
* **`/python`** includes Python scripts that coordinate analysis workflows.
* **`/r`** includes the R package that coordinates analysis workflows.
* **`/snippets`** includes frequently used or testable units of logic reused across development stages. Snippets expose subroutine names and their arguments. Use the `f42:` prefix for F42-compliant infrastructure and the `tox:` prefix for application-specific subroutines. See `snippets/readme.md` for details.
* **`/src`** contains performance-critical Fortran code compiled during the build process. Subroutines that perform no I/O operations or memory allocations must be declared `pure`. `src/generated/` is written by the code generator -- edit anything outside it.
* **`/test`** contains unit tests for the Fortran subroutines. `asserts.f90` provides the assertion library; `run_tests.f90` is the central test program. Test files (`mod_test_*.f90`) generally correspond to full modules from `src/`, though newly added subroutines or utility functions from utils are sometimes isolated into their own test cases. See `test/readme.md` for details.
* **`/helper`** holds the code generator that writes the public API: the entry point around each `_impl` procedure (and the `_expert` tier beside it where there is one), plus the C, Python and R bindings and the VS Code snippets. See [`codegen_guide.md`](./codegen_guide.md) for how to write Fortran it can wrap, `helper/codegen/README.md` for the generator itself, and `helper/readme.md` for the folder.

---

## Requirements

See [Install / Compilation](#install--compilation) for step-by-step setup instructions with Docker or native toolchain. For a native setup, you need:

| Requirement | Version | Notes |
|---|---|---|
| gfortran | ≥ 15 | Available natively on Arch Linux and macOS (Homebrew); use Docker on other systems |
| fpm | ≥ 0.14.0 | Fortran package manager; the build scripts stop below it (see [Installing fpm](#installing-fpm)) |
| libzip | ≥ 1.11 | Required for archive handling |
| xxhash (XXH3) | ≥ 0.8 | Required for hashing |
| Python | ≥ 3.7 + NumPy + pandas | Python integration |
| R | ≥ 3.6 | R integration (the binding is pure C `.Call`; no Rcpp needed). Optional: without R, `build.sh` builds without the R binding and says so |
| gdb | optional | Needed only for `--debug` flag |

[FORD](https://github.com/Fortran-FOSS-Programmers/ford) (`pip install ford`) is needed to run the code generator, which every build does unless `--skip-code-generation` is passed; the generated sources are committed, so a build without it warns and compiles what is in the tree. It also regenerates the API documentation.

---

## Get the code

Clone the repository from GitHub:

```bash
git clone https://github.com/asishallab-group/Tensor-Omics.git
cd Tensor-Omics
```

---

## Install / Compilation

We recommend using the provided **Docker image**: it comes with gfortran 15 and all required dependencies pre-installed, so no system-level changes are needed. If you already have gfortran 15+ installed, you can also compile natively.

### Using Docker (recommended)

Install Docker as explained for your operating system in the [Docker documentation](https://docs.docker.com/get-docker/).

**Step 1:** Build the Docker image from the Dockerfile provided in `misc/`:

```bash
cd misc
docker build -t arch-gfortran -f gfortran.docker .
cd ..
```

**Step 2:** Compile the project inside the container:

```bash
docker run -it -v $(pwd):/opt -w /opt arch-gfortran ./build.sh
```

### Native compilation

If you have **gfortran ≥ 15** installed, compile directly with `build.sh`. It compiles all files in `src/`, places compiled objects under `build/<compiler>_<hash>/`, and copies the resulting shared library (`libtensor_omics.so`) into `build/` so that Python and R always find it at the same path.

gfortran 15 is readily available on rolling-release or well-equipped systems. For most other Linux distributions and Windows, **we recommend Docker** since gfortran 15 is not yet available in standard package repositories (May 2026).

**Arch Linux** (rolling release — always has the latest GCC):

```bash
sudo pacman -S gcc-fortran
```

**macOS** (via [Homebrew](https://brew.sh)):

```bash
brew install gcc
```

On Ubuntu/Debian, gfortran 15 is not available in the standard repositories. Use the [Docker path](#using-docker-recommended) instead.

### Installing fpm

TensorOmics needs **fpm 0.14.0 or later**: its `fpm.toml` relies on 0.14.0 keeping a separate library for each set of binding features, and on fpm#1323 being fixed (a run that failed before linking left an old library in place). `build.sh` and `test_runner.sh` stop with `fpm 0.14.0 or later is required (found X)` below it. Any of:

```bash
brew install fpm                                  # macOS and Linux (Homebrew)
conda install -c conda-forge fpm                  # conda
curl -fL -o ~/.local/bin/fpm https://github.com/fortran-lang/fpm/releases/download/v0.14.0/fpm-0.14.0-linux-x86_64-gcc-14 \
  && chmod +x ~/.local/bin/fpm                    # the release binary (Linux x86_64)
```

`fpm --version` shows what you have. The Docker image installs 0.14.0.

### Building

**Default** — the development build: every compiler at `-O0`, with the C binding (Python) and, if R is installed, the R binding. It is what the tests run against:

```bash
./build.sh
```

**Maximum performance** — the `release` profile: `-O3` plus the per-compiler optimisation flags in `fpm.toml`. They include `-march=native` (gfortran) and `-xHost` (ifx), so the library is for **this** machine, not one to copy to others:

```bash
./build.sh --max-performance
```

**Debug build** — the `debug` profile: debug symbols, runtime checks and every warning (`-std=f2023` / `-stand f23`), at `-O0`; CI builds it as its standards gate:

```bash
./build.sh --diagnostics          # the build
./test_runner.sh --debug          # the same, with the tests run under gdb
```

**Intel Fortran Compiler**:

```bash
FC=ifx ./build.sh --max-performance
```

### The two ways to build the R binding

The R binding is C code (`.Call` shims, generated into `src/generated/bindings/r/`) that has to be compiled against R's headers. Either build below gives R the same functions; `r/load_tensor_omics.R` finds whichever was built.

| | Route 1: the `r-binding` feature (default) | Route 2: R's own toolchain (`--r-shlib`) |
|---|---|---|
| Command | `./build.sh` (R installed) | `./build.sh --r-shlib` |
| What it builds | one library, `build/libtensor_omics.so`, with the R binding in it | `build/libtensor_omics.so` without it, and `build/tensoromics.so` beside it, which links to the library |
| Who compiles the shims | fpm, with the C compiler that goes with the Fortran compiler (gcc, icx, nvc), R's headers given by `--c-flag "$(R CMD config --cppflags)"` | `R CMD SHLIB`: R's own compiler and flags (including your `~/.R/Makevars`) |
| Why | one artifact, one fpm command; also what Python loads | follows the R installation it is built with, and is the way towards an R package |
| After switching to another R | rebuild (`build.sh` notices the new include directory and rebuilds; with plain fpm, delete `build/<compiler>_*`) | rebuild (`R CMD SHLIB` uses the R on `PATH`) |

Without R on `PATH`, `build.sh` builds without the R binding and says `R not found -- building without the R binding (install R, or ignore this)`; `--r-shlib` without R stops instead. R chooses by what the objects contain, not by their dates: `build/libtensor_omics.so` when it carries the R binding (route 1, and a `tensoromics.so` beside it is ignored), else `build/tensoromics.so` (route 2); it stops when neither registers the binding, and says which object is wrong. Set `TOX_LIBRARY_DIR` to load from another directory, such as an installed `lib/`.

`tensoromics.so` finds the library beside it through its `RPATH` (`$ORIGIN`), so the two stay together: copy both, and rebuild both after a library build (`build.sh` does).

### Building without the scripts

`fpm.toml` holds the whole build configuration as profiles, so fpm alone builds everything but the generated sources (committed; `python helper/generate_code.py` regenerates them after a change to `src/`) and the LOESS archives, which cannot be an fpm dependency. Once per compiler:

```bash
(cd external/loess_netlib && fpm install --compiler gfortran --prefix ../../build/external/gfortran)
```

Then, with `gfortran`, `ifx` or `nvfortran` for `--compiler` (default `gfortran`):

```bash
fpm build                                                    # the development build (profile `default`)
fpm build --profile release                                  # optimised for this machine
fpm build --profile debug                                    # runtime checks and warnings
fpm build --profile with-r --c-flag "$(R CMD config --cppflags)"   # with the R binding (also release-with-r, debug-with-r)
fpm install --profile release --prefix ~/.local              # installs lib/libtensor_omics.so and the module files
```

The tests (`fpm build --tests` builds them with the library) need the library's directory on the library path, which fpm does not set (fpm#1258). With the same options for all three commands:

```bash
fpm build --tests
LD_LIBRARY_PATH="$(fpm build --list 2>&1 | grep -m1 'libtensor_omics.so$' | xargs dirname):$LD_LIBRARY_PATH" fpm test
```

Python takes the library from `TENSOR_OMICS_LIBRARY=<path to libtensor_omics.so>`; R from `TOX_LIBRARY_DIR=<its directory>` (a `-with-r` profile). Without the scripts, nothing deletes the build directories when something fpm cannot see changes: after a compiler upgrade, an edit of a hand-written header (`src/macros.h`), or a switch to another R, delete `build/<compiler>_*`. The profiles and what each is for are listed at the top of `fpm.toml`.

### Build options

Beyond the profiles above, `build.sh` accepts several options (which `test_runner.sh` inherits). Each selects a profile of `fpm.toml`, or its features where no profile fits:

| Options | R found (route 1) | no R, or `--r-shlib` |
|---|---|---|
| none | `--profile with-r` | (no profile: `default`) |
| `--max-performance` | `--profile release-with-r` | `--profile release` |
| `--diagnostics`, `--debug` | `--profile debug-with-r` | `--profile debug` |
| `--max-performance` with `--diagnostics` or `--debug` | the features of `with-r`, then `optimization,diagnostics` | the features of `default`, then `optimization,diagnostics` |
| `--override-flags=F` | features `required,libraries,c-binding,r-binding`, `--flag "F"` | features `required,libraries,c-binding`, `--flag "F"` |
| `--override-link-flags=L` | the features of `with-r` without `libraries` (plus the levels asked for), `--link-flag "L"` | the same of `default` |
| both | features `required,c-binding,r-binding`, `--flag "F"`, `--link-flag "L"` | features `required,c-binding`, `--flag "F"`, `--link-flag "L"` |

An override replaces only what it names: `--override-flags` the level (`unoptimized`, and what `--max-performance` and `--diagnostics` add), `--override-link-flags` the link libraries (`libraries`). `--directive=NO_C_BINDING` takes `c-binding` out of any of these lists.

Route 1 adds `--c-flag "$(R CMD config --cppflags)"`. Every build also gets `--build-dir build`, the directives as `--flag`/`--c-flag`, and `-Lbuild/external/<compiler family>/lib` as `--link-flag`, each even when empty, so `FPM_FFLAGS`, `FPM_CFLAGS`, `FPM_LDFLAGS` and `FPM_BUILD_DIR` in your environment do not reach the build. `build.sh` prints each fpm command it runs.

* `--compiler=<gfortran|ifx|nvfortran>` — compiler to use (defaults to `gfortran`), a name or a path; a version suffix is fine (`gfortran-15`, `/usr/bin/gfortran-15`). The `FC` environment variable is also honoured, with precedence `--compiler` > `$TOX_COMPILER` > `$FC`. A path containing a space is refused: fpm 0.14.0 splits it at the space. Another compiler needs `--i-want-to-use-this-compiler`.
  With `nvfortran` (26.9 or later; 25.7 miscompiles the JSON writer) the build takes care of two things itself: it reads nvfortran's own library directories, so it links even when another `ld` — Homebrew's, say — comes first on `PATH`; and it passes `-Mbackslash`, so a backslash in a string is an ordinary character as in standard Fortran. fpm compiles the R `.Call` shims with nvc. Two things differ from gfortran and ifx: nvfortran does not support `implicit none (type, external)`, so there `M_IMPLICIT_NONE` is the plain form and the external-procedure check comes from the other compilers' builds; and with `-stdpar=gpu` it cannot call, inside `do concurrent`, a procedure compiled in another file. nvfortran has no flags in the `debug` profile, so `--diagnostics` is its development build.
* `--max-performance` — the `release` profile: `-O3` plus the per-compiler optimisation flags in `fpm.toml`. Without it, every build compiles the Fortran at `-O0`, whatever the compiler. The R binding's C shims are always compiled at `-O2`: they check every element of an integer, logical or string array while converting it, and carry no arithmetic a level could change.
* `--diagnostics` — the `debug` profile: diagnostic/debugging flags (helpful when debugging). Can be combined with `--max-performance`.
* `--debug` — `--diagnostics`, and `test_runner.sh` runs the tests under gdb. The Fortran stays at `-O0`, so gdb doesn't hit optimized-out variables or misleading source stepping. Conflicts with `--max-performance` (`-O3` wins over `-O0`), so combining them asks for confirmation unless `--yes` is set.
* `--yes` — skip the confirmation prompt that `--debug --max-performance` would otherwise show.
* `--r-shlib` — build the R binding with R's own toolchain into `build/tensoromics.so` (route 2 above) instead of into the library.
* `--override-flags="<flags>"` — replace the profile's Fortran flags with your own, e.g. `--override-flags="-O2 -march=native -mtune=native -fopenmp -funroll-loops -ftree-vectorize -fPIC"`. When set, `--max-performance` and `--diagnostics` have no effect. Only the level is replaced: what every build needs (the `required` feature: `-fPIC`, `-Wl,--as-needed`, ifx's `-assume protect_parens -fp-model precise`, nvfortran's `-Mbackslash -Kieee -Mnoflushz`), the link libraries and the bindings stay.
* `--override-link-flags="<flags>"` — replace the link libraries from `fpm.toml` (the `libraries` feature) with your own. Independent of `--override-flags`; the two together replace both, while the `required` feature always stays. `-Lbuild/external/<compiler family>/lib`, where the build puts the LOESS archives, is always kept. fpm writes these flags *before* the objects on the link line, which is fine for a shared library but drops a static archive's members before anything references them — so the LOESS archives need wrapping: `--override-link-flags="-Wl,--whole-archive -lloess-netlib -lloess-netlib-drotg -Wl,--no-whole-archive -lxxhash -lzip"` reproduces the default.
* `--directive=<NAME>` — define a preprocessor directive, for the Fortran and the C sources; repeatable, e.g. `--directive=NO_INPUT_VALIDATION`. The directives the sources actually read are listed below.
* `--clean-build` — force `fpm` to rebuild `src/` and the LOESS archives from scratch. Rarely needed: a build does this by itself whenever something changed that `fpm` cannot see — a hand-written header such as `src/macros.h`, `fpm.toml`, the link flags, or the compiler's version (recorded in `build/.<compiler>.buildstate`), or R's include directory while the R binding is built into the library (recorded in `build/.<compiler>.r-include`).
* `--skip-code-generation` — every build first regenerates the C, Python and R bindings and the generated Fortran wrappers from `src/` (see [`helper/codegen`](./helper/codegen/README.md)), so a source change and its generated layers cannot drift apart. This option skips that. The generated sources are committed, so a build without Python or [`ford`](https://forddocs.readthedocs.io) installed works anyway -- it warns and compiles what is in the tree.

**Retired options** print what replaced them and the build goes on: `--directive=NO_R_BINDING` (the R binding is the `r-binding` feature now; builds without it), `--directive=NO_C_BINDING` (the `c-binding` feature; builds without it, a Fortran-only library), `--directive=NO_COLORS` (colours are decided at run time; set `NO_COLOR=1`), and `--keep-files`, `--keep-zip`, `--keep-txt`, `--keep-bin` (set `TOX_KEEP_SCRATCH=1`).

**Colours**: the scripts and the Fortran tests colour their output when standard output and standard error are a terminal and `NO_COLOR` is unset or empty; `NO_COLOR=1` turns them off.

### Preprocessor directives

What `--directive=<NAME>` can usefully define. A name the sources do not read is accepted and
does nothing, so these are the ones that have an effect:

| Directive | Effect |
|---|---|
| `NO_INPUT_VALIDATION` | Compile out the validation the generated entry points perform, for a caller who has already established that their inputs are good. `call set_ok(ierr)` stays outside the guard — it is what leaves `ierr` defined, not a check — and so do the C layer's null checks, which guard against a segfault rather than a bad value. |
| `TEST_KIND_MISMATCH_C_INT`<br>`TEST_KIND_MISMATCH_C_DOUBLE`<br>`TEST_KIND_MISMATCH_C_DOUBLE_COMPLEX`<br>`TEST_KIND_MISMATCH_C_CHAR`<br>`TEST_KIND_MISMATCH_C_BOOL`<br>`TEST_KIND_MISMATCH_C_SIZE_T`<br>`TEST_KIND_MISMATCH_C_INT64_T`<br>`TEST_KIND_MISMATCH_C_SIGNED_CHAR` | Break one C kind — the first four disagree with the Fortran kind they are assumed equal to, the last four go missing the way `iso_c_binding` reports an absent kind — so the matching compile-time guard in `f42_safeguard` fires. One directive, one guard, and there are eight of each. A build with one of these is **meant to fail**, with `Error: Division by zero`; `test_runner.sh` uses them to prove each guard still works. Not useful outside that test. |

> **Note:** Each `--<option>` maps to an uppercased, `TOX_`-prefixed variable with non-alphanumeric characters replaced by underscores — e.g. `--override-flags` becomes `TOX_OVERRIDE_FLAGS`. Passing `--<option>=<value>` sets that value (a bare flag sets `1`), so any option can equivalently be supplied as an environment variable. An explicit `--<option>` always overrides the corresponding variable.

### Python integration

The `python/tensor_omics/` package holds the `ctypes` wrapper functions that call Tensor Omics subroutines from Python. It is **generated** from the annotated Fortran source -- do not edit it. `python/test/` has example scripts that demonstrate usage and can serve as a starting point for your own analyses.

The package loads `build/libtensor_omics.so` itself, so once the shared library is built there is nothing to set up:

```python
import sys
sys.path.insert(0, "python")

from tensor_omics import euclidean_distance
```

Verify that the library loaded correctly:

```bash
python3 python/test/mod_test_tox_euclidean_distance.py
```

### R integration

The `r/tensor_omics/` package holds the R wrapper functions for calling Tensor Omics from R. Like the Python package it is **generated**, and it reaches Fortran through pure C `.Call` shims that `./build.sh` compiles into the shared library when R is installed, or into `build/tensoromics.so` with `--r-shlib` ([the two ways](#the-two-ways-to-build-the-r-binding)) -- there is nothing to compile from R. `r/test/` has example tests that illustrate how to use each function.

```r
source("r/load_tensor_omics.R")

euclidean_distance(c(1.0, 2.0, 3.0), c(4.0, 5.0, 6.0))
```

Verify that the library loaded correctly:

```bash
Rscript r/test/mod_test_tox_euclidean_distance.R
```

---

## API Documentation and Snippets

### Reading the Fortran API documentation

The `doc/` folder contains pre-generated HTML documentation produced by [FORD](https://github.com/Fortran-FOSS-Programmers/ford) from the annotated Fortran source files. Open it in any browser:

```bash
# Linux
xdg-open doc/index.html

# macOS
open doc/index.html
```

The documentation covers all public modules, subroutines, functions, and derived types in `src/`. Navigate through the sidebar to browse by module, or use the search bar to look up a specific subroutine by name.

To regenerate the documentation after making changes to the source code, install FORD (`pip install ford`) and run:

```bash
ford concise_project_info.md
```

### Loading snippets into VS Code

The `snippets/` folder contains VS Code snippet files for Fortran, Python, and R. Loading them gives you prefix-triggered autocomplete for all Tensor Omics subroutines — type a prefix and press `Tab` to insert the full call with argument placeholders.

Snippets are organized by prefix:

* `tox:*` — Tensor Omics analysis subroutines (start here if you are doing analysis)
* `f42:*` — general-purpose infrastructure subroutines (sorting, data structures, etc.)
* `toxdev:*` — development convenience snippets (parallel loop templates, argument declarations, etc.)

**To load snippets in VS Code:**

1. Open the Command Palette (`Ctrl+Shift+P` / `Cmd+Shift+P`).
2. Type `Snippets: Configure Snippets` and press Enter.
3. Select the target language (e.g. `fortran`, `python`, `r`) or choose `New Global Snippets file...` to make all snippets available in any file.
4. Copy the contents of the corresponding file from `snippets/` (e.g. `Fortran_tox_snippets.json` for Fortran analysis snippets) and paste it into the snippet file that opened.

Alternatively, copy the snippet files directly to your VS Code user snippets directory:

```bash
# Linux
cp snippets/Fortran_tox_snippets.json ~/.config/Code/User/snippets/
cp snippets/Python_tox_snippets.json ~/.config/Code/User/snippets/
cp snippets/R_tox_snippets.json       ~/.config/Code/User/snippets/

# macOS
cp snippets/Fortran_tox_snippets.json "$HOME/Library/Application Support/Code/User/snippets/"
cp snippets/Python_tox_snippets.json  "$HOME/Library/Application Support/Code/User/snippets/"
cp snippets/R_tox_snippets.json       "$HOME/Library/Application Support/Code/User/snippets/"
```

Restart VS Code after copying. Snippets are generated from the source code by the code generator (`python helper/generate_code.py --target snippets`) — see the [code generator README](helper/codegen/README.md) and `snippets/readme.md` for details on how they are maintained.

---

## Adding or changing a procedure

The public API is **generated**. You write an annotated `<name>_impl` procedure in a
`<module>_impl` module — for TOX, under `src/tox/` — and the entry point `<name>`, its
`<name>_expert` tier where one is warranted, and the C, Python and R bindings are generated
from it: documentation, input validation and error handling included. Every build regenerates
them (`./build.sh`, unless `--skip-code-generation`).

**[`codegen_guide.md`](./codegen_guide.md) is the guide for that**: what to write, case by case,
with an example for each. [`helper/codegen/README.md`](./helper/codegen/README.md) covers the
generator itself, and [`helper/codegen/design/`](./helper/codegen/design/) the rationale.

---

## Testing

The test suite provides a scalable system for organizing and executing Fortran unit tests.

### Architecture

1. **`run_tests.f90`** — main program handling command-line arguments and dispatching all test calls.
2. **`test_suite.f90`** — The core orchestration module. It defines abstract interfaces, registries, and runner subroutines to dynamically collect and execute tests across different suites.
3. **Test modules** — Test files that generally correspond to complete modules in `src/`. They may also be dedicated to specific standalone or newly added subroutines, particularly those from utils.
4. **`asserts.f90`** — assertion library for validating results.

* **Suite Registration:** Each test module must implement a public function named `get_all_<src_module_name>_tests` that matches the `get_all_interface` abstract interface defined in `test_suite.f90`. This function aggregates and returns an array of all `test_case` structures defined within that module.
* Test modules must be named `mod_test_<module_name>.[fF]90` to ensure they are compiled before `run_tests.f90`. Files are compiled in alphabetical order; name test files accordingly. See `test/readme.md` for details.

### Running tests

```bash
# Run the full test suite (Fortran + Python + R)
./run_all_tests.sh

# Run only Fortran tests
./test_runner.sh

# Run all tests from a specific Fortran suite
./test_runner.sh <suite_name>

# Run specific tests within a suite
./test_runner.sh <suite_name> <test1,test2,test3>
```

### Debugging tests

If tests fail or you need to inspect variables at runtime, run the Fortran test runner in debug mode:

```bash
./test_runner.sh --debug
```

This launches the test executable under `gdb`, so you can set breakpoints, inspect variables and call stacks, and step through execution.

You can also run specific suites or tests in debug mode:

```bash
./test_runner.sh --debug <suite_name>
./test_runner.sh --debug <suite_name> <test1,test2,test3>
```

If `gdb` is not installed on your system, install it first. For command reference, see the [gdb manual](https://sourceware.org/gdb/current/onlinedocs/gdb/).

### Test runner options

`test_runner.sh` accepts all of the [build options](#build-options) above, plus a few test-specific ones:

* `--skip-kinds-test` — skip the runs that *prove* `f42_safeguard`'s kind guards still fire, each of which forces a mismatch with a `TEST_KIND_MISMATCH_*` directive and expects the build to fail. Handy to save their eight short builds while iterating, and safe on an unchanged platform. It does not disable the guards themselves — those are compiled into `f42_safeguard` on every build, whatever options are passed.
* `--test-target=<target>` — select the test target from `fpm.toml` (currently only `run_tests`, which is the default).
* `TOX_KEEP_SCRATCH=1` (an environment variable, read by the tests themselves, so it works with a plain `fpm test` too; exactly `1`, any other value keeps nothing) — keep the scratch directories the tests write their files into, under `$TMPDIR`, and print their paths. Without it the tests remove them, and leave nothing in the working directory. (It replaces `--keep-files` and `--keep-<ext>`, which are retired.)

The tests run against the library in fpm's build directory, not the copy in `build/`. `run_all_tests.sh` then runs the Python and R suites against `build/`, the R suites through whichever R route `build.sh` built.

---

## Contribute

Tensor Omics is developed openly and contributions are welcome — whether reporting issues, improving documentation, or suggesting new analysis subroutines.

When writing Fortran code, consult the team's coding guidelines in `misc/Fortran_Coding_Guides.pdf`. 
API documentation is generated from annotated source comments — see [Reading the Fortran API documentation](#reading-the-fortran-api-documentation) for how to regenerate it.

