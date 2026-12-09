"""The R pipeline: generate, build, and drive it through R.

The R analogue of `test_end_to_end.py`. It generates the C and R from the fixtures and
compiles the Fortran fixtures *and* the C `.Call` shims into one `libfixtures.so` -- the
same bundling fpm does for libtensor_omics.so with the `r-binding` feature (route 1) -- then
runs a driver script that `dyn.load`s it, sources everything, and checks the answers and the
classed conditions. Route 2, the shims in an object of their own (`tensoromics.so`, which
`build.sh --r-shlib` builds with R's toolchain) against a library without them, is checked
in `TestRoute2`.

Skipped without gfortran, gcc and R. No Rcpp -- the shims are pure C.
"""

import re
import shutil
import subprocess
import textwrap
from pathlib import Path

import pytest

from codegen.abi.c_abi import build_project
from codegen.config import Paths
from codegen.diagnostics import DiagnosticBag
from codegen.emit.errors_r import RErrorEmitter
from codegen.emit.fortran_c import FortranCEmitter
from codegen.emit.r_wrapper import RWrapperEmitter
from codegen.emit.c_call import CCallEmitter, R_DLL_NAMES
from codegen.frontend.ford_frontend import FordFrontend
from codegen.ir.errors import ErrorCatalogue
from codegen.ir.roles import analyse_project
from codegen.ir.validate import validate_project

from conftest import REPO_ROOT

GFORTRAN = shutil.which("gfortran")
GCC = shutil.which("gcc") or shutil.which("cc")
RSCRIPT = shutil.which("Rscript")
RBIN = shutil.which("R")
FIXTURE_SRC = Path("helper/codegen/tests/fixtures/src")


pytestmark = pytest.mark.skipif(
    GFORTRAN is None or GCC is None or RSCRIPT is None or RBIN is None,
    reason="needs gfortran, gcc and R",
)


def _generate(out: Path) -> None:
    bag = DiagnosticBag()
    parsed = FordFrontend(Paths(root=REPO_ROOT, src_dir=FIXTURE_SRC), bag).parse()
    analyse_project(parsed.project, bag)
    validate_project(parsed.project, bag)
    binding = build_project(parsed.project, bag)
    assert bag.errors == (), bag.render()

    # the first name matches the library _build_lib produces and the second the route-2
    # object, because R derives the routine it calls from the file's basename -- which is
    # exactly what this suite has to exercise
    errors = DiagnosticBag()
    real = FordFrontend(Paths(root=REPO_ROOT, src_dir=Path("src/f42")), errors).parse()
    catalogue = ErrorCatalogue.from_module(
        real.project.module("tox_errors"), errors,
        real.project.constant_values(), arg_pos_factor=real.arg_pos_factor,
    )
    (out / "error_handling.R").write_text(RErrorEmitter(catalogue).module())

    fortran, r = FortranCEmitter(), RWrapperEmitter()
    c = CCallEmitter(dll_names=("libfixtures", ROUTE_2_NAME), catalogue=catalogue)
    modules = list(binding)
    (out / "tox_marshal.h").write_text(c.marshal_header_content())
    (out / "init.c").write_text(c.registration(modules))
    (out / "tox_validate.R").write_text(r.validators())
    for module in modules:
        (out / f"{module.name}.F90").write_text(fortran.module(module))
        (out / f"{module.stripped_name}.c").write_text(c.module(module))
        (out / f"{module.stripped_name}.R").write_text(r.module(module))


def _r_cppflags() -> list[str]:
    out = subprocess.run([RBIN, "CMD", "config", "--cppflags"],
                         capture_output=True, text=True, check=True).stdout
    return out.split()


#: What the features define: `c-binding` and `r-binding` (fpm.toml).
C_BINDING, R_BINDING = "-DC_BINDING", "-DR_BINDING"

#: The route-2 object's name, the production one: `R_init_tensoromics` is what it registers by.
ROUTE_2_NAME = R_DLL_NAMES[1]


def _compile_shims(out: Path, lib_dir: Path, macros: list[str], cflags=()) -> list[str]:
    """The generated C `.Call` shims -> distinctly-named objects (fx_basics.c would otherwise
    collide with the Fortran fx_basics.o). R symbols stay undefined, resolved at dyn.load."""
    objects = []
    flags = ["-fPIC", f"-I{out}", *_r_cppflags(), *macros, *cflags]
    for source in sorted(out.glob("*.c")):
        obj = lib_dir / f"{source.stem}_shim.o"
        result = subprocess.run([GCC, *flags, "-c", str(source), "-o", str(obj)],
                                cwd=REPO_ROOT, capture_output=True, text=True)
        assert result.returncode == 0, f"{source}:\n{result.stderr}"
        objects.append(str(obj))
    return objects


def _build_lib(out: Path, with_r: bool = True) -> Path:
    """Compile the Fortran fixtures and the generated C `.Call` shims into one
    `libfixtures.so` -- mirroring route 1, where fpm links the R shims into
    libtensor_omics.so (`-DC_BINDING -DR_BINDING`). With `with_r=False` the shims are compiled
    with `-DC_BINDING` alone, as without the `r-binding` feature: they are empty objects and
    the library has no R entry points (route 2's library)."""
    lib_dir = out / ("lib_r" if with_r else "lib_nor")
    lib_dir.mkdir(exist_ok=True)
    for name in ("fx_basics.F90", "fx_edges.F90"):
        shutil.copy(REPO_ROOT / FIXTURE_SRC / name, out / name)

    objects = []
    fflags = ["-cpp", "-I.", "-std=f2018", "-ffree-line-length-none", "-fPIC", C_BINDING,
              f"-J{lib_dir}"]
    for source in (
        # safeguard first -- everything that names a C kind depends on it now, which is the
        # whole point of the dependency: it is what puts it at the front of a build
        REPO_ROOT / "src/f42/f42_safeguard.F90",
        REPO_ROOT / "src/f42/tox_errors.F90",
        REPO_ROOT / "src/f42/tox_conversions.F90",
        out / "fx_basics.F90", out / "fx_edges.F90",
        out / "fx_basics_c.F90", out / "fx_edges_c.F90",
    ):
        obj = lib_dir / f"{Path(source).stem}.o"
        result = subprocess.run([GFORTRAN, *fflags, "-c", str(source), "-o", str(obj)],
                                cwd=REPO_ROOT, capture_output=True, text=True)
        assert result.returncode == 0, f"{source}:\n{result.stderr}"
        objects.append(str(obj))

    objects += _compile_shims(out, lib_dir, [C_BINDING] + ([R_BINDING] if with_r else []))

    library = lib_dir / "libfixtures.so"
    result = subprocess.run([GFORTRAN, "-shared", "-o", str(library), *objects],
                            cwd=REPO_ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return library


@pytest.fixture(scope="session")
def built(tmp_path_factory):
    out = tmp_path_factory.mktemp("e2e_r")
    _generate(out)
    library = _build_lib(out, with_r=True)
    shutil.copy(library, out / "libfixtures.so")   # a stable path for run_r to dyn.load
    return out


def run_r(built: Path, body: str) -> str:
    """Load the bundled library, source the generated R, run `body`, return its stdout."""
    script = textwrap.dedent(f"""
        dyn.load("libfixtures.so")
        source("error_handling.R"); source("tox_validate.R")
        source("fx_basics.R"); source("fx_edges.R")
        {body}
    """)
    result = subprocess.run(
        [RSCRIPT, "-e", script], cwd=built, capture_output=True, text=True,
    )
    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    return result.stdout


class TestResultsAreRight:
    def test_an_inout_array_comes_back_and_the_caller_is_untouched(self, built):
        # R is copy-on-modify: the modification is returned, the caller's vector stays
        out = run_r(built, """
            v <- c(3, 4)
            r <- fx_normalize(v)
            cat(all.equal(r, c(0.6, 0.8)), all(v == c(3, 4)))
        """)
        assert out.split() == ["TRUE", "TRUE"]

    def test_a_column_major_matrix_passes_without_a_copy(self, built):
        out = run_r(built, 'cat(fx_sum_matrix(matrix(c(1,2,3,4), 2), c(10, 100)))')
        assert float(out) == pytest.approx(730.0)

    def test_a_function_result_comes_back(self, built):
        out = run_r(built, 'cat(fx_count_positive(c(-1, 2, 3)))')
        assert int(out) == 2

    def test_an_array_of_no_strings_goes_in_and_comes_back(self, built):
        # #221 B3: the C wrapper refused it as ERR_EMPTY_INPUT before the procedure ran
        out = run_r(built, """
            cat(fx_count_matching(character(0), "a"), fx_optional_strings(extras = character(0)),
                length(fx_labels(numeric(0))$labels), class(fx_labels(numeric(0))$labels))
        """)
        assert out.split() == ["0", "0", "0", "character"]

    def test_a_function_with_its_own_ierr_returns_its_result_and_raises_its_error(self, built):
        # #221 B1: its C wrapper takes the result before `ierr`, which the shim passes on
        out = run_r(built, """
            cat(fx_first_share(c(1, 3)),
                tryCatch(fx_first_share(c(0, 0)), tox_error = function(e) e$code))
        """)
        assert out.split() == ["0.25", "210"]

    def test_an_inout_scalar_is_capped_and_returned(self, built):
        # the modified scalar comes back from its <name>_v local, not the SEXP argument
        out = run_r(built, 'cat(fx_cap_value(15L), fx_cap_value(3L))')
        assert [int(x) for x in out.split()] == [10, 3]

    def test_a_default_is_applied_when_the_argument_is_omitted(self, built):
        # fx_optionals has span/max_iter/use_quantile with DM_DEFAULT
        out = run_r(built, 'cat(is.null(fx_optionals(c(1, 2, 3))))')
        assert out.strip() == "TRUE"

    def test_a_matrix_result_is_column_truncated_not_row_truncated(self, built):
        # fx_masked_matrix mirrors candidates_n_points_n_neighbors: a fixed 2-row,
        # N-column output where only the first n_results columns are real.
        # utils::head() would (wrongly) take the first n_results *rows*; this must take
        # the first n_results *columns*, and must not return anything from the columns
        # past n_results (which the fixture leaves unfilled).
        out = run_r(built, """
            r <- fx_masked_matrix(c(TRUE, FALSE, TRUE, TRUE))
            cat(dim(r)[1], dim(r)[2], all(r == matrix(c(1, 10, 2, 20, 3, 30), nrow = 2)))
        """)
        assert out.split() == ["2", "3", "TRUE"]

    def test_a_matrix_result_with_one_real_column_stays_a_matrix(self, built):
        # the n=1 collapse case the original bug lost entirely: without drop = FALSE,
        # slicing down to a single remaining column silently collapses the result to a
        # bare vector, dropping the second row instead of the extra columns
        out = run_r(built, """
            r <- fx_masked_matrix(c(FALSE, TRUE, FALSE))
            cat(is.matrix(r), dim(r)[1], dim(r)[2], r[1, 1], r[2, 1])
        """)
        assert out.split() == ["TRUE", "2", "1", "1", "10"]


class TestModes:
    def test_a_mode_string_selects_the_branch(self, built):
        out = run_r(built, """
            cat(fx_modes(c(1,2,30), "mean", "ward"),
                fx_modes(c(1,2,30), "median", "ward"))
        """)
        assert [float(x) for x in out.split()] == [pytest.approx(11.0), pytest.approx(2.0)]

    def test_an_unknown_mode_is_a_classed_type_error(self, built):
        out = run_r(built, """
            cat(tryCatch(fx_modes(c(1,2,3), "nonsense", "ward"),
                         tox_type_error = function(e) "caught"))
        """)
        assert out.strip() == "caught"


class TestCharacters:
    def test_a_string_vector_comes_back(self, built):
        out = run_r(built, 'cat(fx_labels(c(1, -2, 3))$labels)')
        assert out.split() == ["pos", "nonpos", "pos"]

    def test_a_scalar_string_comes_back_unwrapped(self, built):
        out = run_r(built, 'cat(fx_labels(c(1, -2, 3))$label)')
        assert out.strip() == "summary"

    def test_the_padding_is_trimmed_rather_than_returned(self, built):
        # 'pos' arrives in an eight-wide blank-padded buffer and 'summary' in a sixteen-wide
        # one. `identical` does not trim, so this is the assertion `cat` cannot make.
        out = run_r(built, """
            r <- fx_labels(c(1, -2, 3))
            cat(identical(r$labels, c("pos", "nonpos", "pos")),
                identical(r$label, "summary"))
        """)
        assert out.split() == ["TRUE", "TRUE"]

    def test_a_string_vector_goes_in(self, built):
        out = run_r(built, 'cat(fx_count_matching(c("a", "b", "a"), "a"))')
        assert int(out) == 2

    def test_an_omitted_string_reaches_the_callee_as_absent(self, built):
        # C passes null, the wrapper leaves the view disassociated, and F2018 15.5.2.12
        # makes a disassociated pointer actual an absent optional dummy
        out = run_r(built, """
            cat(fx_optional_strings(),
                fx_optional_strings(tag = "x"),
                fx_optional_strings(extras = c("a", "b", "c")),
                fx_optional_strings(tag = "   "))
        """)
        assert out.split() == ["0", "1", "3", "0"]


class TestOptionals:
    def test_a_nullable_optional_may_be_given_or_omitted(self, built):
        out = run_r(built, """
            given <- fx_nullable(c(1,2,3), "ungrouped", c(1L,1L,2L))
            omitted <- fx_nullable(c(1,2,3), "ungrouped")
            cat(is.null(given), is.null(omitted))
        """)
        assert out.split() == ["TRUE", "TRUE"]


class TestAutoOutputFrom:
    def test_the_work_size_is_computed_by_calling_the_producer(self, built):
        # fx_cluster_expert calls fx_work_size itself; the caller passes only values
        out = run_r(built, 'cat(fx_cluster_expert(c(-1, 2, 3, -4, 5)))')
        assert int(out) == 3

    def test_the_producer_is_a_wrapper_in_its_own_right(self, built):
        out = run_r(built, 'cat(fx_work_size(4))')
        assert int(out) == 8


class TestClassedConditions:
    def test_a_shape_mismatch_is_a_tox_shape_error_naming_both(self, built):
        out = run_r(built, """
            cat(tryCatch(fx_sum_matrix(matrix(c(1,2,3,4), 2), c(1,2,3)),
                         tox_shape_error = function(e) conditionMessage(e)))
        """)
        assert "'weights'" in out and "'matrix'" in out

    def test_a_wrong_type_is_a_tox_type_error_naming_the_argument(self, built):
        out = run_r(built, """
            cat(tryCatch(fx_normalize("hello"),
                         tox_type_error = function(e) conditionMessage(e)))
        """)
        assert "'vector'" in out

    def test_a_binding_refusal_is_an_input_error_without_a_code(self, built):
        # the R wrapper's own refusals carry no tox code, like Python's (#221), and are input
        # errors all the same, so one handler catches them beside the Fortran's
        out = run_r(built, """
            for (call in list(quote(fx_sum_matrix(matrix(c(1,2,3,4), 2), c(1,2,3))),
                              quote(fx_normalize("hello")))) {
              e <- tryCatch(eval(call), tox_input_error = function(e) e)
              cat(class(e)[1], is.na(e$code), e$argument, "\\n")
            }
        """)
        assert out.split("\n")[:2] == ["tox_shape_error TRUE weights ", "tox_type_error TRUE vector "]

    def test_a_fortran_error_is_a_classed_condition(self, built):
        out = run_r(built, """
            cat(tryCatch(fx_normalize(numeric(3)),
                         tox_input_error = function(e) e$name))
        """)
        assert out.strip() == "ERR_DIVISION_BY_ZERO"

    def test_every_tox_error_is_catchable_as_the_parent(self, built):
        out = run_r(built, """
            cat(tryCatch(fx_normalize(numeric(3)), tox_error = function(e) "caught"))
        """)
        assert out.strip() == "caught"

    def test_an_na_in_an_integer_input_is_rejected(self, built):
        # fx_nullable's ortholog_set is integer; NA_integer_ is INT_MIN to Fortran
        out = run_r(built, """
            cat(tryCatch(fx_nullable(c(1,2,3), "ungrouped", c(1L, NA, 2L)),
                         tox_na_error = function(e) "caught"))
        """)
        assert out.strip() == "caught"


class TestNoRBinding:
    def test_without_r_binding_the_library_has_no_call_shims(self, tmp_path_factory):
        """Built without the `r-binding` feature, the library keeps the Fortran C ABI but has
        no R `.Call` entry points -- the shims compiled to empty objects."""
        out = tmp_path_factory.mktemp("e2e_r_nor")
        _generate(out)
        library = _build_lib(out, with_r=False)
        syms = subprocess.run(["nm", "-D", str(library)],
                              capture_output=True, text=True).stdout
        assert "fx_normalize_call" not in syms   # the R shim is gone
        assert "R_init_" not in syms             # and the R entry points with it
        assert "fx_normalize_c" in syms          # the Fortran C ABI stays

    def test_r_binding_without_c_binding_stops_with_the_error(self, tmp_path_factory):
        # the shims call the C binding's symbols: R_BINDING alone is a configuration error,
        # said by the compiler instead of a link or load failure later
        out = tmp_path_factory.mktemp("e2e_r_only")
        _generate(out)
        result = subprocess.run([GCC, "-fPIC", f"-I{out}", *_r_cppflags(), R_BINDING, "-c",
                                 str(out / "init.c"), "-o", str(out / "init.o")],
                                cwd=REPO_ROOT, capture_output=True, text=True)
        assert result.returncode != 0
        assert "the R binding needs the C binding: add the c-binding feature" in result.stderr


#: A user's ~/.R/Makevars with -Werror broke init.c and tox_data_archive.c once: R CMD SHLIB
#: (route 2) compiles the shims with whatever flags the user configured.
STRICT_C_FLAGS = ["-Wall", "-Wextra", "-Werror"]


class TestTheShimsCompileWithoutWarnings:
    def test_the_fixture_shims_compile_under_werror(self, tmp_path_factory):
        out = tmp_path_factory.mktemp("e2e_r_werror")
        _generate(out)
        lib_dir = out / "obj"
        lib_dir.mkdir()
        _compile_shims(out, lib_dir, [C_BINDING, R_BINDING], STRICT_C_FLAGS)

    def test_the_production_shims_compile_under_werror(self, tmp_path):
        # the committed shims of src/generated/bindings/r, compiled as both routes do
        shims = REPO_ROOT / "src/generated/bindings/r"
        flags = ["-fPIC", f"-I{shims}", *_r_cppflags(), C_BINDING, R_BINDING, *STRICT_C_FLAGS]
        for source in sorted(shims.glob("*.c")):
            result = subprocess.run([GCC, *flags, "-c", str(source),
                                     "-o", str(tmp_path / f"{source.stem}.o")],
                                    cwd=REPO_ROOT, capture_output=True, text=True)
            assert result.returncode == 0, f"{source}:\n{result.stderr}"


@pytest.fixture(scope="session")
def route_2(tmp_path_factory):
    """Route 2: a library without the R shims, and the shims compiled into an object of their
    own, `tensoromics.so`, linked against it -- what `build.sh --r-shlib` builds with R's
    toolchain."""
    out = tmp_path_factory.mktemp("e2e_r_route2")
    _generate(out)
    library = _build_lib(out, with_r=False)
    shutil.copy(library, out / "libfixtures.so")
    lib_dir = out / "obj_route2"
    lib_dir.mkdir()
    objects = _compile_shims(out, lib_dir, [C_BINDING, R_BINDING])
    r_object = out / f"{ROUTE_2_NAME}.so"
    result = subprocess.run([GCC, "-shared", "-o", str(r_object), *objects, f"-L{out}",
                             "-lfixtures", "-Wl,--disable-new-dtags", "-Wl,-rpath,$ORIGIN"],
                            cwd=REPO_ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return out


def run_r_route_2(route_2: Path, body: str) -> str:
    script = textwrap.dedent(f"""
        dyn.load("{ROUTE_2_NAME}.so")
        source("error_handling.R"); source("tox_validate.R")
        source("fx_basics.R"); source("fx_edges.R")
        {body}
    """)
    result = subprocess.run([RSCRIPT, "-e", script], cwd=route_2, capture_output=True, text=True)
    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    return result.stdout


class TestRoute2:
    def test_the_library_has_no_shims_and_the_object_has_them(self, route_2):
        library = subprocess.run(["nm", "-D", str(route_2 / "libfixtures.so")],
                                 capture_output=True, text=True).stdout
        r_object = subprocess.run(["nm", "-D", str(route_2 / f"{ROUTE_2_NAME}.so")],
                                  capture_output=True, text=True).stdout
        assert "fx_normalize_call" not in library
        assert "fx_normalize_call" in r_object
        assert f"R_init_{ROUTE_2_NAME}" in r_object

    def test_dyn_load_registers_the_routines(self, route_2):
        out = run_r_route_2(route_2, f"""
            d <- getLoadedDLLs()[["{ROUTE_2_NAME}"]]
            cat(length(getDLLRegisteredRoutines(d)$.Call) > 0, d[["dynamicLookup"]])
        """)
        assert out.split() == ["TRUE", "FALSE"]

    def test_the_wrappers_call_through_it(self, route_2):
        out = run_r_route_2(route_2, """
            cat(fx_count_positive(c(-1, 2, 3)),
                tryCatch(fx_normalize(numeric(3)), tox_input_error = function(e) e$name))
        """)
        assert out.split() == ["2", "ERR_DIVISION_BY_ZERO"]

    def test_a_wrong_arity_is_refused(self, route_2):
        # registration is what gives .Call its arity check
        out = run_r_route_2(route_2, """
            cat(tryCatch(.Call("fx_count_positive_call"), error = function(e) conditionMessage(e)))
        """)
        assert "Incorrect number of arguments" in out


class TestTheRoutinesAreActuallyRegistered:
    """R enters a library through `R_init_<basename of the .so>` -- the `lib` prefix
    included, and with no substitution for characters that are not C identifiers. The name
    used to be `R_init_tensoromics` against a `libtensor-omics.so`, so it was never called:
    `R_registerRoutines` and `R_useDynamicSymbols(FALSE)` had never once run, and nothing
    said so because `.Call` by string falls back to dynamic lookup. Reported by
    @schroederaaron."""

    def test_dyn_load_runs_the_init_routine(self, built):
        out = run_r(built, """
            d <- getLoadedDLLs()[["libfixtures"]]
            cat(length(getDLLRegisteredRoutines(d)$.Call) > 0, d[["dynamicLookup"]])
        """)
        # registered, and dynamic lookup switched off -- neither is true if init never ran
        assert out.split() == ["TRUE", "FALSE"]

    def test_calling_by_name_still_works_once_lookup_is_off(self, built):
        # R_useDynamicSymbols(FALSE) blocks *unregistered* names only, and every shim is
        # registered -- so the wrappers' .Call("<name>_call", ...) keeps resolving
        out = run_r(built, 'cat(fx_count_positive(c(-1, 2, 3)))')
        assert int(out) == 2

    def test_a_wrong_arity_is_refused(self, built):
        out = run_r(built, """
            cat(tryCatch(.Call("fx_count_positive_call"), error = function(e) conditionMessage(e)))
        """)
        assert "Incorrect number of arguments" in out

    def test_the_production_names_match_the_objects_that_are_built(self):
        """The guard for the bug itself. fpm names the library `lib` + its project name, and
        build.sh --r-shlib names the route-2 object `tensoromics.so`; R will look for
        `R_init_` + each basename, and if a name ever drifts apart the registration silently
        stops happening."""
        fpm = (REPO_ROOT / "fpm.toml").read_text()
        name = re.search(r'^name\s*=\s*"([^"]+)"', fpm, re.M).group(1)
        build_sh = (REPO_ROOT / "build.sh").read_text() + (REPO_ROOT / "build_utils.sh").read_text()

        assert R_DLL_NAMES == (f"lib{name}", ROUTE_2_NAME)
        assert f"{ROUTE_2_NAME}.so" in build_sh
        # and each has to be spellable as a C identifier, or no symbol can carry it
        for dll_name in R_DLL_NAMES:
            assert re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", dll_name)


class TestPythonCanLoadTheBundledLibrary:
    def test_ctypes_loads_the_r_bundled_library(self, built):
        """The one library carries the R shims (undefined R symbols), but must still load
        into a non-R host under the *default* eager binding: every R symbol is marked weak,
        so it resolves to null (Python never calls the R code). This guards the fix that lets
        Python's ctypes load libtensor_omics.so once it also contains the R binding -- and,
        because the load is eager, that the weak set is complete (a strong R symbol would
        make this fail)."""
        import ctypes
        lib = ctypes.CDLL(str(built / "libfixtures.so"))   # default mode == eager
        assert hasattr(lib, "fx_normalize_c")   # a Fortran C-ABI symbol is callable


class TestDeclarationForms:
    """Declarations Fortran reads one way and a binding could read another (issue #221)."""

    def test_an_entity_s_own_extent_overrides_the_dimension_attribute(self, built):
        # `dimension(n) :: a, b(m)`: `b` has m elements, and R asked the caller for `m`
        out = run_r(built, """
            cat(paste(names(formals(fx_two_lengths)), collapse = ","),
                fx_two_lengths(c(1, 1), c(1, 1, 1)))
        """)
        assert out.split() == ["a,b", "302"]

    def test_an_extent_in_another_case_than_its_declaration_works(self, built):
        # `N_Values` sizes `values(n_values)`; the shim named two variables and declared one
        out = run_r(built, """
            cat(paste(names(formals(fx_case_mix)), collapse = ","), fx_case_mix(c(1, 2.5)))
        """)
        assert out.split() == ["values", "2", "5"]


class TestKindedDefaults:
    """A default written with its kind, as the guide asks (issue #221, G-R7)."""

    def test_a_kinded_logical_default_is_passed(self, built):
        out = run_r(built, 'cat(fx_kinded_default(2), fx_kinded_default(2, negate = FALSE))')
        assert out.split() == ["-2", "2"]
