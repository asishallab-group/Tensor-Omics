"""The whole pipeline: generate, build a shared library, and call it from Python.

Everything else checks a layer. This checks that the layers agree -- that the Python the
generator writes calls the C wrapper the generator writes, and gets the answer the
Fortran actually computed. Nothing short of running it can show that.

Skipped without gfortran.
"""

import inspect
import os
import shutil
import subprocess
import sys

import pytest

from codegen.abi.c_abi import build_project
from codegen.config import Paths
from codegen.diagnostics import DiagnosticBag
from codegen.emit.errors_python import PythonErrorEmitter
from codegen.emit.python_contract import contract_module
from codegen.names import PYTHON_CONTRACT
from codegen.emit.fortran_c import FortranCEmitter
from codegen.emit.python_ctypes import PythonEmitter
from codegen.frontend.ford_frontend import FordFrontend
from codegen.ir.errors import ErrorCatalogue
from codegen.ir.roles import analyse_project
from codegen.ir.validate import validate_project

from conftest import REPO_ROOT

from pathlib import Path

GFORTRAN = shutil.which("gfortran")
FIXTURE_SRC = Path("helper/codegen/tests/fixtures/src")

pytestmark = pytest.mark.skipif(GFORTRAN is None, reason="gfortran is not installed")


def _generate(out: Path) -> None:
    bag = DiagnosticBag()
    parsed = FordFrontend(Paths(root=REPO_ROOT, src_dir=FIXTURE_SRC), bag).parse()
    analyse_project(parsed.project, bag)
    validate_project(parsed.project, bag)
    binding = build_project(parsed.project, bag)
    assert bag.errors == (), bag.render()

    for module in binding:
        (out / f"{module.name}.F90").write_text(FortranCEmitter().module(module))

    errors = DiagnosticBag()
    real = FordFrontend(Paths(root=REPO_ROOT, src_dir=Path("src/f42")), errors).parse()
    catalogue = ErrorCatalogue.from_module(
        real.project.module("tox_errors"),
        errors,
        real.project.constant_values(),
        arg_pos_factor=real.arg_pos_factor,
    )

    emitter = PythonEmitter(library="build/libfixtures.so")
    package = out / "tensor_omics"
    package.mkdir(exist_ok=True)
    (package / "library.py").write_text(emitter.library_module())
    (package / "__init__.py").write_text(emitter.package_init(list(binding), catalogue))
    for module in binding:
        (package / f"{module.stripped_name}.py").write_text(emitter.module(module))
    (package / "error_handling.py").write_text(PythonErrorEmitter(catalogue).module())
    (package / f"{PYTHON_CONTRACT}.py").write_text(contract_module())


def _build(out: Path) -> Path:
    for name in ("fx_basics.F90", "fx_edges.F90"):
        shutil.copy(REPO_ROOT / FIXTURE_SRC / name, out / name)

    # -DC_BINDING: what the c-binding feature defines; without it the C wrappers are empty
    flags = ["-cpp", "-I.", "-std=f2018", "-ffree-line-length-none", "-fPIC", "-DC_BINDING",
             f"-J{out}"]
    sources = [
        REPO_ROOT / "src/f42/f42_safeguard.F90",   # first: the others depend on it
        REPO_ROOT / "src/f42/tox_errors.F90",
        REPO_ROOT / "src/f42/tox_conversions.F90",
        out / "fx_basics.F90",
        out / "fx_edges.F90",
        out / "fx_basics_c.F90",
        out / "fx_edges_c.F90",
    ]
    objects = []
    for source in sources:
        obj = out / f"{Path(source).stem}.o"
        result = subprocess.run(
            [GFORTRAN, *flags, "-c", str(source), "-o", str(obj)],
            cwd=REPO_ROOT, capture_output=True, text=True,
        )
        assert result.returncode == 0, f"{source}:\n{result.stderr}"
        objects.append(str(obj))

    library = out / "build" / "libfixtures.so"
    library.parent.mkdir(exist_ok=True)
    result = subprocess.run(
        [GFORTRAN, "-shared", "-o", str(library), *objects],
        cwd=REPO_ROOT, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    return library


@pytest.fixture(scope="session")
def tox(tmp_path_factory):
    """The generated package, built and imported."""
    out = tmp_path_factory.mktemp("e2e")
    _generate(out)
    library = _build(out)

    os.environ["TENSOR_OMICS_LIBRARY"] = str(library)
    sys.path.insert(0, str(out))
    try:
        import tensor_omics
    finally:
        sys.path.remove(str(out))
    return tensor_omics


@pytest.fixture
def np():
    return pytest.importorskip("numpy")


class TestItRuns:
    def test_the_package_imports_and_exports_the_wrappers(self, tox):
        assert "fx_normalize" in tox.__all__
        assert "fx_sum_matrix" in tox.__all__

    def test_the_alloc_variant_takes_the_plain_name(self, tox):
        assert "fx_cluster" in tox.__all__

    def test_a_wrapper_using_auto_output_from_is_generated(self, tox):
        # fx_cluster (the expert twin) gets n_work via DM_OUTPUT_FROM(AUTO): it calls
        # fx_work_size itself, so the caller never supplies the work size
        assert "fx_cluster_expert" in tox.__all__


class TestTheErrorModuleAtTheTopLevel:
    """#221 C: what `error_handling` defines is importable from the package itself."""

    def test_the_codes_classes_factor_and_decoder_are_the_error_module_s(self, tox):
        errors = tox.error_handling
        for name in ("ERR_OK", "ERR_DIVISION_BY_ZERO", "ARG_POS_FACTOR", "ToxError",
                     "ToxInputError", "ToxArgumentError", "check_err_code"):
            assert getattr(tox, name) is getattr(errors, name)
            assert name in tox.__all__

    def test_a_failed_call_is_caught_by_the_top_level_class_and_code(self, tox):
        with pytest.raises(tox.ToxInputError) as raised:
            tox.fx_first_share([0.0, 0.0])
        assert raised.value.code == tox.ERR_DIVISION_BY_ZERO

    def test_a_binding_side_refusal_is_the_top_level_argument_error(self, tox):
        with pytest.raises(tox.ToxArgumentError):
            tox.fx_count_positive(["a"])


class TestAutoOutputFrom:
    def test_the_work_size_is_never_asked_for(self, tox):
        import inspect

        # n_work is computed by calling fx_work_size, not a parameter
        assert list(inspect.signature(tox.fx_cluster_expert).parameters) == ["values"]

    def test_it_computes_the_work_size_and_runs(self, tox, np):
        # fx_work_size returns 2*n_values; fx_cluster returns count(values > 0)
        assert tox.fx_cluster_expert(np.array([-1.0, 2, 3, -4, 5])) == 3

    def test_the_producer_is_callable_directly_too(self, tox):
        assert tox.fx_work_size(4) == 8

    def test_a_producer_in_another_module_is_asked_for_too(self, tox):
        import inspect

        # fx_cross_module lives in fx_basics, fx_work_size in fx_edges
        assert list(inspect.signature(tox.fx_cross_module).parameters) == ["values"]

    def test_a_cross_module_producer_runs(self, tox, np):
        # the work array is sized by fx_edges::fx_work_size, and the sum comes back
        assert tox.fx_cross_module(np.array([1.0, 2.0, 3.0])) == pytest.approx(6.0)

    def test_a_renamed_producer_input_is_asked_for_by_the_producer_name(self, tox):
        # the consumer calls it n_samples, the producer n_values; the keyword has to be
        # the producer's, or the call is a TypeError
        source = (Path(tox.__file__).parent / "fx_edges.py").read_text()
        body = source.split("def fx_renamed_input")[1]
        assert "fx_work_size(n_values=n_samples)" in body

    def test_a_renamed_producer_input_runs(self, tox, np):
        # fx_work_size returns 2*n, and fx_renamed_input fills the work array with it
        assert list(inspect.signature(tox.fx_renamed_input).parameters) == ["samples"]
        assert tox.fx_renamed_input(np.array([1.0, 2.0, 3.0])) is None

    def test_a_constant_producer_input_is_passed_outright(self, tox, np):
        # the consumer has no argument for `factor`, so the table gives it a value
        assert list(inspect.signature(tox.fx_constant_input).parameters) == ["samples"]
        source = (Path(tox.__file__).parent / "fx_edges.py").read_text()
        body = source.split("def fx_constant_input")[1]
        assert "fx_scaled_size(n_values=n_samples, factor=3)" in body
        assert tox.fx_constant_input(np.array([1.0, 2.0])) is None

    def test_the_cross_module_import_is_deferred(self, tox):
        # a module-level import would be circular the moment two modules size each
        # other's outputs, so it sits inside the function
        source = (Path(tox.__file__).parent / "fx_basics.py").read_text()
        body = source.split("def fx_cross_module")[1]
        assert "from .fx_edges import fx_work_size" in body


class TestResultsAreRight:
    def test_an_inout_array_is_modified_in_place_without_a_copy(self, tox, np):
        # the whole point of not converting an intent(inout) array
        vector = np.array([3.0, 4.0], dtype=np.float64)

        assert tox.fx_normalize(vector) is None
        assert np.allclose(vector, [0.6, 0.8])

    def test_the_extent_is_never_asked_for(self, tox, np):
        # n_dims comes from the array; asking for it would be asking twice
        import inspect

        assert list(inspect.signature(tox.fx_normalize).parameters) == ["vector"]

    def test_a_column_major_matrix_arrives_intact(self, tox, np):
        matrix = np.asfortranarray([[1.0, 2.0], [3.0, 4.0]])
        weights = np.array([10.0, 100.0])

        # 10*(1+3) + 100*(2+4)
        assert tox.fx_sum_matrix(matrix, weights) == pytest.approx(640.0)

    def test_a_c_ordered_matrix_is_converted_rather_than_rejected(self, tox, np):
        matrix = np.array([[1.0, 2.0], [3.0, 4.0]])  # C order

        assert tox.fx_sum_matrix(matrix, np.array([10.0, 100.0])) == pytest.approx(640.0)

    def test_an_output_extent_is_sourced_from_the_input_not_the_output(self, tox):
        # n_out is an extent of both the intent(out) `averaged` and the intent(in)
        # `group_sizes`, with the output declared first. It must be read off the input:
        # the output is allocated *from* n_out and does not exist yet.
        # Regression -- the emitter used to read `averaged.shape[0]`, an UnboundLocalError.
        source = (Path(tox.__file__).parent / "fx_basics.py").read_text()
        body = source.split("def fx_grouped_output")[1]
        assert "n_out = group_sizes.shape[0]" in body

    def test_a_shared_output_extent_wrapper_runs(self, tox, np):
        # averaged[i_out, i_col] = values[i_col] * group_sizes[i_out]
        averaged = tox.fx_grouped_output(
            np.array([1.0, 2.0]), np.array([3, 5], dtype=np.int32))
        assert averaged.shape == (2, 2)
        assert np.allclose(averaged, [[3.0, 6.0], [5.0, 10.0]])

    def test_a_returned_array_is_read_only(self, tox, np):
        # a result is a value; mutating it in place is a mistake worth catching where it
        # happens rather than wherever the stale array is read next
        averaged = tox.fx_grouped_output(
            np.array([1.0, 2.0]), np.array([3, 5], dtype=np.int32))

        assert not averaged.flags.writeable
        with pytest.raises(ValueError):
            averaged[0, 0] = 0.0

    def test_a_copy_of_a_returned_array_is_writeable(self, tox, np):
        # the escape hatch the docstring names, so freezing costs the caller one call
        averaged = tox.fx_grouped_output(
            np.array([1.0, 2.0]), np.array([3, 5], dtype=np.int32)).copy()

        averaged[0, 0] = 0.0
        assert averaged[0, 0] == 0.0

    def test_an_inout_array_is_left_writeable(self, tox, np):
        # it is the caller's own array, modified in place -- freezing it would break the
        # very thing an intent(inout) is for
        vector = np.array([3.0, 4.0], dtype=np.float64)

        tox.fx_normalize(vector)

        assert vector.flags.writeable
        vector[0] = 1.0

    def test_the_docstring_says_a_result_is_read_only(self, tox):
        assert ", read-only" in tox.fx_grouped_output.__doc__
        assert "`.copy()`" in tox.fx_grouped_output.__doc__

    def test_a_list_is_accepted_as_an_input_array(self, tox, np):
        assert tox.fx_count_positive([-1.0, 2.0, 3.0]) == 2

    def test_a_function_result_comes_back_as_the_return_value(self, tox, np):
        assert tox.fx_count_positive(np.array([-1.0, 2.0, 3.0])) == 2

    def test_a_function_with_its_own_ierr_returns_its_result_and_raises_its_error(self, tox):
        assert tox.fx_first_share([1.0, 3.0]) == 0.25
        with pytest.raises(tox.error_handling.ToxError) as raised:
            tox.fx_first_share([0.0, 0.0])
        assert raised.value.code == 210  # ERR_DIVISION_BY_ZERO

    def test_c_takes_a_function_s_result_before_its_own_ierr(self, tox):
        # #221 B1: the result was appended after it, `fx_first_share_c(values, n, ierr, share)`
        import ctypes

        library = ctypes.CDLL(os.environ["TENSOR_OMICS_LIBRARY"])
        values = (ctypes.c_double * 2)(1.0, 3.0)
        n_values, share, ierr = ctypes.c_int(2), ctypes.c_double(-1.0), ctypes.c_int(-1)
        library.fx_first_share_c(values, ctypes.byref(n_values), ctypes.byref(share),
                                 ctypes.byref(ierr))

        assert (share.value, ierr.value) == (0.25, 0)

    def test_a_masked_matrix_result_is_column_truncated(self, tox, np):
        # fx_masked_matrix mirrors candidates_n_points_n_neighbors: a fixed 2-row,
        # N-column output where only the first n_results columns are real. Python's
        # `[..., :n]` already truncates the right (last/outermost) axis regardless of
        # rank -- this is the "never actually run" gap the R bug's fix closes for R too.
        mask = np.array([True, False, True, True])

        results = tox.fx_masked_matrix(mask)

        assert results.shape == (2, 3)
        assert np.array_equal(results, [[1, 2, 3], [10, 20, 30]])

    def test_a_masked_matrix_result_with_one_real_column_stays_2d(self, tox, np):
        mask = np.array([False, True, False])

        results = tox.fx_masked_matrix(mask)

        assert results.shape == (2, 1)
        assert np.array_equal(results, [[1], [10]])


class TestModes:
    def test_a_mode_travels_as_a_string_and_selects_the_branch(self, tox, np):
        values = np.array([1.0, 2.0, 30.0])

        assert tox.fx_modes(values, "mean", "ward") == pytest.approx(11.0)
        assert tox.fx_modes(values, "median", "ward") == pytest.approx(2.0)

    def test_an_unknown_mode_is_rejected_by_the_wrapper(self, tox, np):
        with pytest.raises(tox.ToxError):
            tox.fx_modes(np.array([1.0]), "nonsense", "ward")


class TestAnArrayOfNoStrings:
    """#221 B3: an array of strings may hold none. The C wrapper refused it as
    ERR_EMPTY_INPUT before the procedure ran, so a data set with zero families could be
    written from Fortran but not from Python or R."""

    def test_an_input_reaches_the_procedure(self, tox):
        assert tox.fx_count_matching([], "alpha") == 0
        assert tox.fx_optional_strings(extras=[]) == 0

    def test_an_output_comes_back_empty(self, tox, np):
        assert tox.fx_labels(np.array([]))["labels"] == []

    def test_c_still_refuses_a_zero_width_with_strings_to_view(self, tox):
        # Python and R never send one -- they pad an empty string to one blank -- so only a C
        # caller can, and it gets ERR_EMPTY_INPUT (202); zero strings of zero width are fine
        import ctypes

        library = ctypes.CDLL(os.environ["TENSOR_OMICS_LIBRARY"])
        buffer = (ctypes.c_char * 1)()

        def call(width, count, tag=None, tag_width=0):
            n_given, ierr = ctypes.c_int(-1), ctypes.c_int(-1)
            library.fx_optional_strings_c(
                tag, ctypes.byref(ctypes.c_int(tag_width)),
                buffer, ctypes.byref(ctypes.c_int(width)), ctypes.byref(ctypes.c_int(count)),
                ctypes.byref(n_given), ctypes.byref(ierr),
            )
            return ierr.value, n_given.value

        assert call(0, 2) == (202, -1)
        assert call(-1, 0) == (0, 0)
        assert call(0, 0) == (0, 0)
        assert call(1, -1) == (202, -1)
        # a single string of zero width is refused as before
        assert call(0, 0, tag=buffer, tag_width=0) == (202, -1)


class TestCharacters:
    def test_a_scalar_string_comes_back_decoded(self, tox, np):
        result = tox.fx_labels(np.array([1.0, -2.0, 3.0]))

        assert result["label"] == "summary"
        assert isinstance(result["label"], str)

    def test_a_string_vector_comes_back_as_a_list_of_str(self, tox, np):
        result = tox.fx_labels(np.array([1.0, -2.0, 3.0]))

        assert result["labels"] == ["pos", "nonpos", "pos"]
        assert all(isinstance(label, str) for label in result["labels"])

    def test_a_short_string_in_a_long_buffer_is_not_read_past(self, tox, np):
        # 'pos' is three characters in an eight-character buffer. Fortran blank-pads what
        # it assigns into a character(len=8), and this layer strips the blanks on the way
        # out -- there is no null anywhere in the round trip to stop at.
        labels = tox.fx_labels(np.array([1.0]))["labels"]

        assert labels == ["pos"]

    def test_a_string_vector_goes_in(self, tox):
        names = ["alpha", "beta", "alpha", "gamma"]

        assert tox.fx_count_matching(names, "alpha") == 2
        assert tox.fx_count_matching(names, "beta") == 1
        assert tox.fx_count_matching(names, "zzz") == 0

    def test_an_assumed_length_scalar_carries_its_own_length(self, tox):
        # len=* : numpy sizes the S dtype from the string, and the wrapper reads it back
        assert tox.fx_count_matching(["ab", "abc", "ab"], "ab") == 2
        assert tox.fx_count_matching(["ab", "abc", "ab"], "abc") == 1

    def test_an_omitted_string_reaches_the_callee_as_absent(self, tox):
        # C passes null, the wrapper leaves the view disassociated, and F2018 15.5.2.12
        # makes a disassociated pointer actual an absent optional dummy
        assert tox.fx_optional_strings() == 0
        assert tox.fx_optional_strings(tag="x") == 1
        assert tox.fx_optional_strings(extras=["a", "b", "c"]) == 3
        assert tox.fx_optional_strings(tag="x", extras=["a", "b"]) == 3

    def test_an_omitted_string_is_absent_not_blank(self, tox):
        # a present-but-blank tag counts zero, so this distinguishes "absent" from
        # "a buffer of blanks", which is what the padding change could have confused
        assert tox.fx_optional_strings(tag="   ") == 0
        assert tox.fx_optional_strings(tag="") == 0

    def test_a_non_iterable_for_a_string_vector_names_the_argument(self, tox):
        with pytest.raises(TypeError, match="'names' must be a sequence of str, not int"):
            tox.fx_count_matching(42, "x")


class TestShapeChecking:
    def test_a_shared_extent_that_disagrees_is_caught(self, tox, np):
        # Fortran cannot make this check: it would be a wrong answer or a segfault
        matrix = np.asfortranarray([[1.0, 2.0], [3.0, 4.0]])

        with pytest.raises(ValueError, match="implies n_cols == 2"):
            tox.fx_sum_matrix(matrix, np.array([1.0, 2.0, 3.0]))

    def test_the_message_names_both_arguments(self, tox, np):
        matrix = np.asfortranarray([[1.0, 2.0], [3.0, 4.0]])

        with pytest.raises(ValueError, match="'weights'.*'matrix'"):
            tox.fx_sum_matrix(matrix, np.array([1.0, 2.0, 3.0]))

    def test_the_refusal_is_an_input_error_without_a_code(self, tox, np):
        # the binding's own refusal: a ToxArgumentError, which is a ToxInputError carrying no
        # tox code, and still the ValueError it used to be (#221)
        errors = tox.error_handling
        matrix = np.asfortranarray([[1.0, 2.0], [3.0, 4.0]])

        with pytest.raises(errors.ToxInputError) as caught:
            tox.fx_sum_matrix(matrix, np.array([1.0, 2.0, 3.0]))

        assert type(caught.value) is errors.ToxArgumentError
        assert (caught.value.code, caught.value.argument) == (None, "weights")
        assert isinstance(caught.value, ValueError) and isinstance(caught.value, TypeError)


class TestBadInputsAreNamed:
    def test_a_value_that_cannot_be_an_array_names_the_argument(self, tox):
        # numpy would raise "could not convert string to float", which does not say which
        # argument was wrong -- it cannot know -- or parse '1.5' as a number (#221)
        with pytest.raises(TypeError, match="'values' must be an array of numbers"):
            tox.fx_count_positive("hello")

    def test_the_refusal_says_what_was_passed(self, tox):
        with pytest.raises(TypeError, match="not 'hello' \\(str\\)"):
            tox.fx_count_positive("hello")
        with pytest.raises(TypeError, match="not an array of dtype <U3"):
            tox.fx_count_positive(["1.5", "2"])

    def test_a_wrong_type_in_a_second_argument_names_that_one(self, tox, np):
        matrix = np.asfortranarray([[1.0, 2.0], [3.0, 4.0]])

        with pytest.raises(TypeError, match="'weights'"):
            tox.fx_sum_matrix(matrix, "oops")

    def test_an_inout_argument_is_rejected_rather_than_converted(self, tox, np):
        # converting would copy, and the caller would never see the modification
        with pytest.raises(TypeError, match="'vector' is modified in place"):
            tox.fx_normalize([3.0, 4.0])

    def test_an_inout_argument_of_the_wrong_dtype_is_rejected(self, tox, np):
        with pytest.raises(TypeError, match="'vector' is modified in place"):
            tox.fx_normalize(np.array([3, 4], dtype=np.int32))


class TestErrors:
    def test_a_fortran_error_arrives_as_an_exception(self, tox, np):
        # ierr never reaches the caller
        with pytest.raises(tox.ToxError, match="Division by zero"):
            tox.fx_normalize(np.zeros(3))

    def test_the_message_is_the_fortran_documentation(self, tox, np):
        with pytest.raises(tox.ToxError) as excinfo:
            tox.fx_normalize(np.zeros(3))

        assert excinfo.value.name == "ERR_DIVISION_BY_ZERO"

    def test_a_successful_call_returns_no_error_code(self, tox, np):
        assert tox.fx_normalize(np.array([3.0, 4.0])) is None


class TestDeclarationForms:
    """Declarations Fortran reads one way and a binding could read another (issue #221)."""

    def test_an_entity_s_own_extent_overrides_the_dimension_attribute(self, tox, np):
        # `dimension(n) :: a, b(m)`: `b` has m elements; it was sized by n, so this valid
        # call was refused and a two-element `b` was read past its end
        assert list(inspect.signature(tox.fx_two_lengths).parameters) == ["a", "b"]
        assert tox.fx_two_lengths(np.ones(2), np.ones(3)) == pytest.approx(302.0)

    def test_an_extent_in_another_case_than_its_declaration_works(self, tox, np):
        # `N_Values` sizes `values(n_values)`; Python saw two names, one never defined
        assert list(inspect.signature(tox.fx_case_mix).parameters) == ["values"]
        assert np.allclose(tox.fx_case_mix(np.array([1.0, 2.5])), [2.0, 5.0])


class TestKindedDefaults:
    """A default written with its kind, as the guide asks (issue #221, G-R7)."""

    def test_a_kinded_logical_default_is_passed(self, tox):
        # DM_DEFAULT(.true._c_bool) could not be evaluated at all
        assert inspect.signature(tox.fx_kinded_default).parameters["negate"].default is True
        assert tox.fx_kinded_default(2.0) == pytest.approx(-2.0)
        assert tox.fx_kinded_default(2.0, negate=False) == pytest.approx(2.0)
