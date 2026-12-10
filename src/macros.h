#include <authors.h>

! The null checks below are a debugging aid, not a guarantee. A C caller passing NULL for a
! required argument breaks the Fortran standard ("A nonoptional dummy argument shall be present",
! F2018 15.5.2.12), so a compiler may assume the test is always false: gfortran types a
! nonoptional scalar dummy as a reference and drops these tests at any optimisation level (early
! jump threading; seen at -O1 and -O2), so a gfortran --max-performance library keeps none of the
! scalar checks; the default -O0 build and --diagnostics keep them. An extent or string length
! that sizes another dummy can be read on entry, before any of these run, even in an unoptimised
! build. design/c-layer.md records why the ABI stays as it is.

! `ierr` is the only channel available to report an error back to the caller, so if its own
! pointer is null there is no way to signal failure at all -- just return silently instead of
! risking a null dereference by calling set_err(ierr, ...).
#define M_CHECK_IERR_NON_NULL if (.not. c_associated(c_loc(ierr))) return

#define M_CHECK_NON_NULL(ARG) if (.not. c_associated(c_loc(ARG))) then; call set_err(ierr, ERR_POINTER_NULL); return; endif

! `c_loc` may not be given a zero-size target, so an array cannot be null-checked until
! the extents that size it are known -- which is what the TODO above is about. The
! generator emits the checks in an order that makes this safe (ierr, then every scalar,
! then the arrays), and guards each array with the element count it has just made
! readable. `N` is that count, an expression over already-checked scalars.
!
! An empty array is therefore left alone: a caller passing null for a legitimately
! zero-size array gets through, and the callee's own validate_dimension_size decides
! whether empty is an error for that routine -- which is where that policy already lives.
! Characters are viewed rather than copied; see M_CHECK_CHARACTER_VIEW.
#define M_CHECK_ARRAY_NON_NULL(ARG, N) if ((N) > 0) then; M_CHECK_NON_NULL(ARG); end if

! A character buffer is not waved through as the array check above waves every other kind.
! Every other kind is copied or allocated into a local; a string is a *view*, and the
! `c_f_pointer(c_loc(ARG), ...)` that builds it has to run before the callee is called.
! `c_loc` may not be given a zero-size target, and an unassociated pointer may not be passed
! to a non-pointer dummy -- gfortran calls that one out ("Pointer actual argument is not
! associated") and ifx segfaults.
!
! A single string of zero width has no address to view, so the wrapper reaches the verdict
! validate_dimension_size would for a zero extent, and returns it. `N` is the width. (Python
! and R never send one: they pad an empty string to one blank.)
#define M_CHECK_CHARACTER_VIEW(ARG, N) if ((N) <= 0) then; call set_err(ierr, ERR_EMPTY_INPUT); return; endif

! An array of strings may hold none -- a data set with zero families -- and is then viewed at
! the C wrapper module's `character(1), target` anchor with shape [0], so the callee decides
! about it as about any empty array. What has no address to view is a zero `WIDTH` with
! strings in it, and a negative `COUNT` is no count at all; both are refused.
#define M_CHECK_CHARACTER_ARRAY_VIEW(ARG, WIDTH, COUNT) if ((COUNT) < 0 .or. ((COUNT) > 0 .and. (WIDTH) <= 0)) then; call set_err(ierr, ERR_EMPTY_INPUT); return; endif

! A plain `implicit none` constrains only *variables*. A call to a procedure that does not
! exist -- a typo, or a helper that was renamed -- is still accepted as an implicit
! external and fails at link time, with a message naming a symbol rather than a line. The
! `(type, external)` form (F2018) makes it a compile error at the call site instead.
!
! Use this instead of a bare `implicit none` in every module.
!
! nvfortran (checked on 25.7) accepts no specifier list at all -- not `(type, external)`, not
! either half -- so there it falls back to the plain form. Types are still checked everywhere;
! the external-procedure check then comes from the gfortran and ifx builds, which CI runs.
#ifdef __NVCOMPILER
#define M_IMPLICIT_NONE implicit none
#else
#define M_IMPLICIT_NONE implicit none (type, external)
#endif

#define M_DEFAULT_VAL(OPT_ARG, LOC_VAR, DEFAULT_VAL) if (present(OPT_ARG)) then; LOC_VAR = OPT_ARG; else; LOC_VAR = DEFAULT_VAL; endif

! not using is_err here, as our error code encoding might lead to unexpected behavior. The ISO standard defines success value as zero.
#define M_ALLOCATE(SINGLE_VAR_DECL) allocate(SINGLE_VAR_DECL, stat=ierr); if (ierr /= 0) then; call set_err(ierr, ERR_ALLOC_FAIL); return; endif

#define M_NAN ieee_value(1.0_real64, ieee_quiet_nan)
#define M_NEG_INF ieee_value(1.0_real64, ieee_negative_inf)
#define M_POS_INF ieee_value(1.0_real64, ieee_positive_inf)

#define M_GENE_TO_FAM_SENTINEL 0_int32
#define M_GENE_TO_FAM_DOC(GENES_TARGET_ARG) Index mapping -> each index `i` holds the family index for the corresponding gene in `GENES_TARGET_ARG`, using `M_GENE_TO_FAM_SENTINEL` for unassigned genes

! Extents of a k-d tree traversal stack, `tmp_stack(M_KD_STACK_ENTRY_SIZE, M_KD_TRAVERSAL_STACK_DEPTH)`:
! each entry holds a subtree's index range and depth. Shared by f42_kd_tree_impl and every
! implementation that hands a traversal stack to it, so the two cannot disagree on its shape.
! The depth of 64 is an assumption, not checked at run time. It is safe because the tree is
! split at the median: each subtree holds at most half its parent's points, so a tree over
! any int32 point count has at most 32 levels and the stack never holds more than 32 entries.
#define M_KD_STACK_ENTRY_SIZE 3
#define M_KD_TRAVERSAL_STACK_DEPTH 64

! Bit masks (f42_bit_masks_impl): flag `i` of a mask is bit `mod(i - 1, 32)` of int32 word
! `(i - 1)/32 + 1`. Macros rather than procedures, because they also size the masks of other
! modules in their DM_ markers, and because a hot loop can test or set a single flag with them
! inline -- nothing is inlined across modules, so a procedure call per flag costs more than the
! flag. M_BIT_MASK_N_WORDS avoids `(n + 31)/32`, which overflows for n near huge(0_int32).
! M_BIT_MASK_TEST indexes its first argument, so that must be an array name, not a section such as
! `bitmasks(:, j)`; pass a column to a procedure, or test it with bitmask_test_impl.
#define M_BIT_MASK_WORD_BITS 32_int32
#define M_BIT_MASK_N_WORDS(N_BITS) ((N_BITS)/32_int32 + min(1_int32, mod((N_BITS), 32_int32)))
#define M_BIT_MASK_WORD(I_BIT) (((I_BIT) - 1_int32)/32_int32 + 1_int32)
#define M_BIT_MASK_BIT(I_BIT) mod((I_BIT) - 1_int32, 32_int32)
#define M_BIT_MASK_TEST(BIT_MASK, I_BIT) btest(BIT_MASK(M_BIT_MASK_WORD(I_BIT)), M_BIT_MASK_BIT(I_BIT))

! not using is_err here, as our error code encoding might lead to unexpected behavior. The ISO standard defines success value as zero.
! `unit` is -1 until an OPEN connects it (a NEWUNIT= value is never -1), so a failed OPEN closes
! nothing: the variable is left undefined then, and closing it closed whatever unit it happened to
! name, stderr included. After closing, `unit` is -1 again, so a caller closing it as well is a no-op.
#define M_CHECK_IO_ERR(ERR_CODE) if (ierr /= 0) then; call set_err(ierr, ERR_CODE); if (unit /= -1) close(unit); unit = -1; return; end if

! An error code packs the position of the argument that caused it in as
! `M_ERR_ARG_POS_FACTOR*arg_pos + error`, so no `ERR_*` value may reach the factor.
! Defined here rather than written into tox_errors, because the code generator reads it
! from this file to decode `ierr` for the Python and R error modules -- a literal in the
! Fortran would mean the generator had to hardcode the same number and could drift from it.
#define M_ERR_ARG_POS_FACTOR 10000

! Build switches the generator's output honours, defined by the *build* rather than here:
!   C_BINDING           compile the bind(C) wrappers (Python, C); the c-binding feature of
!                       fpm.toml, in its `default` profile
!   R_BINDING           compile the R .Call shims into the library; the r-binding feature, in the
!                       *-with-r profiles. It needs C_BINDING (the shims call the bind(C)
!                       wrappers) and R's include directory: --c-flag "$(R CMD config --cppflags)"
!   NO_INPUT_VALIDATION omit the generated wrappers' input checks
! The first two are features rather than flags because fpm hands a feature's macros to the
! Fortran and the C sources alike, and keys the build directories by them. The last is for a
! caller who has already established that the inputs are good -- an inner
! loop over data it produced itself. It gives up every diagnostic the framework offers, so it
! is a whole-build decision rather than a per-call one. `call set_ok(ierr)` survives it: that
! is not a check, it is what leaves `ierr` defined, and an implementation's own runtime errors are
! still reported. Pass it with `./build.sh --directive=NO_INPUT_VALIDATION`.

! Marks a procedure for export to C, Python and R. Written in the procedure's Ford
! pre-comment: `!> M_EXPORT_C`. Expands to a Ford `category` meta tag, so Ford still parses
! it, and the code generator reads the category value from this macro rather than
! hardcoding the string -- change it here and both the sources and the generator follow.
#define M_EXPORT_C category: C-binding

! =============================================================================
! Documentation macros (DM_)
!
! These are written inside Ford comments (`!!` / `!|`) and expand to prose, so
! the rendered documentation reads naturally while the code generator can still
! recognise the statement. They carry the information the generator cannot infer
! from a signature alone: defaults for optionals, conditional requirements, and
! where an argument's value is meant to come from.
!
! The generator derives its patterns by expanding these very definitions, so
! rewording one here cannot desynchronise it from the generator. Only the macro
! name and its parameter order are load-bearing.
!
! Prefixes: M_ code macros (this file), CM_ file-local code macros, DM_ doc macros.
! codegen_guide.md (repository root) is the author's guide; helper/codegen/README.md is the
! generator's own reference.
! =============================================================================

! `DEFAULT_VAL` is the value an optional argument takes when it is omitted. It must
! be a constant expression, as the generator evaluates it at generation time to pass
! it on from the binding languages.
#define DM_DEFAULT(DEFAULT_VAL) The default value is `DEFAULT_VAL`.

! For an optional argument that has no default but is required in one specific mode:
! `MODE_ARG` names the mode argument, `MODE_PARAM` the mode parameter in `MODULE`.
#define DM_REQUIRED_IF_MODE(MODE_ARG, MODULE, MODE_PARAM) This optional argument needs to be passed if used mode (`MODE_ARG`) is [[MODULE(module):MODE_PARAM(variable)]].

! For a result array that is filled only partially: `ARGUMENT` names the scalar
! integer argument holding how many leading elements actually carry results.
#define DM_RESULT_SIZE_IS(ARGUMENT) The first `ARGUMENT` elements will hold the results.

! The value of this argument comes from another procedure, typically a work array
! size that cannot be foreseen. `MODE` is AUTO when the binding languages should
! call `PROCEDURE` themselves, or JUST_INFO when the caller has to do it.
#define DM_OUTPUT_FROM(ARGUMENT, PROCEDURE, MODULE, MODE) DM_OUTPUT_FROM_##MODE to compute this argument from the `ARGUMENT` output produced by [[MODULE(module):PROCEDURE]].
#define DM_OUTPUT_FROM_AUTO It is *VERY IMPORTANT*
#define DM_OUTPUT_FROM_JUST_INFO It is recommended

! A prologue is the sugar `foo` adds over `foo_expert`: it runs after the work arrays are
! prepared and before the implementation, and may handle the call itself -- writing the
! outputs and reporting `handled`, so the implementation is skipped. It derives what the
! expert tier lets a caller pass in, exactly as the `<base>_perm` convention seeds and
! heapsorts a permutation.
! There is no scope. Work that every wrapper needs is work every *caller of the
! implementation* needs, and both wrappers call it -- so it belongs at the top of the
! implementation, where it needs no directive at all. An implementation with no work arrays
! generates only `foo`, so a prologue on one would never run, and that is an error.
! The prologue's dummies are supplied by name from the implementation's arguments -- the work
! arrays included -- plus `handled` and `ierr`; a name that matches none of these becomes an
! argument of `foo` itself, which is how a prologue asks for what it derives from. A name
! that is merely *close* to one of them is an error, so rename the prologue's dummy to
! whatever the implementation calls the same thing. It must declare
! `logical, intent(out) :: handled` and set it on every path.
! It runs below the allocations, so it may not produce anything they, the permutation sorts
! or the recommend calls above it read.
#define DM_PROLOGUE(PROCEDURE, MODULE) The allocating wrapper runs [[MODULE(module):PROCEDURE]] first, which may handle the call and skip this one.

! `DM_MIN` / `DM_MAX` document the inclusive valid range of a numeric argument; the
! generator turns them into a `validate_in_range_*` call in the generated wrapper. `EXPR`
! is Fortran source and may refer to other arguments or module constants; wrap it in
! `above(...)` / `below(...)` for an exclusive bound.
#define DM_MIN(EXPR) The minimum valid value is `EXPR`.
#define DM_MAX(EXPR) The maximum valid value is `EXPR`.

! A value accepted regardless of the range -- e.g. an "unassigned" marker that is not a
! real datum. Passed through to the validator's `sentinel=` argument.
#define DM_SENTINEL(EXPR) The value `EXPR` is additionally accepted.

! An integer that must equal what other arguments fix: `n_replicates` is the number of rows
! of `expr`, and `reps_per_tissue` must add up to it. The generated wrapper compares the two
! after the scalar checks, reporting `ERR_SIZE_MISMATCH` at the argument; an extent keeps its
! dimension check beside it. `EXPR` is Fortran source, as for `DM_MIN`. Only on a required
! `intent(in)` scalar integer.
#define DM_EQUALS(EXPR) Must equal `EXPR`.

! Finiteness is the framework's default contract: the generated validation rejects NaN and
! infinity for every real argument. These opt one argument out of that rejection, each
! failure mode separately, so an argument that legitimately carries NaN (say a masked-out
! mean) says so where the tolerance actually lives.
#define DM_ALLOW_NAN NaN is permitted for this value.
#define DM_ALLOW_INFINITE Infinite values are permitted for this value.
