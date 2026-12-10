# Designing the C wrapper layer

Why the generated Fortran `bind(C)` wrappers look the way they do, and what was rejected.

Companion documents: [`language-layers.md`](language-layers.md) for Python and R,
[`../README.md`](../README.md) for the generator itself.

---

## The rule the wrappers follow

**A wrapper presents a plain C ABI — pointers and nothing clever — validates what it can
without dereferencing anything it should not, converts only what C cannot express, and
reports through `ierr`.**

Everything below follows from that.

---

## The shape of a wrapper

```fortran
subroutine fx_serialized_c(data, data_shape, n_data_shape_elements, ierr) &
        bind(C, name="fx_serialized_c")
    use fx_edges, only: fx_serialized

    integer(c_int), intent(in), target :: n_data_shape_elements
    real(c_double), dimension(*), intent(in), target :: data
    integer(c_int), dimension(n_data_shape_elements), intent(in), target :: data_shape
    integer(c_int), intent(out), target :: ierr

    M_CHECK_IERR_NON_NULL
    call set_ok(ierr)
    M_CHECK_NON_NULL(n_data_shape_elements)
    M_CHECK_ARRAY_NON_NULL(data_shape, n_data_shape_elements)
    M_CHECK_ARRAY_NON_NULL(data, product(data_shape))

    call fx_serialized(data = data(1:product(data_shape)), ...)
end subroutine
```

In order: check `ierr` itself, set it ok, null-check in an order `c_loc` tolerates,
convert, call, convert back.

---

## Decision: the wrappers live in their own `<module>_c` modules

Not in the source files they wrap. From issue #131:

1. `f42_safeguard` is needed only by C-facing code, so only these modules use it
2. the whole C binding is one switch — the wrappers are wrapped in `#ifdef C_BINDING` (the
   `c-binding` feature, in every profile of `fpm.toml`), and with them goes the
   `f42_safeguard` dependency
3. the source files are not bloated with wrapper definitions
4. the generator never touches hand-written source

---

## Decision: the R C shims compile into the library or into an object of their own (two routes)

The R binding is pure C (`.Call`) shims — generated into `src/generated/bindings/r/*.c` — that
marshal R objects and call the `bind(C)` wrappers. Two builds put them into a shared object R
loads (#201; the README's Installation section gives both, with their reasons):

- **Route 1, the `r-binding` feature** (`fpm.toml`'s `*-with-r` profiles, what `./build.sh` does
  when R is installed): fpm compiles them **into the one `libtensor_omics.so`** with its own C
  compiler (gcc; icx under ifx; nvc under nvfortran), R's headers given by `--c-flag "$(R CMD
  config --cppflags)"`. One artifact, one fpm command; after switching to another R, rebuild.
- **Route 2, R's toolchain** (`./build.sh --r-shlib`): the library is built without them, and
  `R CMD SHLIB` compiles them into `build/tensoromics.so`, linked against the library (`RPATH
  $ORIGIN`, so it loads the library beside it). R's own compiler and flags, so it follows an R
  upgrade, and it is the way towards an R package later.

`r/load_tensor_omics.R` chooses by content, never by file times (WSL's wall clock steps back
~3 s every ~30 s): the library when it registered `.Call` routines (route 1, a `tensoromics.so`
beside it ignored), else `tensoromics.so` when it registered them (route 2), else it stops and
says which object lacks the binding.

**The objects' names are load-bearing, and the underscore is deliberate.** R enters a shared
object through `R_init_<basename of the file>` — the `lib` prefix included, and with no
substitution for characters that are not C identifiers. So `libtensor_omics.so` is entered
through `R_init_libtensor_omics`, and a `libtensor-omics.so` could not be entered at all:
`R_init_libtensor-omics` is not a C identifier, and the one way to emit it — a quoted
`__asm__` label — assembles only under GNU as. clang and icx accept the same source and put
the quote characters *into the symbol name*, and fpm compiles these shims with icx whenever
the Fortran compiler is ifx, so half the CI matrix would have gone on silently not
registering. `init.c` defines one `static register_routines` and an `R_init_` routine for each
route's object, `R_init_libtensor_omics` and `R_init_tensoromics` (`c_call.R_DLL_NAMES`). Keep
the first equal to `lib` + fpm's project name and the second to the object `build.sh` names;
`test_end_to_end_r` fails if they drift, and builds and loads both routes.

Registration is what `R_useDynamicSymbols(dll, FALSE)` and `.Call` arity checking depend on.
It is not what makes the wrappers work — `.Call("<name>_call", ...)` (no `PACKAGE =`) resolves
against the registration table of whichever object is loaded, and would fall back to dynamic
lookup without it. That fallback is exactly why a wrong name went unnoticed for so long:
nothing failed, the library simply never registered anything. The loader now refuses an
object without registered routines.

The shims are guarded by `#if defined(R_BINDING)`, and inside it `#if !defined(C_BINDING)` /
`#error "the R binding needs the C binding: add the c-binding feature"`, mirroring the Fortran
wrappers' `#ifdef C_BINDING`. So:

- without `R_BINDING` (every profile without `-with-r`, and route 2's library) the shims compile
  to empty objects that need no R headers, while the C ABI stays for Python/direct-C use;
- `R_BINDING` without `C_BINDING` is a configuration error the compiler states, rather than a
  link or load failure later — the shims call the `bind(C)` symbols;
- `build.sh` without R installed builds without the R binding and says so in one line.

A third switch, `NO_INPUT_VALIDATION`, drops the *generated wrappers' input checks* rather than
any binding layer; it is a whole-build directive and is designed in
[`impl-layer.md`](impl-layer.md). It deliberately leaves the null checks here alone: those
prevent a segfault rather than reject a bad value.

The R headers reach fpm's C compiler through `--c-flag` (its `--flag` is Fortran only), and
route 2's through R's own `R CMD SHLIB`; either object links with R's symbols left undefined,
resolved when R loads it, so it carries no `libR` dependency. The shims compile warning-free
under `-Wall -Wextra -Werror` (a user's `~/.R/Makevars` reaches route 2): a size or extent local
no extent reads is marked used, and the registration casts through `void (*)(void)`;
`test_end_to_end_r` compiles every shim that way.

**Route 1's library is loaded by Python too** (`ctypes`), where there is no R to resolve those
symbols. So *every* R API symbol the shims reference is marked `#pragma weak` (in
`tox_marshal.h` and `init.c`, listed in `c_call._WEAK_R_SYMBOLS`): the ordinary eager load
resolves them to null — Python never calls the R code that would use them — while a
*genuinely* missing symbol (a build regression) still fails loudly at load. Weakening only
the *data* symbols and loading `RTLD_LAZY` was rejected: it works, but defers real
missing-symbol errors to first call. Adding an R symbol to the shims means adding it to the
list; `test_ctypes_loads_the_r_bundled_library` catches an omission (its eager load fails).

*Build caveat:* fpm content-hashes each source and never what it includes (fortran-lang/fpm#358,
still so on 0.14.0), so the shims' dependency on `tox_marshal.h` is made visible to it: the
generator stamps the header's hash into every file that includes it (`header_stamp`), and a
change to the header changes each of them. Another R's include directory is a change fpm does not
see either: `build.sh` records it in its build state and rebuilds; with plain fpm, delete
`build/<compiler>_*` after switching R.

---

## Decision: a NULL for a required argument is the caller's error; the checks only help debugging

A C caller that passes `NULL` for a required argument breaks the Fortran standard ("A nonoptional
dummy argument shall be present", F2018 15.5.2.12), so the compiler may assume that it does not
happen. It does: gfortran types a nonoptional scalar dummy as a reference
(`integer(kind=4) & ierr` in `-fdump-tree-original`), and at any optimisation level (seen at `-O1`
and `-O2`) its early jump threading resolves `ierr == 0B` to false and removes the branch, whichever
way round the test is written. In a gfortran library built with `--max-performance`, a `NULL` scalar
-- `ierr`, an input, an output -- therefore crashes the call instead of returning `ERR_POINTER_NULL`; the default `-O0` build and
`--diagnostics` keep the tests (2026-12-01: the crash probed on the real library, the unoptimised
builds on wrappers of the same shape). An extent or string length that sizes another dummy can be
read on entry, before any test, even in an unoptimised build. ifx's `--max-performance`
library kept the tests (`ERR_POINTER_NULL`); its code calls `c_associated` out of line.

The ABI stays as it is, and the checks stay: in an unoptimised build they turn a crash into an
error code, and they cost nothing where the compiler drops them. Python and R never pass `NULL`
for a required argument; a C caller who hits a crash rebuilds with `--diagnostics` and debugs.
Rejected, each moving the contract rather than removing it:

- **Required input scalars by value.** It moves the contract into the prototype, which no shipped
  header states: a wrong prototype goes unnoticed, and `_Bool` takes `NULL` silently as false.
- **`optional` on `ierr` and the outputs, tested with `present()`.** It would allow something only
  to refuse it, and a required argument could no longer be told from an optional one.
- **`type(c_ptr)` arguments converted with `c_f_pointer`.** The caller would have to match a type
  the signature no longer states.
- **Dropping the checks.** They still mean something in an unoptimised build.
- **A build feature adding `-fno-delete-null-pointer-checks`.** Considered, not pursued.

## Decision: the null-check order is `ierr`, scalars, arrays

This is the fix for the standing `TODO codegen` in `src/macros.h`.

`c_loc` **may not be given a zero-size target**. A wrapper that null-checks
`M_CHECK_NON_NULL(array)` before the extent sizing that array is known to be readable is
not standard-conforming — and a caller passing a legitimately empty array hits exactly
that.

So:

1. **`ierr` first.** It is the only channel for reporting anything. If its own pointer is
   null there is no way to signal failure at all, so `M_CHECK_IERR_NON_NULL` returns
   silently rather than dereferencing it to say so.
2. **`call set_ok(ierr)`.** A procedure that declares no `ierr` of its own will never set
   it, and the wrapper would return whatever was on the stack.
3. **Every scalar**, which includes every extent and every string length. The order does not
   protect an extent or length that sizes another dummy: that one can be read on entry (see the
   decision above).
4. **The arrays**, each guarded by the element count that step 3 has just made safe to
   read:

   ```fortran
   #define M_CHECK_ARRAY_NON_NULL(ARG, N) if ((N) > 0) then; M_CHECK_NON_NULL(ARG); end if
   ```

Within step 4, an array whose shape travels in a separate argument waits for that
argument — its count is `product(data_shape)`, which means reading it.

**Consequence, and it is deliberate:** an empty array passes through untouched. The
callee's own `validate_dimension_size` decides whether empty is an error for that routine,
which is where that policy already lives.

**This is why extents and shape arguments may never be optional** — the wrapper reads them
before it may take `c_loc` of the arrays they size. `ir/validate.py` enforces it.

---

## Decision: an input axis the declaration computes is passed, and compared in the wrapper

A `bind(C)` wrapper receives a pointer, and the callee's explicit-shape dummy trusts whatever
extent it is declared with. For an axis named by an argument or a constant, Python and R compare
the array they are handed before the call (`language-layers.md`). For an axis the declaration
*computes* -- `expr(sum(reps_per_tissue), n_genes)`, `velocity(max(0_int32, n_timepoints - 1),
...)` -- only Fortran knows the value, so (#221 A-shape):

1. **C is given the actual extent** of that axis, as an argument right after the array
   (`n_expr_elements_dim_1`, the assumed-shape extent's name and origin), which Python and the R
   shim read off the array exactly as they read an assumed-shape one. That is the whole C ABI
   change, and the rule decides its size: every non-`tmp_` input axis declared by an expression
   over arguments gets one. On main at #221 that came to three arguments in three symbols
   (`calc_tiss_avg_c`, `compute_acceleration_from_velocity_c`,
   `compute_acceleration_from_velocity_trajectory_c`) -- a count, not a limit: a branch declaring
   another such axis gets another (#182's `centroids(n_factors*n_timepoints, ...)`). A direct
   C caller passes the extent of the buffer it has; no header is published, so a caller
   written against the old prototype still links and must be updated by hand.
2. **The wrapper declares the array with it**, and counts it in `M_CHECK_ARRAY_NON_NULL`. The
   declared expression in a `bind(C)` dummy's declaration is evaluated on entry: `sum(reps_per_tissue)`
   dereferenced `reps_per_tissue` before the null check of step 4 could run, and a null one
   crashed the caller instead of returning `ERR_POINTER_NULL` (attack-shape F3). No expression
   reading an array's contents may sit in a declaration or a null-check count.
3. **After every null check, it compares** the passed extent with the declaration, evaluated in
   Fortran, and reports `ERR_SIZE_MISMATCH` at the array's position. An array the expression reads
   has been null-checked by then, or is empty, and reading an empty one reads nothing. An optional
   array is compared only when present: C passes 0 for an absent one's extent. A code carries no
   text, so Python and R complete the message with the declared shape, which they hand
   `check_err_code` beside the argument names (`CWrapper.size_checks` decides for both sides
   which arrays): `'expr' is declared with shape (sum(reps_per_tissue), n_genes)`.
4. **Not under `NO_INPUT_VALIDATION`.** That directive drops checks of *values* for a caller who
   knows its data; this one keeps a short buffer from being read past, which no knowledge of the
   values makes safe -- the same reason the null checks stay.

A shaped array (`arr(n_strings)` beside `arr_shape`, the serde helpers) gets the same comparison
with no argument added: the wrapper views `product(arr_shape)` elements and the callee is declared
with `n_strings`, so a C caller whose two disagreed had the callee write past the view.

*Refused* (`c_abi._can_check`): an expression reading an optional, an `intent(out)` dummy, a dummy
the wrapper converts (under its name in the wrapper it is the C buffer, not the declared value), or
an array whose own extent is computed, whose check would have to come first. None occurs on main.

*Rejected:* passing every input axis's extent to C (about 430 arguments on main), which repeats a
bare-name extent that is already an argument. *Rejected:* assumed-shape `foo` tiers, which would
protect Fortran callers too but needs this passed extent anyway, gives up sequence association and
can copy a strided actual; FES decided (2026-10-26) that a Fortran caller of `foo` stays
responsible for its extents. *Rejected:* a constant axis as a C argument too (`fields(n, 2, m)`):
a C caller cannot get a literal wrong by passing a pointer, and the bindings compare it exactly.

## Decision: an argument position always numbers the Fortran dummy list

`ierr` packs the position of the argument it blames. The C wrapper's argument list is *not*
the Fortran one — it inserts an `n_<name>_elements[_dim_k]` per assumed-shape extent and a
`<name>_strlen` per `len=*` character, so `compute_rdi_expert_c` carries `n_dscale_elements`
at C position 5 that the Fortran procedure does not have. The obvious conclusion is that the C
layer should renumber. It should not.

**The position numbers the wrapped Fortran procedure's dummy arguments, at every layer. The
size and string-length arguments the C wrapper inserts are not counted. A direct C caller reads
positions against the Fortran signature.**

Renumbering in C would break the two languages that consume the position. Python and R both
build their argument-name tuple from the *Fortran* procedure (`emit/python_ctypes.py`,
`emit/r_wrapper.py`) and index it with `arg_pos` when they turn an `ierr` into an exception or
a condition — `_COMPUTE_RDI_EXPERT_ARGUMENTS` is the ten Fortran names, with no
`n_dscale_elements` among them. Renumber, and every position from the insertion point onward
names the wrong argument in both. Renumber *and* fix both emitters, and their error messages
start naming arguments no Python or R caller ever passes.

The C layer packs no position of its own, so there is nothing for it to reconcile: neither
`M_CHECK_NON_NULL` nor the unmatched-mode `case default` supplies `arg_pos`. And it never drops
a Fortran argument it can map — an argument it cannot map is a hard generator diagnostic, not a
silently renumbered signature.

The *label* a binding prints is translated where it can be: an `arg_pos` naming an argument the
caller never wrote — an extent read off an array, a `<x>_shape`, an `n_selected_<x>` — is
reported as `(argument 'vec1', via 'n_elements')`, the caller's word first and the Fortran one
after. The position itself is untouched; only the name shown changes, and an argument with no
caller-visible source keeps its Fortran name alone. An extent's source is the first array it is
read off (`readable_owners`), never an output: naming an output blamed something the caller never
wrote. One that sizes only outputs is the caller's own argument and keeps its name, unless it is an
`n_selected_<x>` count, which names its mask.

The Fortran position a binding receives is already the generated Fortran wrapper's own: that
wrapper translates whatever its implementation, prologue or producer returned into its own
dummy list, and clears what names nothing its caller wrote (see "The argument position an `ierr`
carries" in [`impl-layer.md`](impl-layer.md)). `map_err_arg_pos` in `tox_errors` stays for
hand-written code, the author's tool for a helper's position.

## Decision: nullable optionals are `OPTIONAL`, not pointers

An `OPTIONAL` dummy of a `bind(C)` procedure is absent exactly when C passes a null
pointer (TS 29113, folded into F2018). The C prototype stays a plain pointer:

```c
void fx_nullable_c(..., const int *ortholog_set, ...);
```

And the wrapper hands the argument **straight to the callee**, because an optional
associated with an absent optional is itself absent. Presence propagates with no branch:

```fortran
call fx_nullable(ortholog_set = ortholog_set, ...)
```

*Rejected:* a nested if-else chain over every combination of present optionals — O(2ⁿ),
and what the previous generator attempted.

*Rejected:* a `POINTER` dummy plus `c_f_pointer`. F2018 does permit a pointer dummy in
`bind(C)`, but it is passed as a **CFI descriptor** — the prototype would become
`CFI_cdesc_t*` and the plain-pointer ABI would be gone. It would have compiled and been
wrong.

*Note:* `OPTIONAL` was not interoperable before TS 29113 (2012). On an F2008 draft this
design would not have been available.

---

## Decision: logicals cross as `c_bool`

C passes a real `bool`, so Python and R hand over a boolean rather than a 0/1 integer.

**And since 2026-08-14 the sources are `logical(c_bool)` too**, so there is no copy at all:
the wrapper hands the caller's buffer straight to the implementation. It used to declare an
automatic array of default `logical` and convert elementwise, because `c_bool` is one byte and
a default `logical` is four. 31 such array temporaries across 16 wrappers became one — a
scalar, the *result* of the `logical function` `mask_check_state`, which stayed default-kind,
where there was no memory to win and a condition accepts any kind anyway. That function went
with the port of `tox_paralog_analysis` onto `f42_bit_masks_impl`, so no wrapper declares one
now.

The decision was memory, not speed: no boundary buffer, and a quarter of the bytes for every
mask in the library. `misc/bench/logical-kinds/RESULTS.md` has the measurements, and they point the same way
— at the sizes where the memory argument bites, `c_bool` is *faster* for the same reason it is
smaller.

*Rejected:* passing `integer(c_int)` 0/1 and converting with `c_int_as_logical`, as the
previous generator did. It makes every caller in every language do bool→int→logical.

**The lesson the switch taught, which cost four defects to learn: "does Fortran need a copy"
and "does R need a copy" are different questions, and the code had one flag for both.**
`CArgument.needs_conversion` answers the first, and it goes false the moment a dummy is
`logical(c_bool)`. The R emitter had keyed four sites on it — because while every logical was
default-kind the two questions had the same answer. R's logical vector is `LGLSXP`, an array
of 4-byte `int`, whatever kind the Fortran declares, so R *always* rebuilds the bytes. Three
sites then emitted `REAL()` on a logical SEXP, which R rejects at run time, and one crashed the
generator outright. `c_call._r_marshals` is now the single definition all of them ask.

Adding `LGLSXP` to the `R_SEXPTYPE` table would have silenced the crash and been wrong: the
pointer path would then have handed `LOGICAL(sexp)` — an `int*` — to an `unsigned char*`
parameter, and corrupted quietly instead of failing loudly.

Two smaller ones from the same change, both in the Fortran wrapper emitter: kind constants have
to be imported from the module that owns them (`c_bool` is `iso_c_binding`, not
`iso_fortran_env`), and a literal the *emitter itself* writes needs its kind too —
`allow_nan=.true.` against a `logical(c_bool)` dummy is a compile error, because argument
association does not convert kinds. The second means the import list cannot be built from the
arguments alone; `_emitted_literal_kinds` exists for the kinds no argument carries.

---

## Decision: a converted local is allocated, never automatic

A wrapper that converts an argument needs somewhere to convert into, and the obvious spelling
is an automatic array:

```fortran
logical, dimension(n_vectors) :: vectors_selection_mask_f   ! what this used to emit
```

That is stack storage sized by whatever C passed. At 10 000 000 elements a logical mask is
40 MB, and **ifx segfaults on exactly this construct** against a default 8 MB stack; gfortran
survives only because it quietly rehouses large automatics on the heap. It is reachable from
the published API, not a theoretical size: `serialize_logical` takes `arr(n_elements)` of the
caller's choosing, and `is_outlier(n_genes)` is an output copy of the same shape.

Every such local is now `allocatable` and reaches the heap through `M_ALLOCATE`, which is the
same macro the generated Fortran wrappers already use for their work arrays. That fixes the
storage on every compiler, and it turns an allocation failure into `ERR_ALLOC_FAIL` returned
to the caller instead of a crash inside a wrapper whose whole job is to report errors. The
bare `allocate(...)` calls this replaced had no `stat=` at all, so they aborted too.

A scalar `logical` local stays automatic: four bytes, and not a size the caller chooses. A
character local is not allocated at all — it is a pointer view of the caller's buffer, see
*a fixed-length character view* below — so as of that change the real project's C layer
contains no `M_ALLOCATE` at all, and `test_generate.py` asserts exactly that.

*Rejected:* `-heap-arrays` in the ifx profile. It fixes the crash, but per compiler, by a flag
anyone can drop, and it leaves the failure unchecked — an allocation that fails still aborts
rather than returning `ERR_ALLOC_FAIL`. The allocation belongs in the emitted code, where it
can be reasoned about, not in a build flag.

The measured cost of the copies these locals exist for is in `misc/bench/logical-kinds/RESULTS.md`; it is
small, and the stack is the reason this changed, not the speed.

---

## Decision: a string array crosses as a fixed-width char matrix, not `char**`

A Fortran `character(len=n), dimension(m)` is **one contiguous block** of `n*m` bytes. C's
idiomatic `char*[]` is an array of *pointers* to scattered blocks. There is no zero-copy
bridge between those two memory models, so the wire format is the shape both languages can
express contiguously: a column-major `strlen x n_strings` matrix of
`character(len=1, kind=c_char)`, one column per string, plus `strlen` as its own argument
because a `char*` carries no length.

Each binding pays a different price for that, and neither pays much. NumPy's fixed-width `S`
dtype *is* the layout, byte for byte, so Python passes `arr.itemsize` as the `strlen` and
copies nothing. R's `STRSXP` is an array of pointers to scattered `CHARSXP`s, so `tox_char_in`
genuinely packs it into a `len x n` buffer.

The cost is padding to the longest string, which is why a ragged array of mostly-short IDs
carries the longest one's width throughout. That is inherent to the format; the alternative is
an offsets array, which is a different and much larger design.

**Fixed-width padded blocks are the normal C representation for bulk string data**, not an
oddity of this project: HDF5 fixed-length string datatypes, Arrow's `FixedSizeBinary`, tar and
FITS headers, `sockaddr_un.sun_path`, and NumPy's own `S`/`U` dtypes are all exactly this. For
*arrays* of strings it is essentially the only zero-copy option in C too.

---

## Decision: a string crosses as a fixed-length pointer view, blank-padded, and is never converted

### Multibyte characters: the width is right, and the encoding is UTF-8 both ways

Checked 2026-08-14, because a fixed-width format truncates the moment the width is measured in
different units from the payload.

**It is not.** Both bindings measure bytes, which is the same unit the buffer is filled in, so a
UTF-8 string is never truncated by the sizing. R's `tox_max_strlen` measures the UTF-8 bytes of
each `CHARSXP`, not the character count (`nchar()` would have been the bug). Python builds the
buffer with `.encode()` — UTF-8 bytes — into a NumPy `S` dtype whose `itemsize` is likewise
bytes. Fortran agrees: `character(len=n)` of kind `c_char` is n bytes.

**The API declares that a string is UTF-8** (#221, the input contract in
`language-layers.md`). R used to copy a string's bytes as they stood, so a latin1 `"\xe9"` and
the UTF-8 `"\u00e9"` reached Fortran as two different strings, and marked what came back
native/unknown, which is wrong outside a UTF-8 locale. Now `tox_char_in` takes every string
through `tox_utf8`, which goes by what R marks it as and never by the locale: a string marked
UTF-8, and an unmarked one, passes as it stands if it is well-formed UTF-8; a latin1 one is
translated (`Rf_translateCharUTF8`, which is `enc2utf8` in C, and only for it); anything else is
refused -- "bytes", and a latin1 byte Windows-1252 leaves undefined, which R would write out as
`<81>` (caught by counting: every latin1 byte is one character). `tox_char_out` marks what it
returns `CE_UTF8`. Translating an unmarked string too, as the first form did, is locale-dependent:
in the C locale R writes every non-ASCII byte out as escape text (`<c3><a9>`), which is valid
ASCII and so passed (`language-layers.md`). Python's `str` is Unicode already: it refuses a lone surrogate, which no encoding
can carry, and a NUL, which R cannot hold at all. So what Fortran sees and builds is UTF-8 by
contract, and marking it so is not an assertion about bytes it never checked.

**For the pointer view specifically, blank padding is safe.** No UTF-8 continuation byte is
`0x20` — they are all `0x80`-`0xBF` — so `trim` and `len_trim` cannot split a character, and
neither could the NUL scan they replaced. What can split one is any *byte-index* slice of a
`character(len=n)` (`s(1:k)`), but that is inherent to Fortran character handling and no worse
under a pointer view than it was before.


The wrapper used to convert the matrix into `character(len=:), allocatable, dimension(:)` with
`c_char_2d_as_string`, which scanned each column for `c_null_char` and copied. That conversion
is now a pointer remap costing nothing: `character(len=n), dimension(m)` and
`character(len=1), dimension(n, m)` have **identical layout** -- contiguous, column-major,
string *i* at bytes `[(i-1)n+1 .. i*n]` -- so the view is pure reinterpretation.

Probed on 2026-08-14 against gfortran 16.1 and ifx 2026.1, at default, `-std=f2018`/`-stand
f18` and `-std=f2023`/`-stand f23`:

| form | gfortran | ifx |
|---|---|---|
| `c_f_pointer` to `character(len=n), pointer` (scalar) | OK, no diagnostics | OK, no diagnostics |
| `c_f_pointer` to `character(len=n), pointer :: v(:)` from an assumed-size `dimension(strlen,*)` dummy, `intent(in)` and `intent(out)` | OK, no diagnostics | OK, no diagnostics |
| `c_f_pointer` to `character(len=:), pointer` (deferred) | compiles, **empty string** | compiles, **SIGSEGV** |
| `c_f_strpointer` (F2023) | **absent from `iso_c_binding`** | works, but warns #8893 even at `-stand f23` |

**Never remap onto a deferred-length pointer.** It compiles clean on both compilers at every
standard level, with no warning, and then produces two different wrong answers. If this shape
is ever written it must be caught by review, because no compiler will catch it.

`c_f_strpointer` is the route F2023 added for exactly this, and it is not usable: the current
gfortran release does not have it at all, and ifx does not consider it standard even under its
own F2023 flag.

**On conformance.** By the letter of F2018 a `character(len=n)` scalar with `n > 1` is not an
interoperable *type*, so `c_f_pointer` onto one is arguably outside the standard. The reason is
not NUL-termination -- C has no string type at all, and `char[n]` and `character(len=n)` have
exactly the same layout. It is that C's type system has no length parameter, so the
correspondence is one Fortran object to *n* C objects, and interoperability is defined between
types. That is why the len>1 allowance exists only as a **dummy-argument** rule for `bind(C)`
procedures, which `c_f_pointer` cannot reach. There is no ABI question here, only a formal one,
which is why every compiler does the obvious thing.

The fully conforming fallback, if that ever matters, is for the implementation to take the 2-D
`character(len=1)` buffer directly -- no pointer, no remap, and no conversion either, at the
cost of clumsier string handling inside the kernel.

### What adopting it required

**The wire format is blank-padded, both ways.** The conversion trimmed at the first NUL; a
remap yields the full padded width, so whatever pads a short string *is* part of the value.
Fortran's own convention is *blank* padding -- `trim`, `len_trim` and string comparison all
work on blanks, not NULs -- so the bindings blank-pad instead: `memset(buf, ' ', total)` in
`tox_char_in` and `tox_char_alloc`, `bytes.ljust(width)` on the NumPy side, and
`tox_char_out` / `.rstrip(' ')` trimming blanks rather than scanning for a NUL. The trade is
that a value genuinely ending in blanks stops round-tripping, which for gene and family IDs
is no loss.

**For arrays that is behaviour-preserving.** `c_char_2d_as_string` already allocated
`character(len=strlen) :: str_out(n)` and assigned each string into it, which blank-pads to
the full width. So implementations were already receiving blank-padded fixed-width arrays of
exactly this width, and every consumer already trims. For *scalars* the length changes from
trimmed to blank-padded, which is safe because 17 of the 21 boundary character arguments are
filenames and `FILE=` removes trailing blanks (F2018 12.5.6.10) -- safer padded than
NUL-terminated -- and because nothing in `src/` ever reads `len()` of a boundary scalar.

**The published C ABI is byte-identical and its semantics are not.** The symbol set and the
prototypes do not move, but a direct C caller must now blank-pad rather than NUL-terminate:
`char buf[16] = "genes.tsv"` used to work and now yields a filename with embedded NULs. Nothing
in-tree does that -- Python and R are the only callers -- but it is the one thing
the direct-C audience (a library built without the R binding, used from C) has to be told. Mode strings are the exception and accept
either convention; see below.

**A nullable optional needs a target and an explicit `nullify`.** `c_loc` requires TARGET,
which an optional was deliberately not given; the eight optional characters of
`save_tox_data_c` now carry `optional, target`, which is legal on a `bind(C)` dummy and costs
the ABI nothing. The absent case is a *disassociated* pointer, which F2018 15.5.2.12 makes an
absent optional dummy -- the same rule the unallocated allocatable used. It must be a
`nullify` statement and never `=> null()`: an initialiser gives the local an implicit SAVE,
which is both thread-unsafe and formally impossible on an automatic-length object, and both
compilers accept the spelling silently.

**A nullable mode is passed as a pointer to its integer, by the same rule.** A mode is the one
optional the wrapper converts, so it cannot be handed straight on as above: the callee takes
the integer the string names, and an integer local is always present. The wrapper declares the
integer `target` and a pointer to it, `nullify`s the pointer, and only under `present(...)`
views the string, maps it and associates the pointer; the callee is handed the pointer, which is
absent when it stayed disassociated. The string dummy is `optional, target`, because
`c_char_as_view`'s result points into its TARGET dummy and would be undefined on return
otherwise (F2018 15.5.2.4). Before (#221), the view was taken unguarded -- a null dereference
that killed Python and R when the mode was omitted -- and the local integer was passed, so the
callee would have seen the mode present all the same. A mode with a `DM_DEFAULT` is not
nullable and keeps the plain local.

*Rejected:* an `allocatable` integer, the nullable logical's idiom, which is absent while
unallocated. It costs an allocation that can fail, for four bytes, where the pointer costs
nothing and cannot fail.

**An array of no strings is viewed at an anchor (#221 B3, 2026-10-27).** `M_CHECK_ARRAY_NON_NULL`
lets an empty array through unchecked, so the remap is the first place the wrapper takes `c_loc`
-- and `c_loc` of a zero-size target is not allowed, while the callee still needs an associated
view: a non-optional dummy cannot receive a disassociated pointer (gfortran: "Pointer actual
argument is not associated", ifx segfaults). So an array of strings with no element is viewed at
the C wrapper module's own `character(kind=c_char, len=1), target :: empty_view_anchor`, shape
`[0]`, and the callee decides about an empty array as it does for every other kind. The form is
one `c_f_pointer` of a `type(c_ptr)` chosen by `if`:

```fortran
M_CHECK_CHARACTER_ARRAY_VIEW(family_ids, family_ids_strlen, n_family_ids_elements)
family_ids_address = c_loc(empty_view_anchor)
if (n_family_ids_elements > 0) family_ids_address = c_loc(family_ids)
call c_f_pointer(family_ids_address, family_ids_f, [n_family_ids_elements])
```

Probed (#221 attack-b, `b3/`) on gfortran 16.1 `-fcheck=all -Wall -Wextra -std=f2023` and ifx
2026.1 `-check all -warn all -stand f23`: zero strings of width 5, 1 or 0 give an associated,
contiguous view of size 0 with the right `len`, as an `intent(in)`, an `intent(out)` and an
explicit-shape dummy, from Python and R through every string-array procedure on main. What stays
refused is what has no address to view: a zero width with strings in it, a negative count, and a
single string of zero width (`M_CHECK_CHARACTER_VIEW`) -- reachable from C only, since Python and
R pad an empty string to one blank.

*Rejected:* refusing the empty array as `ERR_EMPTY_INPUT`, which is what the wrapper did: a data
set with zero families could be written from Fortran and from no binding. *Rejected:* two
`c_f_pointer` calls, one per branch -- gfortran warns that the descriptor may be used
uninitialised. *Rejected:* `merge(c_loc(a), c_loc(anchor), n > 0)` -- an internal compiler error
on ifx 2026.1, and it takes `c_loc` of the zero-size buffer regardless.

**A mode string is viewed up to its first NUL, so it accepts either convention.** A mode
(`mode`, `method`) is a fixed-width `select case` lookup with no `strlen` argument, and the
wrapper views it with `c_char_as_view` (`src/f42/tox_conversions.F90`), which ends the string
at the first NUL if there is one and otherwise takes the whole buffer. A plain fixed-width view
would have served both bindings -- a blank-padded buffer compares equal to the shorter `case`
literal, because a Fortran character comparison blank-pads the shorter operand -- but a
hand-written C caller that writes `"ward"` into a zeroed `char[8]` sends `"ward\0\0\0\0"`,
which compares unequal and returns `ERR_INVALID_INPUT`. Both bindings blank-pad, so every suite
would have stayed green while the C ABI silently narrowed to blank-padded callers only. FES
caught that in review (`b103ab69`, 2026-08-14); `test_c_char_as_view` in
`test/mod_test_conversions.F90` pins both conventions, since only one of them is reachable end
to end.

*Rejected:* the plain fixed-width view, for exactly that reason.

`c_char_as_view` also replaced `c_char_1d_as_string`, the last conversion. Its one other caller,
`get_zip_entry_name`, maps a fixed 4096-byte window over libzip's `zip_get_name` and has no
bound to remap against, so it needs the NUL scan too; it now returns a view into libzip's
memory rather than a copy (see [`impl-layer.md`](impl-layer.md)). The other three conversions
-- `c_char_2d_as_string` and `string_as_c_char_{1d,2d}` -- went with the pointer view, with
their 42 call sites.

The probe, reduced to the case that decides it:

```fortran
subroutine take_in(strlen, n_strings, arr)
    integer(c_int), intent(in) :: strlen, n_strings
    character(kind=c_char, len=1), dimension(strlen, *), intent(in), target :: arr
    character(len=strlen), pointer :: view(:)
    integer :: i

    call c_f_pointer(c_loc(arr), view, [n_strings])
    do i = 1, n_strings
        print '(a,i0,3a)', 'in', i, '=[', trim(view(i)), ']'
    end do
end subroutine take_in
```

Re-run it against any new compiler before relying on this.

---

## Decision: kinds map through an explicit table

A kind with no entry in the table is an **error**, not a guess. Guessing produces a
wrapper that compiles and lies — which is exactly what the previous generator did for
`complex`, emitting `real(c_double_complex)`: a *real* of a complex kind. It compiles,
because `c_double_complex` and `c_double` are both 8 bytes.

---

## Decision: generated modules use `M_IMPLICIT_NONE`

A bare `implicit none` constrains only **variables**. A call to a procedure that does not
exist still compiles, as an implicit external, and fails at link time with a message
naming a symbol rather than a line.

Generated code is exactly where that must not be possible — a typo there is the
generator's fault and should surface at its output. `M_IMPLICIT_NONE` expands to
`implicit none (type, external)` (F2018), which makes it a compile error at the call site.

Worth adopting in hand-written modules for the same reason.

---

## Decision: an array with a separate shape is assumed size, and sliced on call

Serialised arrays arrive flat with their shape in a `<arg>_shape` argument, so the wrapper
declares `dimension(*)`. But an assumed-size actual **cannot be passed to an
assumed-shape dummy**, so the call slices it to its real extent:

```fortran
call fx_serialized(data = data(1:product(data_shape)), ...)
```

`product`, not `size`: `size(data_shape)` is the **rank**. (The previous generator emitted
`data(1:size(data_shape))`, which would have passed a 1000-element array as 2 elements.)

---

## Decision: declarations are ordered so extents come first

Referring to a symbol typed further down the specification part is a **GNU extension**,
not standard Fortran — `gfortran -std=f2018` rejects `dimension(n)` above `integer :: n`.
So anything named in someone's extents is hoisted; everything else keeps the author's
order.

An extent that names no argument is a module constant (`points(N_AXES, n)`), and the wrapper,
which redeclares every argument but imports only the procedure it calls, imports it from the
module that defines it, beside the mode parameters (`CWrapper.size_constants`, #221 B13).
The binding languages read the same model with every such constant replaced by its evaluated
value (`CWrapper.with_constant_sizes_evaluated`): C and Python have no name for it, and the
value is what the Fortran wrapper's own declaration means anyway.

---

## Decision: a function is exposed as a subroutine

C receives the result as an `intent(out)` argument, placed **before** the error code, so
that adding a result to a subroutine does not move `ierr` for existing callers -- before the
function's *own* `ierr` too, where it declares one (`_Builder.build`). That case used to get its
result appended after it (`hw_ownierr_c(n, x, ierr, total)`), the one published signature that
did not end in `ierr`, and the order check every C wrapper is held to
(`_Builder._check_error_is_last`, beside `validate`'s check of the Fortran order) exempted it
until #221's B1 moved the result. A function implementation's Fortran tiers take the result at
the same place (`synthesize.published_arguments`), so every layer agrees: `..., result, ierr`.

The result needs a `result(...)` clause (`validate.function_result_problems`). Named after the
function, it would be a dummy of the wrapper that `use`s the function by that name -- which
neither compiler accepts, and which the stripped name cannot avoid either, being the wrapper's
own. *Rejected:* naming the argument after the function where there is no clause (#221's first
design), for exactly that reason.

---

## Decision: only the kinds R can hold

`KIND_MAP` knows the C counterpart of `int8`, `int64`, `real32`, `c_size_t` and the rest, and the
C layer could pass any of them. The bindings cannot: R holds an integer as int32 and a number as
real64, its shim takes `INTEGER()` / `REAL()` storage whatever the Fortran kind, and the generated
validators exist for int32 and real64 only. So `validate` refuses every other kind on an exported
argument (`SUPPORTED_KIND_VALUES`: a numeric kind compared by value so `c_int` and `c_double`
pass, a logical kind by name), rather than `KIND_MAP` losing entries: what C could carry and what
the bindings can are two different questions, and the refusal says which one failed. A kind both
would refuse (`real(4)`, which `KIND_MAP` does not spell) gets the binding's error alone: the C ABI
stays quiet about what `validate.bindings_cannot_carry` already refuses.

---

## How this is checked

Not by eye. The test suite generates the wrappers from the fixture modules, compiles them
with `gfortran -std=f2018`, builds a shared library, and calls it from the generated
Python. See `tests/test_end_to_end.py`.

Three of the decisions above exist *because* the compiler rejected the first attempt.
