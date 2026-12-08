!> The `f42_xxh3_hashmap` suite: one suite for the module, as #194 asks, with a child module per
!| container, `mod_test_hashmap.F90` and `mod_test_hashset.F90`, and the fixtures they share.
!| Not a child per procedure, as published modules have: none of these procedures is published,
!| and each container's procedures form one lifecycle, so a case of `put` needs create, get and
!| destroy too. This module only gathers the children's cases; `run_tests` sees one suite.
module mod_test_f42_xxh3_hashmap
    use test_suite, only: test_case
    use mod_test_hashmap, only: get_all_tests_hashmap
    use mod_test_hashset, only: get_all_tests_hashset
    implicit none
    private
    public :: get_all_tests_f42_xxh3_hashmap

contains

    !> Every case of both children, the map's first.
    function get_all_tests_f42_xxh3_hashmap() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_hashmap(), &
                     get_all_tests_hashset()]
    end function get_all_tests_f42_xxh3_hashmap
end module mod_test_f42_xxh3_hashmap
