program test_sparse_metis_guard
    ! METIS (ordering 3) falls back to AMD (1) above sparse_metis_max_nz, and
    ! a system ordered that way still solves to its manufactured solution.
    use sparse_mod, only: sparse_solve, sparse_solve_method, sparse_ordering, &
        sparse_metis_max_nz, suitesparse_ordering
    implicit none
    integer, parameter :: dp = kind(1.0d0), n = 20
    real(dp) :: a(n, n), x(n), b(n)
    integer, allocatable :: irow(:), pcol(:)
    real(dp), allocatable :: val(:)
    integer :: i, j, k, nz

    if (suitesparse_ordering(3, 1000) /= 3) error stop 'METIS kept below the bound'
    if (suitesparse_ordering(1, 2000000000) /= 1) error stop 'AMD request kept'
    if (suitesparse_ordering(3, 2000000000) /= 1) error stop 'METIS above the bound becomes AMD'

    a = 0
    do j = 1, n
        do i = max(1, j - 2), min(n, j + 1)
            a(i, j) = -1.0_dp + 0.1_dp*i
        end do
        a(j, j) = 6.0_dp + j
        x(j) = cos(0.4_dp*j)
    end do
    b = matmul(a, x)
    nz = count(a /= 0)
    allocate (irow(nz), pcol(n + 1), val(nz))
    k = 0
    do j = 1, n
        pcol(j) = k + 1
        do i = 1, n
            if (a(i, j) /= 0) then
                k = k + 1; irow(k) = i; val(k) = a(i, j)
            end if
        end do
    end do
    pcol(n + 1) = k + 1
    sparse_solve_method = 3
    sparse_ordering = 3
    sparse_metis_max_nz = nz - 1
    call sparse_solve(n, n, nz, irow, pcol, val, b)
    if (maxval(abs(b - x)) > 1e-12_dp) error stop 'solution with the fallback ordering'
    print *, 'PASS'
end program test_sparse_metis_guard
