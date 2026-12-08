module grid_mod
    use precision_mod
    use problem_mod
    implicit none
    private
    public :: grid_solve

contains

    !  Метод сеток для X'' = f(t, X, X')
    !  (X_{i-1} - 2X_i + X_{i+1})/h^2 = f(t_i, X_i, (X_{i+1}-X_{i-1})/(2h))
    subroutine grid_solve(filename)
        character(len=*), intent(in) :: filename
        integer :: n_steps, n_int, i, iter, unit
        real(dp), allocatable :: X(:), X_full(:), G(:), J(:, :), dX(:)
        real(dp) :: res
        real(dp), parameter :: tol = 1.0e-12_dp
        integer, parameter :: max_iter = 100

        n_steps = nint((t_b - t_a) / h)
        n_int = n_steps - 1
        allocate(X(n_int), G(n_int), J(n_int, n_int), dX(n_int), X_full(0:n_steps))

        ! Начальное приближение — линейная интерполяция между границами
        do i = 1, n_int
            X(i) = X_a + (X_b - X_a) * real(i, dp) / real(n_steps, dp)
        end do

        ! Метод Ньютона
        do iter = 1, max_iter
            call compute_G(X, G, n_int)
            res = maxval(abs(G))
            if (res < tol) exit
            call compute_J(X, J, n_int)
            call gauss_solve(J, -G, dX, n_int)
            X = X + dX
        end do
        write(*, '(A,I0,A,ES12.4)') 'grid:        iter = ', iter-1, ', |G|_max = ', res

        ! Полный массив с граничными точками
        X_full(0) = X_a
        X_full(n_steps) = X_b
        X_full(1:n_int) = X

        ! Сохранение: t, X, V (V из конечных разностей)
        open(newunit=unit, file=filename, status='replace', action='write')
        do i = 0, n_steps
            block
                real(dp) :: t_i, V_i
                t_i = t_a + i * h
                if (i == 0) then
                    V_i = (X_full(1) - X_full(0)) / h
                else if (i == n_steps) then
                    V_i = (X_full(n_steps) - X_full(n_steps - 1)) / h
                else
                    V_i = (X_full(i + 1) - X_full(i - 1)) / (2.0_dp * h)
                end if
                write(unit, '(*(ES25.16,1X))') t_i, X_full(i), V_i
            end block
        end do
        close(unit)

        deallocate(X, G, J, dX, X_full)
    end subroutine grid_solve

    ! Вектор невязки G(X)
    subroutine compute_G(X, G, n_int)
        real(dp), intent(in) :: X(n_int)
        real(dp), intent(out) :: G(n_int)
        integer, intent(in) :: n_int
        integer :: i
        real(dp) :: Xim1, Xip1, Vi, t_i

        do i = 1, n_int
            if (i == 1) then
                Xim1 = X_a
            else
                Xim1 = X(i - 1)
            end if
            if (i == n_int) then
                Xip1 = X_b
            else
                Xip1 = X(i + 1)
            end if
            t_i = t_a + i * h
            Vi  = (Xip1 - Xim1) / (2.0_dp * h)
            G(i) = (Xim1 - 2.0_dp * X(i) + Xip1) / (h * h) - f(t_i, X(i), Vi)
        end do
    end subroutine compute_G

    ! Якобиан
    subroutine compute_J(X, J, n_int)
        real(dp), intent(in) :: X(n_int)
        real(dp), intent(out) :: J(n_int, n_int)
        integer, intent(in) :: n_int
        integer :: i
        real(dp) :: Xim1, Xip1, Vi, t_i, fX, fV

        J = 0.0_dp
        do i = 1, n_int
            if (i == 1) then
                Xim1 = X_a
            else
                Xim1 = X(i - 1)
            end if
            if (i == n_int) then
                Xip1 = X_b
            else
                Xip1 = X(i + 1)
            end if
            t_i = t_a + i * h
            Vi  = (Xip1 - Xim1) / (2.0_dp * h)
            fX  = dfdx(t_i, X(i), Vi)
            fV  = dfdv(t_i, X(i), Vi)

            if (i > 1) J(i, i-1) = 1.0_dp/(h*h) + fV/(2.0_dp*h)
            J(i, i) = -2.0_dp/(h*h) - fX
            if (i < n_int) J(i, i+1) = 1.0_dp/(h*h) - fV/(2.0_dp*h)
        end do
    end subroutine compute_J

    ! Решение A*x = b методом Гаусса
    subroutine gauss_solve(A, b, x, n)
        integer, intent(in)  :: n
        real(dp), intent(in)  :: A(n, n), b(n)
        real(dp), intent(out) :: x(n)
        real(dp) :: M(n, n), rhs(n), tmp
        integer :: i, j, k, piv

        M = A
        rhs = b
        do k = 1, n - 1
            piv = k
            do i = k + 1, n
                if (abs(M(i,k)) > abs(M(piv,k))) piv = i
            end do
            if (piv /= k) then
                do j = k, n
                    tmp = M(k,j); M(k,j) = M(piv,j); M(piv,j) = tmp
                end do
                tmp = rhs(k); rhs(k) = rhs(piv); rhs(piv) = tmp
            end if
            do i = k + 1, n
                M(i,k) = M(i,k) / M(k,k)
                do j = k + 1, n
                    M(i,j) = M(i,j) - M(i,k) * M(k,j)
                end do
                rhs(i) = rhs(i) - M(i,k) * rhs(k)
            end do
        end do
        do i = n, 1, -1
            tmp = rhs(i)
            do j = i + 1, n
                tmp = tmp - M(i,j) * x(j)
            end do
            x(i) = tmp / M(i,i)
        end do
    end subroutine gauss_solve

end module grid_mod
