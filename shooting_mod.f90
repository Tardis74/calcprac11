module shooting_mod
    use precision_mod
    use problem_mod
    implicit none
    private
    public :: shoot_left, shoot_right

contains

    ! Расширенная система Y = [X, X'], 
    pure subroutine ext_rhs(t, Y, dY)
        real(dp), intent(in) :: t, Y(2)
        real(dp), intent(out) :: dY(2)
        dY(1) = Y(2)
        dY(2) = f(t, Y(1), Y(2))
    end subroutine ext_rhs

    ! Один шаг RK4 
    subroutine rk4_step(t, Y, dt, Y_next)
        real(dp), intent(in) :: t, Y(2), dt
        real(dp), intent(out) :: Y_next(2)
        real(dp) :: k1(2), k2(2), k3(2), k4(2)
        call ext_rhs(t, Y, k1);                    k1 = dt * k1
        call ext_rhs(t + 0.5_dp*dt, Y + 0.5_dp*k1, k2); k2 = dt * k2
        call ext_rhs(t + 0.5_dp*dt, Y + 0.5_dp*k2, k3); k3 = dt * k3
        call ext_rhs(t + dt,       Y + k3,        k4); k4 = dt * k4
        Y_next = Y + (k1 + 2.0_dp*k2 + 2.0_dp*k3 + k4) / 6.0_dp
    end subroutine rk4_step

    ! Интегрирование от (t_start, Y_start) до t_stop
    subroutine integrate(t_start, Y_start, t_stop, Y_end, unit_traj)
        real(dp), intent(in) :: t_start, Y_start(2), t_stop
        real(dp), intent(out) :: Y_end(2)
        integer, intent(in), optional :: unit_traj

        integer :: n_steps, i, sgn
        real(dp) :: t, Y(2), dt, Y_next(2)

        sgn = merge(1, -1, t_stop > t_start)
        n_steps = nint(abs(t_stop - t_start) / h)
        dt = sgn * h

        t = t_start
        Y = Y_start
        if (present(unit_traj)) write(unit_traj, '(*(ES25.16,1X))') t, Y

        do i = 1, n_steps
            call rk4_step(t, Y, dt, Y_next)
            Y = Y_next
            t = t + dt
            if (present(unit_traj)) write(unit_traj, '(*(ES25.16,1X))') t, Y
        end do
        Y_end = Y
    end subroutine integrate

    !  Пристрелка слева: подбор V_a = X'(t_a) под условие X(t_b) = X_b
    subroutine shoot_left(filename)
        character(len=*), intent(in) :: filename
        real(dp) :: V_a, Y_start(2), Y_end(2), Y_end_pert(2), Y_start_pert(2)
        real(dp) :: res, J, dV, eps_jac
        real(dp), parameter :: tol = 1.0e-10_dp
        integer, parameter :: max_iter = 100
        integer :: iter, unit
        logical :: converged

        ! Линейное приближение для V_a
        V_a = (X_b - X_a) / (t_b - t_a)
        Y_start = [X_a, V_a]

        eps_jac = 1.0e-6_dp
        converged = .false.

        do iter = 1, max_iter
            call integrate(t_a, Y_start, t_b, Y_end)
            res = Y_end(1) - X_b
            if (abs(res) < tol) then
                converged = .true.
                exit
            end if

            ! Якобиан конечными разностями
            Y_start_pert = [X_a, V_a + eps_jac]
            call integrate(t_a, Y_start_pert, t_b, Y_end_pert)
            J = (Y_end_pert(1) - Y_end(1)) / eps_jac

            dV = -res / J
            V_a = V_a + dV
            Y_start = [X_a, V_a]
        end do

        if (converged) then
            write(*, '(A,I0,A,ES12.4,A,ES12.4)') &
                'shoot_left:  iter = ', iter-1, ', V_a = ', V_a, ', |res| = ', abs(res)
        else
            write(*, '(A,ES12.4)') 'shoot_left: Newton не сошёлся, |res| = ', abs(res)
        end if

        open(newunit=unit, file=filename, status='replace', action='write')
        call integrate(t_a, Y_start, t_b, Y_end, unit)
        close(unit)
    end subroutine shoot_left

    !  Пристрелка справа: подбор V_b = X'(t_b) под условие X(t_a) = X_a
    subroutine shoot_right(filename)
        character(len=*), intent(in) :: filename
        real(dp) :: V_b, Y_start(2), Y_end(2), Y_end_pert(2), Y_start_pert(2)
        real(dp) :: res, J, dV, eps_jac
        real(dp), parameter :: tol = 1.0e-10_dp
        integer, parameter :: max_iter = 100
        integer :: iter, unit, n_steps, i
        logical :: converged
        real(dp), allocatable :: traj(:, :)
        real(dp) :: t, Y(2), dt, Y_next(2)

        ! Линейное приближение для V_b
        V_b = (X_b - X_a) / (t_b - t_a)
        Y_start = [X_b, V_b]

        eps_jac = 1.0e-6_dp
        converged = .false.

        do iter = 1, max_iter
            call integrate(t_b, Y_start, t_a, Y_end)   ! интегрирование назад
            res = Y_end(1) - X_a
            if (abs(res) < tol) then
                converged = .true.
                exit
            end if

            Y_start_pert = [X_b, V_b + eps_jac]
            call integrate(t_b, Y_start_pert, t_a, Y_end_pert)
            J = (Y_end_pert(1) - Y_end(1)) / eps_jac

            dV = -res / J
            V_b = V_b + dV
            Y_start = [X_b, V_b]
        end do

        if (converged) then
            write(*, '(A,I0,A,ES12.4,A,ES12.4)') &
                'shoot_right: iter = ', iter-1, ', V_b = ', V_b, ', |res| = ', abs(res)
        else
            write(*, '(A,ES12.4)') 'shoot_right: Newton не сошёлся, |res| = ', abs(res)
        end if

        ! Сохранение в прямом порядке (t_a -> t_b):
        n_steps = nint((t_b - t_a) / h)
        allocate(traj(0:n_steps, 3))

        t = t_b
        Y = Y_start
        traj(n_steps, 1) = t
        traj(n_steps, 2:) = Y
        dt = -h
        do i = 1, n_steps
            call rk4_step(t, Y, dt, Y_next)
            Y = Y_next
            t = t + dt
            traj(n_steps - i, 1) = t
            traj(n_steps - i, 2:) = Y
        end do

        open(newunit=unit, file=filename, status='replace', action='write')
        do i = 0, n_steps
            write(unit, '(*(ES25.16,1X))') traj(i, :)
        end do
        close(unit)

        deallocate(traj)
    end subroutine shoot_right

end module shooting_mod
