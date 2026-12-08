module problem_mod
    use precision_mod
    implicit none
    private
    public :: t_a, t_b, X_a, X_b, h, f, dfdx, dfdv

    ! Краевая задача:  X'' = f(t, X, X'),  X(t_a) = X_a,  X(t_b) = X_b
    ! Тест: X'' = 6 X^2, точное решение X = 1/(1+t)^2
    real(dp), parameter :: t_a = 0.0_dp
    real(dp), parameter :: t_b = 1.0_dp
    real(dp), parameter :: X_a = 1.0_dp
    real(dp), parameter :: X_b = 0.25_dp
    real(dp), parameter :: h = 0.01_dp    ! 100 интервалов

contains

    ! Правая часть: X'' = f(t, X, V)
    pure real(dp) function f(t, X, V) result(acc)
        real(dp), intent(in) :: t, X, V
        acc = 6.0_dp * X * X
        ! t и V не используются в этой тестовой задаче
    end function f

    ! Частная производная df/dX
    pure real(dp) function dfdx(t, X, V) result(df)
        real(dp), intent(in) :: t, X, V
        df = 12.0_dp * X
    end function dfdx

    ! Частная производная df/dV
    pure real(dp) function dfdv(t, X, V) result(df)
        real(dp), intent(in) :: t, X, V
        df = 0.0_dp
    end function dfdv

end module problem_mod
