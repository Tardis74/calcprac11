program main
    use shooting_mod
    use grid_mod
    implicit none

    call shoot_left('shoot_left.dat')
    call shoot_right('shoot_right.dat')
    call grid_solve('grid.dat')

    print '(A)', 'Готово: shoot_left.dat, shoot_right.dat, grid.dat'
end program main