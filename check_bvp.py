#!/usr/bin/env python3
"""Сверка решений краевой задачи и построение графиков"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys


def read_dat(path):
    d = np.loadtxt(path)
    return d[:, 0], d[:, 1], d[:, 2]


def exact(t):
    return 1.0 / (1.0 + t)**2


def main():
    t_l, X_l, V_l = read_dat('shoot_left.dat')
    t_r, X_r, V_r = read_dat('shoot_right.dat')
    t_g, X_g, V_g = read_dat('grid.dat')

    xe = exact(t_g)

    err_l = np.max(np.abs(X_l - xe))
    err_r = np.max(np.abs(X_r - xe))
    err_g = np.max(np.abs(X_g - xe))

    print(f'shoot_left : N={len(t_l)}, max|X - exact| = {err_l:.3e}')
    print(f'shoot_right: N={len(t_r)}, max|X - exact| = {err_r:.3e}')
    print(f'grid       : N={len(t_g)}, max|X - exact| = {err_g:.3e}')

    diff_lr = np.max(np.abs(X_l - X_r))
    diff_lg = np.max(np.abs(X_l - X_g))
    print(f'|shoot_left - shoot_right| = {diff_lr:.3e}')
    print(f'|shoot_left - grid|        = {diff_lg:.3e}')

    # Графики
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    ax1, ax2 = axes

    ax1.plot(t_g, xe, 'k-', linewidth=2, label='точное')
    ax1.plot(t_l, X_l, 'ro', markersize=2, label='пристрелка слева')
    ax1.plot(t_r, X_r, 'g+', markersize=4, label='пристрелка справа')
    ax1.plot(t_g, X_g, 'b--', linewidth=1, label='сетка')
    ax1.set_xlabel('t'); ax1.set_ylabel('X(t)')
    ax1.legend(); ax1.grid(True); ax1.set_title('Решения')

    ax2.semilogy(t_l, np.maximum(np.abs(X_l - xe), 1e-16), 'r-', label='пристрелка слева')
    ax2.semilogy(t_r, np.maximum(np.abs(X_r - xe), 1e-16), 'g--', label='пристрелка справа')
    ax2.semilogy(t_g, np.maximum(np.abs(X_g - xe), 1e-16), 'b-.', label='сетка')
    ax2.set_xlabel('t'); ax2.set_ylabel('|X - X_exact|')
    ax2.legend(); ax2.grid(True); ax2.set_title('Ошибки')

    plt.tight_layout()
    plt.savefig('plots.png', dpi=150)
    print('График: plots.png')

    tol = 1.0e-3
    ok = err_l < tol and err_r < tol and err_g < tol
    print('OK' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
