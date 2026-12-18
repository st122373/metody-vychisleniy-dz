// ДЗ 6. Уравнение Пуассона для функции тока:  psi_xx + psi_yy = -omega(x, y)  в [0, Lx] x [0, Ly],
// psi = 0 на границе. Пятиточечная схема на равномерной сетке Nx x Ny отрезков (hx = Lx/Nx, hy = Ly/Ny).
//
// Матричный вид A psi = b: неизвестные — внутренние узлы (i = 1..Nx-1, j = 1..Ny-1), нумерация
// k = (j-1)(Nx-1) + (i-1) (строки сетки подряд). Тогда
//   A = tridiag_blocks(-I/hy^2, T, -I/hy^2),  T = tridiag(-1/hx^2, 2/hx^2 + 2/hy^2, -1/hx^2),
// т.е. A — блочно-трёхдиагональная (Ny-1 блоков размера (Nx-1) x (Nx-1)), b_k = omega(x_i, y_j).
// Матрица симметрична, положительно определена, с нестрогим диагональным преобладанием.
// Итерационные методы ниже работают с сеткой напрямую (matrix-free): одна итерация = O(Nx Ny).
// Защита от повторного включения заголовка.
#pragma once

#include <string>
#include <vector>

// Параметры задачи.
struct PoissonProblem {
    double Lx = 1.0, Ly = 1.0;  // размеры области
    int Nx = 40, Ny = 40;       // число отрезков сетки по x и y
    double omega0 = 10.0;       // значение завихренности внутри квадрата
    // Квадрат с завихренностью omega0: [x0, x1] x [y0, y1].
    double x0 = 0.3, x1 = 0.7, y0 = 0.3, y1 = 0.7;
    // false — omega берётся в узлах (как в условии); true — среднее omega по ячейке
    // [x - hx/2, x + hx/2] x [y - hy/2, y + hy/2] (узлы на краю квадрата получают omega0/2, углы omega0/4).
    // Усреднение убирает O(h)-ошибку от разрывной правой части.
    bool averageVorticity = false;

    // Шаг сетки по x.
    double hx() const { return Lx / Nx; }
    // Шаг сетки по y.
    double hy() const { return Ly / Ny; }
    // Завихренность в точке (x, y).
    double vorticity(double x, double y) const;
    double nodeVorticity(int i, int j) const;  // правая часть схемы в узле (i, j)
};

// Значения в узлах (Nx + 1) x (Ny + 1), включая граничные.
struct Grid {
    int Nx = 0, Ny = 0;       // число отрезков
    std::vector<double> v;    // значения, построчно: индекс j * (Nx + 1) + i
    // Пустая сетка.
    Grid() = default;
    // Сетка nx x ny отрезков, заполненная нулями.
    Grid(int nx, int ny) : Nx(nx), Ny(ny), v((nx + 1) * (ny + 1), 0.0) {}
    // Доступ к узлу (i, j) на запись.
    double& operator()(int i, int j) { return v[j * (Nx + 1) + i]; }
    // Доступ к узлу (i, j) на чтение.
    double operator()(int i, int j) const { return v[j * (Nx + 1) + i]; }
};

// Итерационный метод.
enum class IterMethod { Jacobi, GaussSeidel, SOR };
// Имя метода строкой.
std::string toString(IterMethod m);

// Результат решения.
struct PoissonResult {
    Grid psi;                             // функция тока
    int iterations = 0;                   // число итераций
    bool converged = false;               // выполнен ли критерий остановки
    std::vector<double> diffHistory;      // ||psi^(k+1) - psi^(k)||_inf
    std::vector<double> residualHistory;  // ||r^(k)||_inf, r = -omega - Laplace_h psi (если записывается)
};

// Критерий остановки: ||psi^(k+1) - psi^(k)||_inf < tol.
PoissonResult solvePoisson(const PoissonProblem& p, IterMethod m, double tol = 1e-6, int maxIter = 1000000,
                           double omegaSor = 0.0, bool recordResidual = false);

// Оптимальный параметр SOR для задачи Дирихле на прямоугольнике (через rho(B_J)).
double optimalOmega(const PoissonProblem& p);

// ||-omega - Laplace_h psi||_inf по внутренним узлам.
double residualInf(const PoissonProblem& p, const Grid& psi);

// Скорости u = psi_y, v = -psi_x центральными разностями (на границе — односторонние 2-го порядка).
void velocities(const PoissonProblem& p, const Grid& psi, Grid& u, Grid& v);

// Линейная интерполяция psi(x, y) по сетке (для сравнения решений на разных сетках).
double interpolate(const PoissonProblem& p, const Grid& psi, double x, double y);
