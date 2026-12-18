// Реализация задания 6: правая часть (завихренность), итерационное решение уравнения Пуассона
// (Якоби, Зейдель, SOR) прямо на сетке, невязка, оптимальный omega, скорости и интерполяция.
#include "poisson.h"

#include <algorithm>
#include <cmath>

// PoissonProblem::vorticity — завихренность omega(x, y): omega0 внутри квадрата [x0, x1] x [y0, y1], иначе 0.
double PoissonProblem::vorticity(double x, double y) const {
    const double eps = 1e-12;  // узлы, лежащие на границе квадрата, относим к нему
    // Точка внутри (или на границе) квадрата — omega0, иначе 0.
    return (x >= x0 - eps && x <= x1 + eps && y >= y0 - eps && y <= y1 + eps) ? omega0 : 0.0;
}

// overlap — какая доля отрезка [c - h/2, c + h/2] (ячейки вокруг узла c) лежит внутри [lo, hi].
// Используется для усреднения omega по ячейке.
static double overlap(double c, double h, double lo, double hi) {
    // Длина пересечения (не меньше 0), делённая на длину ячейки h.
    return std::max(0.0, std::min(c + 0.5 * h, hi) - std::max(c - 0.5 * h, lo)) / h;
}

// PoissonProblem::nodeVorticity — правая часть схемы в узле (i, j): либо omega в самом узле,
// либо (при averageVorticity) среднее omega по ячейке узла = omega0 * доля_x * доля_y.
double PoissonProblem::nodeVorticity(int i, int j) const {
    // Координаты узла.
    const double x = i * hx(), y = j * hy();
    // Узловой вариант.
    if (!averageVorticity) return vorticity(x, y);
    // Усреднённый вариант.
    return omega0 * overlap(x, hx(), x0, x1) * overlap(y, hy(), y0, y1);
}

// toString — имя метода для печати и имён файлов.
std::string toString(IterMethod m) {
    switch (m) {
        case IterMethod::Jacobi: return "Jacobi";
        case IterMethod::GaussSeidel: return "Gauss-Seidel";
        case IterMethod::SOR: return "SOR";
    }
    // Некорректный enum.
    return "?";
}

// vorticityGrid — заранее вычисляет правую часть во всех узлах сетки (чтобы не считать её на каждой итерации).
static Grid vorticityGrid(const PoissonProblem& p) {
    Grid w(p.Nx, p.Ny);
    for (int j = 0; j <= p.Ny; ++j)
        for (int i = 0; i <= p.Nx; ++i) w(i, j) = p.nodeVorticity(i, j);
    return w;
}

// residualInf — максимум невязки разностного уравнения |-omega - Laplace_h psi| по внутренним узлам.
double residualInf(const PoissonProblem& p, const Grid& psi) {
    // Коэффициенты 1/hx^2 и 1/hy^2.
    const double ax = 1.0 / (p.hx() * p.hx()), ay = 1.0 / (p.hy() * p.hy());
    // Текущий максимум.
    double r = 0.0;
    // По внутренним узлам:
    for (int j = 1; j < p.Ny; ++j)
        for (int i = 1; i < p.Nx; ++i) {
            // пятиточечный лапласиан,
            const double lap = ax * (psi(i - 1, j) - 2.0 * psi(i, j) + psi(i + 1, j)) +
                               ay * (psi(i, j - 1) - 2.0 * psi(i, j) + psi(i, j + 1));
            // невязка уравнения Laplace psi = -omega.
            r = std::max(r, std::fabs(-p.nodeVorticity(i, j) - lap));
        }
    return r;
}

// solvePoisson — итерационное решение пятиточечной схемы методом m (Якоби / Зейдель / SOR) без явного
// построения матрицы. Останавливается, когда ||psi^(k+1) - psi^(k)||_inf < tol или k = maxIter.
// omegaSor <= 0 — использовать оптимальный omega; recordResidual — сохранять историю невязки.
PoissonResult solvePoisson(const PoissonProblem& p, IterMethod m, double tol, int maxIter, double omegaSor,
                           bool recordResidual) {
    // Коэффициенты 1/hx^2 и 1/hy^2.
    const double ax = 1.0 / (p.hx() * p.hx()), ay = 1.0 / (p.hy() * p.hy());
    // Диагональный элемент схемы 2/hx^2 + 2/hy^2.
    const double diag = 2.0 * (ax + ay);
    // Правая часть во всех узлах.
    const Grid w = vorticityGrid(p);
    // Параметр релаксации: для SOR — заданный или оптимальный, для остальных — 1.
    const double relax = (m == IterMethod::SOR) ? (omegaSor > 0.0 ? omegaSor : optimalOmega(p)) : 1.0;

    // Результат.
    PoissonResult r;
    r.psi = Grid(p.Nx, p.Ny);  // начальное приближение 0, граничные значения 0
    // Второй буфер для Якоби.
    Grid next = r.psi;
    // Короткое имя для текущего решения.
    Grid& psi = r.psi;
    // Невязка начального приближения.
    if (recordResidual) r.residualHistory.push_back(residualInf(p, psi));

    // Итерации.
    for (int k = 1; k <= maxIter; ++k) {
        // max |psi^(k+1) - psi^(k)|.
        double diff = 0.0;
        if (m == IterMethod::Jacobi) {
            // Все узлы по значениям предыдущей итерации (58).
            for (int j = 1; j < p.Ny; ++j)
                for (int i = 1; i < p.Nx; ++i) {
                    // psi_ij = (ax (лево + право) + ay (низ + верх) + omega_ij) / diag.
                    const double val = (ax * (psi(i - 1, j) + psi(i + 1, j)) + ay * (psi(i, j - 1) + psi(i, j + 1)) +
                                        w(i, j)) / diag;
                    // Обновляем максимум изменения.
                    diff = std::max(diff, std::fabs(val - psi(i, j)));
                    // Пишем в другой буфер (старые значения ещё нужны соседям).
                    next(i, j) = val;
                }
            // Меняем буферы местами (без копирования).
            std::swap(psi.v, next.v);
        } else {
            // Гаусс-Зейдель / SOR: обновление на месте, лексикографический порядок (61), (66).
            for (int j = 1; j < p.Ny; ++j)
                for (int i = 1; i < p.Nx; ++i) {
                    // Значение по Зейделю (левый и нижний соседи уже обновлены).
                    const double gs = (ax * (psi(i - 1, j) + psi(i + 1, j)) + ay * (psi(i, j - 1) + psi(i, j + 1)) +
                                       w(i, j)) / diag;
                    // Релаксация (при relax = 1 — чистый Зейдель).
                    const double val = (1.0 - relax) * psi(i, j) + relax * gs;
                    // Максимум изменения.
                    diff = std::max(diff, std::fabs(val - psi(i, j)));
                    // Записываем сразу.
                    psi(i, j) = val;
                }
        }
        // История изменений.
        r.diffHistory.push_back(diff);
        // История невязки (если нужна — это дорого, O(N^2) на итерацию).
        if (recordResidual) r.residualHistory.push_back(residualInf(p, psi));
        // Число сделанных итераций.
        r.iterations = k;
        // Критерий остановки.
        if (diff < tol) {
            r.converged = true;
            break;
        }
    }
    return r;
}

// optimalOmega — оптимальный параметр SOR для пятиточечной схемы на прямоугольнике.
double optimalOmega(const PoissonProblem& p) {
    // Спектральный радиус Якоби для 5-точечной схемы на прямоугольнике:
    // rho = (ax cos(pi/Nx) + ay cos(pi/Ny)) / (ax + ay); omega_opt = 2 / (1 + sqrt(1 - rho^2))  (68)
    const double ax = 1.0 / (p.hx() * p.hx()), ay = 1.0 / (p.hy() * p.hy());
    const double rho = (ax * std::cos(M_PI / p.Nx) + ay * std::cos(M_PI / p.Ny)) / (ax + ay);
    return 2.0 / (1.0 + std::sqrt(1.0 - rho * rho));
}

// velocities — поле скоростей по функции тока: u = dpsi/dy, v = -dpsi/dx. Внутри — центральные разности,
// на границе — односторонние трёхточечные (2-й порядок).
void velocities(const PoissonProblem& p, const Grid& psi, Grid& u, Grid& v) {
    // Шаги сетки.
    const double hx = p.hx(), hy = p.hy();
    // Выделяем выходные сетки.
    u = Grid(p.Nx, p.Ny);
    v = Grid(p.Nx, p.Ny);
    // По всем узлам, включая граничные:
    for (int j = 0; j <= p.Ny; ++j)
        for (int i = 0; i <= p.Nx; ++i) {
            // dpsi/dy и dpsi/dx в узле.
            double dy = 0.0;
            double dx = 0.0;
            // dpsi/dy: нижняя граница — разность вперёд,
            if (j == 0) dy = (-3.0 * psi(i, 0) + 4.0 * psi(i, 1) - psi(i, 2)) / (2.0 * hy);
            // верхняя — назад,
            else if (j == p.Ny) dy = (3.0 * psi(i, j) - 4.0 * psi(i, j - 1) + psi(i, j - 2)) / (2.0 * hy);
            // внутри — центральная.
            else dy = (psi(i, j + 1) - psi(i, j - 1)) / (2.0 * hy);  // (6)
            // dpsi/dx: аналогично по x (левая граница, правая граница, внутри).
            if (i == 0) dx = (-3.0 * psi(0, j) + 4.0 * psi(1, j) - psi(2, j)) / (2.0 * hx);
            else if (i == p.Nx) dx = (3.0 * psi(i, j) - 4.0 * psi(i - 1, j) + psi(i - 2, j)) / (2.0 * hx);
            else dx = (psi(i + 1, j) - psi(i - 1, j)) / (2.0 * hx);
            // u = psi_y.
            u(i, j) = dy;
            // v = -psi_x.
            v(i, j) = -dx;
        }
}

// interpolate — билинейная интерполяция psi в произвольной точке (x, y) по четырём узлам ячейки.
double interpolate(const PoissonProblem& p, const Grid& psi, double x, double y) {
    // Координаты в единицах шага сетки, обрезанные к области.
    const double fx = std::clamp(x / p.hx(), 0.0, double(p.Nx)), fy = std::clamp(y / p.hy(), 0.0, double(p.Ny));
    // Индексы левого нижнего узла ячейки (не выходим за последнюю ячейку).
    const int i = std::min(int(fx), p.Nx - 1), j = std::min(int(fy), p.Ny - 1);
    // Относительное положение внутри ячейки (0..1).
    const double tx = fx - i, ty = fy - j;
    // Взвешенная сумма значений в четырёх углах ячейки.
    return (1 - tx) * (1 - ty) * psi(i, j) + tx * (1 - ty) * psi(i + 1, j) + (1 - tx) * ty * psi(i, j + 1) +
           tx * ty * psi(i + 1, j + 1);
}
