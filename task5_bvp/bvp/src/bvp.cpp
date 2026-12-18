// Реализация задания 5: точное решение, метод конечных разностей + прогонка, численная производная
// и исследование сходимости на последовательности сеток.
#include "bvp.h"

#include <cmath>
#include <stdexcept>

#include "linear_solvers.h"

// phiExact — точное решение Phi(R) = R^3 - 24 ln R.
double phiExact(double R) { return R * R * R - 24.0 * std::log(R); }
// uExact — точная скорость U(R) = Phi'(R) = 3 R^2 - 24 / R.
double uExact(double R) { return 3.0 * R * R - 24.0 / R; }

// solveFiniteDifference — решает краевую задачу МКР 2-го порядка на сетке из N отрезков:
// строит трёхдиагональную систему для внутренних узлов, решает её прогонкой, затем считает U = Phi'.
BvpSolution solveFiniteDifference(int N, const BvpProblem& p) {
    // Нужно хотя бы 1 внутренний узел.
    if (N < 2) throw std::invalid_argument("N must be >= 2");
    // Шаг сетки.
    const double h = (p.b - p.a) / N;
    // Результат.
    BvpSolution s;
    // Узлы сетки R_i = a + i h, i = 0..N (LinSpaced: N + 1 равноотстоящих точек от a до b).
    s.R = Eigen::VectorXd::LinSpaced(N + 1, p.a, p.b);

    // Внутренний узел i:
    //   (Phi_{i-1} - 2 Phi_i + Phi_{i+1}) / h^2 + (Phi_{i+1} - Phi_{i-1}) / (2 h R_i) = alpha R_i.
    // Канонический вид прогонки: a_i x_{i-1} - b_i x_i + c_i x_{i+1} = d_i для x_i = Phi_i, i = 1..N-1.
    // Число неизвестных (внутренних узлов).
    const int n = N - 1;
    // Диагонали и правая часть.
    Eigen::VectorXd a(n), b(n), c(n), d(n);
    for (int k = 0; k < n; ++k) {
        // Координата узла (k-я неизвестная — это узел k + 1).
        const double R = s.R(k + 1);
        // Коэффициент при Phi_{i-1}.
        a(k) = 1.0 / (h * h) - 1.0 / (2.0 * h * R);
        // Коэффициент при Phi_i (со знаком минус по соглашению прогонки).
        b(k) = 2.0 / (h * h);
        // Коэффициент при Phi_{i+1}.
        c(k) = 1.0 / (h * h) + 1.0 / (2.0 * h * R);
        // Правая часть alpha R.
        d(k) = p.alpha * R;
    }
    // Краевые условия первого рода переносятся в правую часть.
    // Известное Phi_0 = phiA уходит в d первого уравнения,
    d(0) -= a(0) * p.phiA;
    // известное Phi_N = phiB — в d последнего.
    d(n - 1) -= c(n - 1) * p.phiB;
    // Эти коэффициенты больше не относятся к неизвестным — обнуляем.
    a(0) = 0.0;
    c(n - 1) = 0.0;

    // Решение во внутренних узлах.
    Eigen::VectorXd inner;
    // Прогонка (из задания 3).
    if (!solveThomas(a, b, c, d, inner)) throw std::runtime_error("Thomas algorithm failed");
    // Собираем полный вектор Phi: граничные значения + внутренние.
    s.phi.resize(N + 1);
    s.phi(0) = p.phiA;
    s.phi(N) = p.phiB;
    // Внутренние узлы 1..N-1 — подвектор длины n, начиная с индекса 1.
    s.phi.segment(1, n) = inner;
    // Скорость — численная производная Phi.
    s.U = differentiate(s.phi, h);
    return s;
}

// differentiate — производная 2-го порядка на равномерной сетке: центральная разность внутри,
// односторонние трёхточечные формулы на концах.
Eigen::VectorXd differentiate(const Eigen::VectorXd& f, double h) {
    // Число узлов.
    const Eigen::Index n = f.size();
    Eigen::VectorXd df(n);
    // Левый конец: (-3 f_0 + 4 f_1 - f_2) / 2h.
    df(0) = (-3.0 * f(0) + 4.0 * f(1) - f(2)) / (2.0 * h);
    // Внутренние узлы: (f_{i+1} - f_{i-1}) / 2h.
    for (Eigen::Index i = 1; i + 1 < n; ++i) df(i) = (f(i + 1) - f(i - 1)) / (2.0 * h);
    // Правый конец: (3 f_{n-1} - 4 f_{n-2} + f_{n-3}) / 2h.
    df(n - 1) = (3.0 * f(n - 1) - 4.0 * f(n - 2) + f(n - 3)) / (2.0 * h);
    return df;
}

// convergenceStudy — решает задачу на каждой сетке из Ns, считает максимальные ошибки Phi и U
// относительно точного решения и экспериментальный порядок p = log(E_prev / E) / log(h_prev / h).
std::vector<ConvergenceRow> convergenceStudy(const std::vector<int>& Ns, const BvpProblem& p) {
    // Строки таблицы.
    std::vector<ConvergenceRow> rows;
    // По всем сеткам:
    for (int N : Ns) {
        // численное решение,
        const BvpSolution s = solveFiniteDifference(N, p);
        // строка: N, h, ошибки и порядки (пока нули).
        ConvergenceRow r{N, (p.b - p.a) / N, 0.0, 0.0, 0.0, 0.0};
        // Максимальные ошибки по всем узлам.
        for (Eigen::Index i = 0; i < s.R.size(); ++i) {
            r.errPhi = std::max(r.errPhi, std::fabs(s.phi(i) - phiExact(s.R(i))));
            r.errU = std::max(r.errU, std::fabs(s.U(i) - uExact(s.R(i))));
        }
        // Порядок считается относительно предыдущей сетки (для первой строки остаётся 0).
        if (!rows.empty()) {
            // Предыдущая строка.
            const ConvergenceRow& prev = rows.back();
            // Во сколько раз уменьшился шаг.
            const double ratio = prev.h / r.h;
            // p = log(E(h_prev) / E(h)) / log(h_prev / h).
            r.orderPhi = std::log(prev.errPhi / r.errPhi) / std::log(ratio);
            r.orderU = std::log(prev.errU / r.errU) / std::log(ratio);
        }
        // Добавляем строку.
        rows.push_back(r);
    }
    return rows;
}
