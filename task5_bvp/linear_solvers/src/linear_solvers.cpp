// Реализация задания 3: прямые методы (Гаусс, прогонка, LU, LU с перестановками, Холецкий)
// и итерационные (Якоби, Зейдель, SOR) для СЛАУ A x = b, а также вспомогательные функции.
// Индексы имеют тип Eigen::Index (знаковое целое, как возвращают rows()/size()).
#include "linear_solvers.h"

#include <cmath>
#include <functional>
#include <iostream>

// Порог "нулевого" ведущего элемента (относительно нормы матрицы).
static const double kPivotEps = 1e-14;

// matrixNormInf — ||A||_inf: максимум по строкам суммы модулей элементов строки.
static double matrixNormInf(const Eigen::MatrixXd& A) {
    // |A| поэлементно -> суммы по строкам -> максимум.
    return A.cwiseAbs().rowwise().sum().maxCoeff();
}

// solveGauss — метод Гаусса с выбором главного элемента по столбцу. A и b передаются по значению
// (копии), поэтому исходные не портятся. Возвращает false, если матрица вырождена.
bool solveGauss(Eigen::MatrixXd A, Eigen::VectorXd b, Eigen::VectorXd& x) {
    // Размер системы.
    const Eigen::Index n = A.rows();
    // Масштаб матрицы — чтобы порог вырожденности был относительным.
    const double scale = std::max(matrixNormInf(A), 1e-300);

    // 1. Прямой ход с выбором главного элемента по столбцу.
    for (Eigen::Index k = 0; k + 1 < n; ++k) {
        // Ищем строку с максимальным |A(m, k)| среди m >= k.
        Eigen::Index pivot = k;
        for (Eigen::Index m = k + 1; m < n; ++m)
            if (std::fabs(A(m, k)) > std::fabs(A(pivot, k))) pivot = m;
        // Весь столбец ниже диагонали почти нулевой — матрица вырождена.
        if (std::fabs(A(pivot, k)) < kPivotEps * scale) return false;
        // Ставим главную строку на место k (и в матрице, и в правой части).
        if (pivot != k) A.row(k).swap(A.row(pivot));
        std::swap(b(k), b(pivot));

        // Исключаем x_k из всех строк ниже k.
        for (Eigen::Index m = k + 1; m < n; ++m) {
            // Множитель строки m.
            const double c = A(m, k) / A(k, k);
            // Строка m -= c * строка k (только правее столбца k).
            for (Eigen::Index l = k + 1; l < n; ++l) A(m, l) -= c * A(k, l);
            // То же для правой части.
            b(m) -= c * b(k);
            A(m, k) = c;  // множитель хранится на месте нуля
        }
    }
    // Последний диагональный элемент тоже не должен быть нулём.
    if (std::fabs(A(n - 1, n - 1)) < kPivotEps * scale) return false;

    // 2. Обратный ход (7).
    // Обнуляем и задаём размер решения.
    x = Eigen::VectorXd::Zero(n);
    // Идём снизу вверх (kk = n-1, ..., 0).
    for (Eigen::Index kk = n - 1; kk >= 0; --kk) {
        // sum = sum_{l > kk} A(kk, l) x_l — уже найденные неизвестные.
        double sum = 0.0;
        for (Eigen::Index l = kk + 1; l < n; ++l) sum += A(kk, l) * x(l);
        // x_kk = (b_kk - sum) / A(kk, kk).
        x(kk) = (b(kk) - sum) / A(kk, kk);
    }
    return true;
}

// solveThomas — метод прогонки для трёхдиагональной системы a_i x_{i-1} - b_i x_i + c_i x_{i+1} = d_i.
// Сложность O(n). Если det != nullptr, попутно вычисляет определитель матрицы (формула (18)).
bool solveThomas(const Eigen::VectorXd& a, const Eigen::VectorXd& b, const Eigen::VectorXd& c,
                 const Eigen::VectorXd& d, Eigen::VectorXd& x, double* det) {
    // Размер системы.
    const Eigen::Index n = b.size();
    // Прогоночные коэффициенты xi и eta (индексы 0..n, xi_0 = eta_0 = 0).
    Eigen::VectorXd xi = Eigen::VectorXd::Zero(n + 1);
    Eigen::VectorXd eta = Eigen::VectorXd::Zero(n + 1);
    // Произведение знаменателей — для определителя.
    double prod = 1.0;

    // Прямой ход (16): x_i = xi_{i+1} x_{i+1} + eta_{i+1}.
    for (Eigen::Index i = 0; i < n; ++i) {
        // Знаменатель b_i - a_i xi_i.
        const double denom = b(i) - a(i) * xi(i);
        // Нулевой знаменатель — прогонка неустойчива/невозможна.
        if (std::fabs(denom) < kPivotEps) {
            std::cerr << "Thomas: division by zero in forward sweep (instability)\n";
            return false;
        }
        // xi_{i+1} = c_i / denom.
        xi(i + 1) = c(i) / denom;
        // eta_{i+1} = (a_i eta_i - d_i) / denom.
        eta(i + 1) = (a(i) * eta(i) - d(i)) / denom;
        // Копим произведение знаменателей.
        prod *= denom;
    }
    // Матрица имеет диагональ -b_i, поэтому знак определителя (-1)^n.
    if (det) *det = (n % 2 == 0 ? 1.0 : -1.0) * prod;

    // Обратный ход.
    x = Eigen::VectorXd::Zero(n);
    // Последняя неизвестная (c_{n-1} = 0, поэтому x_{n-1} = eta_n).
    x(n - 1) = eta(n);
    // Остальные — снизу вверх по формуле x_i = xi_{i+1} x_{i+1} + eta_{i+1}.
    for (Eigen::Index i = n - 2; i >= 0; --i) x(i) = xi(i + 1) * x(i + 1) + eta(i + 1);
    return true;
}

// luDecompose — LU-разложение Дулиттла (l_ii = 1) без перестановок, "на месте":
// U записывается в верхний треугольник A (с диагональю), L — в нижний (без диагонали).
bool luDecompose(Eigen::MatrixXd& A) {
    // Размер.
    const Eigen::Index n = A.rows();
    // По очереди для каждого j: сначала строка j матрицы U, затем столбец j матрицы L.
    for (Eigen::Index j = 0; j < n; ++j) {
        // u_jk = a_jk - sum_{m<j} l_jm u_mk  (33)
        for (Eigen::Index k = j; k < n; ++k) {
            double sum = 0.0;
            for (Eigen::Index m = 0; m < j; ++m) sum += A(j, m) * A(m, k);
            A(j, k) -= sum;
        }
        // Нулевой диагональный элемент U — без перестановок дальше нельзя.
        if (std::fabs(A(j, j)) < kPivotEps) {
            std::cerr << "LU: zero pivot at (" << j << "," << j << ")\n";
            return false;
        }
        // l_ij = (a_ij - sum_{m<j} l_im u_mj) / u_jj  (34)
        for (Eigen::Index i = j + 1; i < n; ++i) {
            double sum = 0.0;
            for (Eigen::Index m = 0; m < j; ++m) sum += A(i, m) * A(m, j);
            A(i, j) = (A(i, j) - sum) / A(j, j);
        }
    }
    return true;
}

// luSolve — решение A x = b по готовому LU-разложению: сначала L y = b (прямая подстановка),
// затем U x = y (обратная подстановка).
Eigen::VectorXd luSolve(const Eigen::MatrixXd& LU, const Eigen::VectorXd& b) {
    // Размер.
    const Eigen::Index n = LU.rows();
    // Промежуточный вектор y и решение x.
    Eigen::VectorXd y(n);
    Eigen::VectorXd x(n);
    for (Eigen::Index i = 0; i < n; ++i) {  // L y = b, l_ii = 1
        // y_i = b_i - sum_{k<i} l_ik y_k.
        double s = b(i);
        for (Eigen::Index k = 0; k < i; ++k) s -= LU(i, k) * y(k);
        y(i) = s;
    }
    for (Eigen::Index i = n - 1; i >= 0; --i) {  // U x = y
        // x_i = (y_i - sum_{k>i} u_ik x_k) / u_ii.
        double s = y(i);
        for (Eigen::Index k = i + 1; k < n; ++k) s -= LU(i, k) * x(k);
        x(i) = s / LU(i, i);
    }
    return x;
}

// luDecomposePivot — LU-разложение с выбором главного элемента по столбцу: P A = L U.
// perm[i] — номер исходной строки, оказавшейся на месте i. Возвращает false при вырожденности.
bool luDecomposePivot(Eigen::MatrixXd& A, std::vector<int>& perm) {
    // Размер.
    const Eigen::Index n = A.rows();
    // Начальная перестановка — тождественная.
    perm.resize(static_cast<std::size_t>(n));
    for (Eigen::Index i = 0; i < n; ++i) perm[static_cast<std::size_t>(i)] = static_cast<int>(i);
    // Масштаб для порога вырожденности.
    const double scale = std::max(matrixNormInf(A), 1e-300);
    // Шаги исключения.
    for (Eigen::Index k = 0; k < n; ++k) {
        // Ищем главный элемент в столбце k.
        Eigen::Index pivot = k;
        for (Eigen::Index m = k + 1; m < n; ++m)
            if (std::fabs(A(m, k)) > std::fabs(A(pivot, k))) pivot = m;
        // Вырождена.
        if (std::fabs(A(pivot, k)) < kPivotEps * scale) return false;
        // Переставляем строки и запоминаем перестановку.
        if (pivot != k) A.row(k).swap(A.row(pivot));
        std::swap(perm[static_cast<std::size_t>(k)], perm[static_cast<std::size_t>(pivot)]);
        // Исключение под диагональю.
        for (Eigen::Index m = k + 1; m < n; ++m) {
            // Множитель l_mk.
            const double c = A(m, k) / A(k, k);
            // Храним его на месте обнуляемого элемента.
            A(m, k) = c;
            // Строка m -= c * строка k.
            for (Eigen::Index l = k + 1; l < n; ++l) A(m, l) -= c * A(k, l);
        }
    }
    return true;
}

// luSolvePivot — решение по разложению P A = L U: переставляем b согласно perm и решаем L U x = P b.
Eigen::VectorXd luSolvePivot(const Eigen::MatrixXd& LU, const std::vector<int>& perm, const Eigen::VectorXd& b) {
    // pb = P b.
    Eigen::VectorXd pb(b.size());
    for (Eigen::Index i = 0; i < b.size(); ++i) pb(i) = b(perm[static_cast<std::size_t>(i)]);
    // Обычное решение через LU.
    return luSolve(LU, pb);
}

// choleskyDecompose — разложение Холецкого A = L L^T (A симметрична и положительно определена).
// L записывается в нижний треугольник A. Возвращает false, если A не положительно определена.
bool choleskyDecompose(Eigen::MatrixXd& A) {
    // Размер.
    const Eigen::Index n = A.rows();
    // По столбцам.
    for (Eigen::Index j = 0; j < n; ++j) {
        // sum_{k<j} l_jk^2.
        double sum = 0.0;
        for (Eigen::Index k = 0; k < j; ++k) sum += A(j, k) * A(j, k);
        // То, из чего берётся корень для l_jj.
        const double val = A(j, j) - sum;
        // Отрицательное или ноль — матрица не положительно определена.
        if (val <= 0.0) {
            std::cerr << "Cholesky: matrix is not positive definite\n";
            return false;
        }
        // l_jj = sqrt(a_jj - sum l_jk^2).
        A(j, j) = std::sqrt(val);
        // Элементы столбца j ниже диагонали:
        for (Eigen::Index i = j + 1; i < n; ++i) {
            // sum_{k<j} l_ik l_jk,
            sum = 0.0;
            for (Eigen::Index k = 0; k < j; ++k) sum += A(i, k) * A(j, k);
            // l_ij = (a_ij - sum) / l_jj.
            A(i, j) = (A(i, j) - sum) / A(j, j);
        }
    }
    return true;
}

// choleskySolve — решение A x = b по разложению L L^T: L y = b, затем L^T x = y.
Eigen::VectorXd choleskySolve(const Eigen::MatrixXd& L, const Eigen::VectorXd& b) {
    // Размер.
    const Eigen::Index n = L.rows();
    // Промежуточный y и решение x.
    Eigen::VectorXd y(n);
    Eigen::VectorXd x(n);
    for (Eigen::Index i = 0; i < n; ++i) {  // L y = b
        // y_i = (b_i - sum_{k<i} l_ik y_k) / l_ii.
        double s = b(i);
        for (Eigen::Index k = 0; k < i; ++k) s -= L(i, k) * y(k);
        y(i) = s / L(i, i);
    }
    for (Eigen::Index i = n - 1; i >= 0; --i) {  // L^T x = y
        // (L^T)_ik = L(k, i).
        double s = y(i);
        for (Eigen::Index k = i + 1; k < n; ++k) s -= L(k, i) * x(k);
        x(i) = s / L(i, i);
    }
    return x;
}

// solveJacobi — метод Якоби: x_i^{new} = (b_i - sum_{j != i} a_ij x_j^{old}) / a_ii.
// Все компоненты считаются по старому вектору. Остановка: ||x^{new} - x^{old}||_inf < tol.
IterativeResult solveJacobi(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, Eigen::VectorXd& x,
                            double tol, int maxIter) {
    // Размер.
    const Eigen::Index n = A.rows();
    // Результат.
    IterativeResult r;
    // Буфер для нового приближения.
    Eigen::VectorXd xNew(n);
    // Итерации.
    for (int iter = 0; iter < maxIter; ++iter) {
        // Новое значение каждой компоненты:
        for (Eigen::Index i = 0; i < n; ++i) {
            // сумма недиагональных членов по старому x,
            double sum = 0.0;
            for (Eigen::Index j = 0; j < n; ++j)
                if (j != i) sum += A(i, j) * x(j);
            // делим на диагональ.
            xNew(i) = (b(i) - sum) / A(i, i);
        }
        // Норма изменения ||xNew - x||_inf.
        const double diff = (xNew - x).cwiseAbs().maxCoeff();
        // x <- xNew (обмен содержимого без копирования).
        x.swap(xNew);
        // Запоминаем изменение и историю.
        r.lastDiff = diff;
        r.diffHistory.push_back(diff);
        // Критерий остановки.
        if (diff < tol) {
            r.iterations = iter + 1;
            return r;
        }
    }
    // Не сошлось: по соглашению iterations = -1.
    r.iterations = -1;
    return r;
}

// solveSOR — метод верхней релаксации: шаг Зейделя (используются уже обновлённые компоненты),
// затем x_i = (1 - omega) x_i + omega x_i^{Seidel}. При omega = 1 — обычный Зейдель.
IterativeResult solveSOR(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, Eigen::VectorXd& x, double omega,
                         double tol, int maxIter) {
    // Вне (0, 2) SOR заведомо расходится — предупреждаем.
    if (omega <= 0.0 || omega >= 2.0)
        std::cerr << "Warning: omega should be in (0, 2) for convergence!\n";
    // Размер.
    const Eigen::Index n = A.rows();
    // Результат.
    IterativeResult r;
    // Итерации.
    for (int iter = 0; iter < maxIter; ++iter) {
        // Норма изменения за итерацию.
        double diff = 0.0;
        // Обновляем компоненты по очереди, на месте:
        for (Eigen::Index i = 0; i < n; ++i) {
            double sum = 0.0;
            for (Eigen::Index j = 0; j < n; ++j)
                if (j != i) sum += A(i, j) * x(j);  // x_j при j < i уже обновлены
            // Значение по Зейделю.
            const double xSeidel = (b(i) - sum) / A(i, i);
            // Релаксация.
            const double xNew = (1.0 - omega) * x(i) + omega * xSeidel;
            // Обновляем максимум изменения.
            diff = std::max(diff, std::fabs(xNew - x(i)));
            // Сразу записываем (это и отличает Зейдель от Якоби).
            x(i) = xNew;
        }
        // Запоминаем изменение и историю.
        r.lastDiff = diff;
        r.diffHistory.push_back(diff);
        // Критерий остановки.
        if (diff < tol) {
            r.iterations = iter + 1;
            return r;
        }
    }
    // Не сошлось.
    r.iterations = -1;
    return r;
}

// solveGaussSeidel — метод Зейделя = SOR с omega = 1.
IterativeResult solveGaussSeidel(const Eigen::MatrixXd& A, const Eigen::VectorXd& b, Eigen::VectorXd& x,
                                 double tol, int maxIter) {
    return solveSOR(A, b, x, 1.0, tol, maxIter);
}

// diagonalDominance — коэффициент q = max_i sum_{j != i} |a_ij| / |a_ii| (59).
// q < 1 — строгое диагональное преобладание (достаточное условие сходимости Якоби и Зейделя).
double diagonalDominance(const Eigen::MatrixXd& A) {
    double q = 0.0;
    // По строкам:
    for (Eigen::Index i = 0; i < A.rows(); ++i) {
        // сумма модулей недиагональных элементов = сумма модулей строки минус |a_ii|,
        const double s = A.row(i).cwiseAbs().sum() - std::fabs(A(i, i));
        // отношение к диагонали, берём максимум по строкам.
        q = std::max(q, s / std::fabs(A(i, i)));
    }
    return q;
}

// jacobiSpectralRadius — оценка спектрального радиуса rho(B_J) итерационной матрицы Якоби
// степенным методом (матрица B_J явно не строится — только её умножение на вектор).
double jacobiSpectralRadius(const Eigen::MatrixXd& A, int iterations) {
    // B_J = -D^{-1}(L + U). Для симметричных A спектр B_J вещественный и симметричный
    // относительно нуля, поэтому степенной метод применяем к B_J^2 и берём корень.
    // Диагональ матрицы A.
    const Eigen::VectorXd D = A.diagonal();
    // applyB(v) = B_J v = -(A v - D v) / D (поэлементно).
    std::function<Eigen::VectorXd(const Eigen::VectorXd&)> applyB = [&](const Eigen::VectorXd& v) {
        // (L + U) v = A v - D v.
        const Eigen::VectorXd offDiag = A * v - D.cwiseProduct(v);
        // -D^{-1} (L + U) v.
        return Eigen::VectorXd(-offDiag.cwiseQuotient(D));
    };
    // Начальный вектор — "почти единичный", чтобы иметь компоненту вдоль всех собственных векторов.
    Eigen::VectorXd v(A.rows());
    for (Eigen::Index i = 0; i < v.size(); ++i) v(i) = 1.0 + 0.1 * std::sin(1.0 + static_cast<double>(i));
    // Текущая оценка собственного числа B_J^2.
    double lambda = 0.0;
    // Степенной метод.
    for (int k = 0; k < iterations; ++k) {
        // w = B_J^2 v.
        const Eigen::VectorXd w = applyB(applyB(v));
        // ||w||.
        const double nw = w.norm();
        // B_J v = 0 — радиус нулевой.
        if (nw == 0.0) return 0.0;
        // Оценка |lambda_max(B_J^2)| = ||w|| / ||v||.
        lambda = nw / v.norm();
        // Нормируем вектор.
        v = w / nw;
    }
    // rho(B_J) = sqrt(rho(B_J^2)).
    return std::sqrt(lambda);
}

// optimalSorOmega — оптимальный параметр SOR (68): omega = 2 / (1 + sqrt(1 - rho_J^2)).
double optimalSorOmega(double rhoJacobi) {
    return 2.0 / (1.0 + std::sqrt(1.0 - rhoJacobi * rhoJacobi));
}

// springChainMatrix — матрица жёсткости цепочки пружин (4): n узлов между двумя стенками, n + 1 пружин.
// Трёхдиагональная: K_ii = k_i + k_{i+1}, K_{i,i-1} = -k_i, K_{i,i+1} = -k_{i+1}.
Eigen::MatrixXd springChainMatrix(const Eigen::VectorXd& k) {
    // Число узлов.
    const Eigen::Index n = k.size() - 1;
    // Нулевая матрица n x n.
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero(n, n);
    for (Eigen::Index i = 0; i < n; ++i) {
        // Диагональ: сумма жёсткостей двух соседних пружин.
        K(i, i) = k(i) + k(i + 1);
        // Связь с левым соседом.
        if (i > 0) K(i, i - 1) = -k(i);
        // Связь с правым соседом.
        if (i + 1 < n) K(i, i + 1) = -k(i + 1);
    }
    return K;
}
