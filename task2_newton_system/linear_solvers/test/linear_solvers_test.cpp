// Тесты задания 3: прямые (Гаусс, прогонка, LU, Холецкий) и итерационные (Якоби, Зейдель, SOR)
// методы решения СЛАУ A x = b. Общая идея: задаём точное решение x_e, считаем b = A x_e,
// решаем систему и сравниваем найденный x с x_e. Фреймворк — GoogleTest (подключается CMake).
#include <gtest/gtest.h>

#include "linear_solvers.h"

#include <cmath>

// Цепочка пружин из лекции: K u = f с известным u_exact (f = K u_exact).
static Eigen::MatrixXd testChain(Eigen::Index n, Eigen::VectorXd& uExact, Eigen::VectorXd& f) {
    // n + 1 жёсткостей пружин,
    Eigen::VectorXd k(n + 1);
    // разные, в диапазоне [0.5, 1.5].
    for (Eigen::Index i = 0; i <= n; ++i) k(i) = 1.0 + 0.5 * std::sin(0.7 * static_cast<double>(i));
    // Трёхдиагональная симметричная положительно определённая матрица жёсткости.
    const Eigen::MatrixXd K = springChainMatrix(k);
    // Задаём точное решение
    uExact.resize(n);
    // u_i = cos(0.3 i) + 0.1 i.
    for (Eigen::Index i = 0; i < n; ++i)
        uExact(i) = std::cos(0.3 * static_cast<double>(i)) + 0.1 * static_cast<double>(i);
    // Правая часть, согласованная с точным решением.
    f = K * uExact;
    return K;
}

// Ошибка решения: max |a_i - b_i|.
static double maxError(const Eigen::VectorXd& a, const Eigen::VectorXd& b) { return (a - b).cwiseAbs().maxCoeff(); }

// Плотная несимметричная матрица с диагональным преобладанием.
static Eigen::MatrixXd denseMatrix(Eigen::Index n) {
    Eigen::MatrixXd A(n, n);
    // Все элементы — "псевдослучайные" значения из [-1, 1],
    for (Eigen::Index i = 0; i < n; ++i)
        for (Eigen::Index j = 0; j < n; ++j)
            A(i, j) = std::sin(1.0 + 3.0 * static_cast<double>(i) + 7.0 * static_cast<double>(j));
    // к диагонали прибавляем n — получаем строгое диагональное преобладание.
    for (Eigen::Index i = 0; i < n; ++i) A(i, i) += static_cast<double>(n);
    return A;
}

// Матрица 3x3 с нулём на месте a11 (нужен выбор главного элемента).
static Eigen::MatrixXd zeroPivotMatrix() {
    Eigen::MatrixXd A(3, 3);
    // Заполнение по строкам через comma-инициализатор Eigen.
    A << 0, 2, 1,
         1, 1, 1,
         2, 1, 0;
    return A;
}

// Проверяет: метод Гаусса точно решает систему цепочки пружин 30x30.
TEST(Gauss, SpringChain) {
    // u — точное решение, f — правая часть, x — найденное решение.
    Eigen::VectorXd u, f, x;
    // Строим систему.
    const Eigen::MatrixXd K = testChain(30, u, f);
    // Гаусс должен отработать без вырождения.
    ASSERT_TRUE(solveGauss(K, f, x));
    // Найденное решение совпадает с точным.
    EXPECT_NEAR(maxError(x, u), 0.0, 1e-10);
}

// Проверяет: выбор главного элемента — Гаусс решает систему с нулём на месте a11,
// а LU-разложение без перестановок на ней отказывает.
TEST(Gauss, NeedsPivoting) {
    // a11 = 0: без перестановки строк метод Гаусса невозможен.
    const Eigen::MatrixXd A = zeroPivotMatrix();
    // Точное решение.
    Eigen::VectorXd xe(3);
    xe << 1.0, -2.0, 3.0;
    Eigen::VectorXd x;
    // Гаусс с выбором главного элемента решает систему A x = A xe,
    ASSERT_TRUE(solveGauss(A, A * xe, x));
    // и находит xe.
    EXPECT_NEAR(maxError(x, xe), 0.0, 1e-12);
    // Копия A для разложения "на месте".
    Eigen::MatrixXd LU = A;
    EXPECT_FALSE(luDecompose(LU));  // Дулиттл без перестановок ломается на нулевом a11
}

// Проверяет: на вырожденной матрице Гаусс возвращает false, а не мусор.
TEST(Gauss, SingularMatrix) {
    // Вторая строка = 2 * первая -> det A = 0.
    Eigen::MatrixXd A(2, 2);
    A << 1, 2,
         2, 4;
    // Правая часть.
    Eigen::VectorXd b(2);
    b << 1.0, 2.0;
    Eigen::VectorXd x;
    // Метод должен сообщить о вырожденности.
    EXPECT_FALSE(solveGauss(A, b, x));
}

// Проверяет: прогонка (метод Томаса) на трёхдиагональной цепочке 50x50 даёт точное решение.
TEST(Thomas, MatchesGauss) {
    Eigen::VectorXd u, f, x;
    // Размер системы.
    const Eigen::Index n = 50;
    // Трёхдиагональная матрица и точное решение.
    const Eigen::MatrixXd K = testChain(n, u, f);
    // K u = f  <=>  a u_{i-1} - b u_i + c u_{i+1} = d с a = K(i,i-1), b = -K(i,i), c = K(i,i+1).
    Eigen::VectorXd a = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd b(n);
    Eigen::VectorXd c = Eigen::VectorXd::Zero(n);
    // Переводим матрицу в канонический вид прогонки:
    for (Eigen::Index i = 0; i < n; ++i) {
        // диагональ берём со знаком минус,
        b(i) = -K(i, i);
        // поддиагональ (кроме первой строки),
        if (i > 0) a(i) = K(i, i - 1);
        // наддиагональ (кроме последней строки).
        if (i + 1 < n) c(i) = K(i, i + 1);
    }
    // Прогонка отрабатывает без ошибок,
    ASSERT_TRUE(solveThomas(a, b, c, f, x));
    // и даёт точное решение.
    EXPECT_NEAR(maxError(x, u), 0.0, 1e-10);
}

// Проверяет: определитель трёхдиагональной матрицы, вычисляемый попутно с прогонкой (формула (18)).
TEST(Thomas, Determinant) {
    // Матрица tridiag(1, -4, 1) размера 3: det = -4*(16-1) - 1*(-4) = -56.
    Eigen::VectorXd a(3), b(3), c(3), d(3);
    a << 0, 1, 1;
    b << 4, 4, 4;
    c << 1, 1, 0;
    d << 1, 1, 1;
    Eigen::VectorXd x;
    // Сюда прогонка запишет определитель.
    double det = 0.0;
    // Прогонка с запросом определителя.
    ASSERT_TRUE(solveThomas(a, b, c, d, x, &det));
    // Определитель равен -56.
    EXPECT_NEAR(det, -56.0, 1e-12);
}

// Проверяет: LU-разложение плотной матрицы 20x20 — и решение системы, и само тождество L U = A.
TEST(LU, DenseMatrix) {
    const Eigen::Index n = 20;
    // Плотная матрица с диагональным преобладанием (разложение без перестановок существует).
    const Eigen::MatrixXd A = denseMatrix(n);
    // Точное решение x_i = 1 / (1 + i).
    Eigen::VectorXd xe(n);
    for (Eigen::Index i = 0; i < n; ++i) xe(i) = 1.0 / (1.0 + static_cast<double>(i));
    // Копия под разложение "на месте".
    Eigen::MatrixXd LU = A;
    // Разложение успешно.
    ASSERT_TRUE(luDecompose(LU));
    // Решение через LU совпадает с xe.
    EXPECT_NEAR(maxError(luSolve(LU, A * xe), xe), 0.0, 1e-12);

    // Проверка разложения: L * U == A.
    // L — единичная диагональ + нижний треугольник LU, U — верхний треугольник LU с диагональю.
    Eigen::MatrixXd L = Eigen::MatrixXd::Identity(n, n);
    Eigen::MatrixXd U = Eigen::MatrixXd::Zero(n, n);
    // Раскладываем упакованную LU по двум матрицам: ниже диагонали -> L, иначе -> U.
    for (Eigen::Index i = 0; i < n; ++i)
        for (Eigen::Index j = 0; j < n; ++j) {
            if (j < i) L(i, j) = LU(i, j);
            else U(i, j) = LU(i, j);
        }
    // Максимальное отличие L U от A.
    const double maxDiff = (L * U - A).cwiseAbs().maxCoeff();
    // L U совпадает с A.
    EXPECT_NEAR(maxDiff, 0.0, 1e-12);
}

// Проверяет: LU с перестановками (P A = L U) работает на матрице с нулевым a11, и одно разложение
// переиспользуется для нескольких правых частей.
TEST(LU, WithPivotingAndManyRightHandSides) {
    // Та же матрица с a11 = 0, что в Gauss.NeedsPivoting.
    const Eigen::MatrixXd A = zeroPivotMatrix();
    // Копия под разложение.
    Eigen::MatrixXd LU = A;
    // Вектор перестановки строк.
    std::vector<int> perm;
    // Разложение с выбором главного элемента успешно.
    ASSERT_TRUE(luDecomposePivot(LU, perm));
    // Три разных правых части, разложение одно:
    for (int k = 0; k < 3; ++k) {
        // своё точное решение для каждого k,
        Eigen::VectorXd xe(3);
        xe << 1.0 + k, -1.0 * k, 0.5 * k * k;
        // решение через готовое разложение совпадает с xe.
        EXPECT_NEAR(maxError(luSolvePivot(LU, perm, A * xe), xe), 0.0, 1e-12);
    }
}

// Проверяет: разложение Холецкого A = L L^T на симметричной положительно определённой цепочке пружин.
TEST(Cholesky, SpringChain) {
    Eigen::VectorXd u, f;
    // Матрица жёсткости (SPD); сразу кладём её в L, т.к. разложение делается на месте.
    Eigen::MatrixXd L = testChain(40, u, f);
    // Разложение существует.
    ASSERT_TRUE(choleskyDecompose(L));
    // Решение через L L^T совпадает с точным.
    EXPECT_NEAR(maxError(choleskySolve(L, f), u), 0.0, 1e-10);
}

// Проверяет: Холецкий отказывается раскладывать знаконеопределённую матрицу.
TEST(Cholesky, RejectsIndefinite) {
    Eigen::MatrixXd A(2, 2);
    A << 1, 2,
         2, 1;  // собственные числа 3 и -1
    // Под корнем получится отрицательное число -> false.
    EXPECT_FALSE(choleskyDecompose(A));
}

// Проверяет: Якоби, Зейдель и SOR сходятся на матрице с диагональным преобладанием к точному решению,
// и Зейдель требует не больше итераций, чем Якоби.
TEST(Iterative, JacobiGaussSeidelSor) {
    const Eigen::Index n = 20;
    // Плотная матрица с диагональным преобладанием.
    const Eigen::MatrixXd A = denseMatrix(n);
    // Достаточное условие сходимости q < 1 выполнено.
    ASSERT_TRUE(diagonalDominance(A) < 1.0);
    // Точное решение x_i = cos(i).
    Eigen::VectorXd xe(n);
    for (Eigen::Index i = 0; i < n; ++i) xe(i) = std::cos(static_cast<double>(i));
    // Правая часть.
    const Eigen::VectorXd b = A * xe;

    // Нулевые начальные приближения для трёх методов.
    Eigen::VectorXd x1 = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd x2 = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd x3 = Eigen::VectorXd::Zero(n);
    // Якоби, tol = 1e-12, не более 10000 итераций.
    const IterativeResult rJ = solveJacobi(A, b, x1, 1e-12, 10000);
    // Зейдель.
    const IterativeResult rGS = solveGaussSeidel(A, b, x2, 1e-12, 10000);
    // SOR с omega = 1.1.
    const IterativeResult rS = solveSOR(A, b, x3, 1.1, 1e-12, 10000);
    // Все три сошлись.
    ASSERT_TRUE(rJ.converged() && rGS.converged() && rS.converged());
    // Каждый нашёл точное решение.
    EXPECT_NEAR(maxError(x1, xe), 0.0, 1e-10);
    EXPECT_NEAR(maxError(x2, xe), 0.0, 1e-10);
    EXPECT_NEAR(maxError(x3, xe), 0.0, 1e-10);
    // Зейдель не медленнее Якоби.
    EXPECT_LE(rGS.iterations, rJ.iterations);
}

// Проверяет: на цепочке пружин SOR с оптимальным omega (через спектральный радиус Якоби)
// быстрее Зейделя, а Зейдель быстрее Якоби.
TEST(Iterative, SorWithOptimalOmegaIsFastestOnSpringChain) {
    Eigen::VectorXd u, f;
    // Система 40x40.
    const Eigen::MatrixXd K = testChain(40, u, f);
    // Спектральный радиус итерационной матрицы Якоби (степенной метод).
    const double rho = jacobiSpectralRadius(K);
    // rho < 1 — Якоби сходится.
    EXPECT_LT(rho, 1.0);
    // Оптимальный параметр SOR по формуле (68).
    const double omega = optimalSorOmega(rho);
    // Это верхняя релаксация: omega > 1.
    EXPECT_GT(omega, 1.0);

    // Нулевые начальные приближения.
    Eigen::VectorXd xJ = Eigen::VectorXd::Zero(u.size());
    Eigen::VectorXd xGS = Eigen::VectorXd::Zero(u.size());
    Eigen::VectorXd xS = Eigen::VectorXd::Zero(u.size());
    // Якоби (итераций может понадобиться очень много — лимит 200000).
    const IterativeResult rJ = solveJacobi(K, f, xJ, 1e-11, 200000);
    // Зейдель.
    const IterativeResult rGS = solveGaussSeidel(K, f, xGS, 1e-11, 200000);
    // SOR с оптимальным omega.
    const IterativeResult rS = solveSOR(K, f, xS, omega, 1e-11, 200000);
    // Все сошлись.
    ASSERT_TRUE(rJ.converged() && rGS.converged() && rS.converged());
    // Зейдель быстрее Якоби.
    EXPECT_LT(rGS.iterations, rJ.iterations);
    // SOR быстрее Зейделя.
    EXPECT_LT(rS.iterations, rGS.iterations);
    // Решение SOR близко к точному (допуск мягче: обусловленность хуже).
    EXPECT_NEAR(maxError(xS, u), 0.0, 1e-7);
}

// Проверяет: без диагонального преобладания (rho(B_J) > 1) Якоби расходится и сообщает об этом.
TEST(Iterative, JacobiDivergesWithoutDominance) {
    Eigen::MatrixXd A(2, 2);
    A << 1, 3,
         3, 1;  // rho(B_J) = 3
    // Нулевое начальное приближение.
    Eigen::VectorXd x = Eigen::VectorXd::Zero(2);
    // Правая часть.
    const Eigen::VectorXd b = Eigen::VectorXd::Ones(2);
    // За 100 итераций метод не должен "сойтись".
    EXPECT_FALSE(solveJacobi(A, b, x, 1e-10, 100).converged());
}
