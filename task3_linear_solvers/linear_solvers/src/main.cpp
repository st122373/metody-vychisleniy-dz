// =====================================================================================
// Задание 3 (тема 3). Методы решения СЛАУ на задаче о цепочке пружин K u = f.
// Эти решатели используются повторно в заданиях 2 (Гаусс, LU) и 5 (прогонка).
//
// Теория: Metody_Vychisleniy_Zanyatie_3__1__1.pdf
//            §1       Пример: цепочка пружин, матрица жёсткости (4) ...................... стр. 1-2
//            §2       Метод Гаусса с выбором главного элемента ........................ стр. 2-5
//            §3       Метод прогонки, устойчивость, определитель (18) ................. стр. 5-7
//            §4-5     Факторизация, LU-разложение (Дулиттл) ........................... стр. 8-11
//            §6       Метод квадратного корня (Холецкий) .............................. стр. 11-14
//            §7       Итерационные методы: канонический вид, сходимость ............... стр. 14-16
//            §8       Якоби, Гаусс-Зейдель, SOR (оптимальный omega (68)) .............. стр. 16-25
// =====================================================================================
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>

#include "linear_solvers.h"

// seconds — сколько секунд прошло с момента t0 (для замера времени работы методов).
static double seconds(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// compareMethods — решает систему цепочки пружин с жёсткостями k всеми 7 методами и печатает
// таблицу: число итераций, ошибка, невязка, время.
static void compareMethods(Eigen::Index n, const char* title, const Eigen::VectorXd& k) {
    // Матрица жёсткости.
    const Eigen::MatrixXd K = springChainMatrix(k);
    // Точное решение — полуволна синуса.
    Eigen::VectorXd uExact(n);
    for (Eigen::Index i = 0; i < n; ++i)
        uExact(i) = std::sin(M_PI * (static_cast<double>(i) + 1.0) / (static_cast<double>(n) + 1.0));
    // Правая часть f = K u*.
    const Eigen::VectorXd f = K * uExact;

    // Заголовок с коэффициентом диагонального преобладания q.
    std::printf("\n=== %s, n = %td, q = %.4f ===\n", title, n, diagonalDominance(K));
    // Шапка таблицы.
    std::printf("%-22s %10s %14s %14s %10s\n", "метод", "итераций", "||u - u*||inf", "||f - Ku||inf", "время, с");

    // report — печатает строку таблицы для метода name с решением u.
    // Ошибка ||u - u*||_inf и невязка ||f - K u||_inf считаются средствами Eigen.
    std::function<void(const char*, const Eigen::VectorXd&, int, double)> report =
        [&](const char* name, const Eigen::VectorXd& u, int iters, double t) {
        std::printf("%-22s %10d %14.3e %14.3e %10.4f\n", name, iters, (u - uExact).cwiseAbs().maxCoeff(),
                    (f - K * u).cwiseAbs().maxCoeff(), t);
    };

    // Вектор решения (переиспользуется всеми методами).
    Eigen::VectorXd u;
    // --- Гаусс ---
    // Засекаем время.
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    solveGauss(K, f, u);
    report("Гаусс (выбор гл. эл.)", u, 0, seconds(t0));

    // --- Прогонка ---
    t0 = std::chrono::steady_clock::now();
    // Диагонали в каноническом виде прогонки (a — под, b — минус главная, c — над).
    Eigen::VectorXd a = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd b(n);
    Eigen::VectorXd c = Eigen::VectorXd::Zero(n);
    for (Eigen::Index i = 0; i < n; ++i) {
        b(i) = -K(i, i);
        if (i > 0) a(i) = K(i, i - 1);
        if (i + 1 < n) c(i) = K(i, i + 1);
    }
    solveThomas(a, b, c, f, u);
    report("Прогонка", u, 0, seconds(t0));

    // --- LU ---
    t0 = std::chrono::steady_clock::now();
    // Копия под разложение на месте.
    Eigen::MatrixXd LU = K;
    luDecompose(LU);
    u = luSolve(LU, f);
    report("LU (Дулиттл)", u, 0, seconds(t0));

    // --- Холецкий ---
    t0 = std::chrono::steady_clock::now();
    Eigen::MatrixXd L = K;
    choleskyDecompose(L);
    u = choleskySolve(L, f);
    report("Холецкий", u, 0, seconds(t0));

    // Параметры итерационных методов: допуск и лимит итераций.
    const double tol = 1e-10;
    const int maxIter = 2000000;
    // --- Якоби (старт из нуля) ---
    t0 = std::chrono::steady_clock::now();
    u = Eigen::VectorXd::Zero(n);
    IterativeResult r = solveJacobi(K, f, u, tol, maxIter);
    report("Якоби", u, r.iterations, seconds(t0));

    // --- Зейдель ---
    t0 = std::chrono::steady_clock::now();
    u = Eigen::VectorXd::Zero(n);
    r = solveGaussSeidel(K, f, u, tol, maxIter);
    report("Гаусс-Зейдель", u, r.iterations, seconds(t0));

    // --- SOR с оптимальным omega ---
    // Спектральный радиус Якоби и оптимальный omega по нему.
    const double rho = jacobiSpectralRadius(K);
    const double omega = optimalSorOmega(rho);
    t0 = std::chrono::steady_clock::now();
    u = Eigen::VectorXd::Zero(n);
    r = solveSOR(K, f, u, omega, tol, maxIter);
    // Имя строки таблицы с указанием omega.
    char name[64] = "";
    std::snprintf(name, sizeof name, "SOR (w_opt = %.4f)", omega);
    report(name, u, r.iterations, seconds(t0));
    // Печать rho(B_J).
    std::printf("rho(B_J) = %.6f\n", rho);
}

// main — точка входа: сравнение методов на двух цепочках (одинаковые пружины и сильно разные).
int main() {
    // Число узлов.
    const Eigen::Index n = 100;
    // Случай 1: все жёсткости равны 1 (вектор из n + 1 единиц).
    compareMethods(n, "Одинаковые пружины k = 1", Eigen::VectorXd::Ones(n + 1));

    // Случай 2: каждая вторая пружина в 1000 раз жёстче.
    Eigen::VectorXd k = Eigen::VectorXd::Ones(n + 1);
    for (Eigen::Index i = 0; i <= n; i += 2) k(i) = 1e3;  // жёсткость отличается на 3 порядка
    compareMethods(n, "Чередующиеся пружины 1 / 1e3", k);

    // Вывод.
    std::printf("\nВывод: прогонка решает трёхдиагональную систему за O(n) и точнее всех; Гаусс/LU/Холецкий\n"
                "дают ту же точность за O(n^3). Итерационные методы требуют O(n^2) итераций на этой\n"
                "плохо обусловленной задаче (q = 1, нет строгого преобладания); Зейдель ~ в 2 раза быстрее\n"
                "Якоби, SOR с оптимальным w — на порядки быстрее. Остановка по ||dx|| < tol не гарантирует\n"
                "малую ошибку: у Якоби ошибка остаётся заметно больше tol. При разбросе жёсткостей\n"
                "1 : 1e3 rho(B_J) -> 1, Якоби и Зейдель не сходятся за 2e6 итераций (-1 в таблице),\n"
                "а прямые методы по-прежнему дают ошибку ~1e-12.\n");
    return 0;
}
