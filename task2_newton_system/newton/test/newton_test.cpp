// Тесты задания 1: скалярный метод Ньютона с глобализацией (демпфирование + бисекция).
// Каждый TEST — отдельная проверка; ASSERT_* при провале прерывает тест, EXPECT_* — только отмечает ошибку.
#include <gtest/gtest.h>

#include "newton.h"

#include <cmath>

// Общий допуск на найденный корень.
static const double kTol = 1e-9;

// 1. Уравнение Валлиса x^3 - 2x - 5 = 0 (классический тест Ньютона).
// Проверяет: базовый случай — метод сходится к известному корню и делает это быстро (<= 6 итераций),
// т.е. работает квадратичная сходимость.
TEST(Newton, WallisCubic) {
    // F(x) = x^3 - 2x - 5
    std::function<double(double)> F = [](double x) { return x * x * x - 2.0 * x - 5.0; };
    // F'(x) = 3x^2 - 2
    std::function<double(double)> dF = [](double x) { return 3.0 * x * x - 2.0; };
    // Запуск Ньютона из x0 = 2 с настройками по умолчанию.
    const NewtonResult r = newton(F, dF, 2.0);
    // Метод должен сообщить об успехе (иначе дальше проверять нечего).
    ASSERT_TRUE(r.converged());
    // Корень совпадает с эталонным значением до 1e-9.
    EXPECT_NEAR(r.x, 2.0945514815423265, kTol);
    // Хватило не более 6 итераций.
    EXPECT_LE(r.iterations, 6);
}

// 2. cos x = x, корень — число Дотти.
// Проверяет: сходимость на трансцендентном уравнении к известной константе 0.739085...
TEST(Newton, DottieNumber) {
    // F(x) = cos x - x
    std::function<double(double)> F = [](double x) { return std::cos(x) - x; };
    // F'(x) = -sin x - 1
    std::function<double(double)> dF = [](double x) { return -std::sin(x) - 1.0; };
    // Старт из x0 = 1.
    const NewtonResult r = newton(F, dF, 1.0);
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Найденный корень — число Дотти.
    EXPECT_NEAR(r.x, 0.7390851332151607, kTol);
}

// 3. Задача 1.2 лекции (маятник с внешним моментом): sin(theta) = M/(mgl) = 0.5 -> theta = pi/6.
// Проверяет: прикладная задача из лекции решается и даёт аналитический ответ pi/6.
TEST(Newton, PendulumWithExternalMoment) {
    // F(theta) = sin(theta) - 0.5
    std::function<double(double)> F = [](double t) { return std::sin(t) - 0.5; };
    // F'(theta) = cos(theta)
    std::function<double(double)> dF = [](double t) { return std::cos(t); };
    // Старт из theta0 = 1 рад.
    const NewtonResult r = newton(F, dF, 1.0);
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Угол равен pi/6.
    EXPECT_NEAR(r.x, M_PI / 6.0, kTol);
}

// 4. Нелинейная пружина k x + alpha x^3 = P, k = 1, alpha = 1, P = 10 -> x = 2.
// Проверяет: сходимость из далёкой начальной точки (x0 = 10 при корне 2).
TEST(Newton, NonlinearSpring) {
    // F(x) = x + x^3 - 10
    std::function<double(double)> F = [](double x) { return x + x * x * x - 10.0; };
    // F'(x) = 1 + 3x^2
    std::function<double(double)> dF = [](double x) { return 1.0 + 3.0 * x * x; };
    // Старт далеко от корня: x0 = 10.
    const NewtonResult r = newton(F, dF, 10.0);
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Перемещение пружины x = 2.
    EXPECT_NEAR(r.x, 2.0, kTol);
}

// 5. arctan(x) = 0 из x0 = 5: классический Ньютон расходится, глобализованный сходится.
// Проверяет: что глобализация (демпфирование шага) реально нужна и работает.
TEST(Newton, ArctanNeedsGlobalization) {
    // F(x) = arctan x, корень x = 0
    std::function<double(double)> F = [](double x) { return std::atan(x); };
    // F'(x) = 1 / (1 + x^2) — мала вдали от нуля, поэтому шаги Ньютона огромные
    std::function<double(double)> dF = [](double x) { return 1.0 / (1.0 + x * x); };

    // Настройки "классического" Ньютона:
    NewtonSettings plain;
    // отключаем демпфирование (backtracking),
    plain.useLineSearch = false;
    // и ограничиваем число итераций 20.
    plain.maxIter = 20;
    // Запускаем классический Ньютон из x0 = 5.
    const NewtonResult rPlain = newton(F, dF, 5.0, plain);
    // Он НЕ должен найти корень 0 (итерации разбегаются).
    EXPECT_FALSE(rPlain.converged() && std::fabs(rPlain.x) < 1e-6);

    // Теперь Ньютон с глобализацией по умолчанию из той же точки.
    const NewtonResult r = newton(F, dF, 5.0);
    // Он сходится,
    ASSERT_TRUE(r.converged());
    // к корню x = 0,
    EXPECT_NEAR(r.x, 0.0, kTol);
    // и при этом действительно были демпфированные шаги (lambda < 1).
    EXPECT_GT(r.dampedSteps, 0);
}

// 6. x^3 - 2x + 2 = 0 из x0 = 0: классический Ньютон зацикливается 0 -> 1 -> 0 -> ...
// Проверяет: что цикл классического метода разрывается глобализацией с изолирующим отрезком.
TEST(Newton, CycleBrokenByDamping) {
    // F(x) = x^3 - 2x + 2
    std::function<double(double)> F = [](double x) { return x * x * x - 2.0 * x + 2.0; };
    // F'(x) = 3x^2 - 2
    std::function<double(double)> dF = [](double x) { return 3.0 * x * x - 2.0; };

    // Классический Ньютон без демпфирования:
    NewtonSettings plain;
    // демпфирование выключено,
    plain.useLineSearch = false;
    // 50 итераций максимум.
    plain.maxIter = 50;
    // Из x0 = 0 он зацикливается и не сходится.
    EXPECT_FALSE(newton(F, dF, 0.0, plain).converged());

    // Глобализованный Ньютон с изолирующим отрезком:
    NewtonSettings s;
    // включаем отрезок [a, b],
    s.hasBracket = true;
    // a = -3 (F(-3) < 0),
    s.a = -3.0;
    // b = 3 (F(3) > 0) — смена знака, корень внутри.
    s.b = 3.0;
    // Запуск из той же "плохой" точки x0 = 0.
    const NewtonResult r = newton(F, dF, 0.0, s);
    // Теперь метод сходится,
    ASSERT_TRUE(r.converged());
    // к единственному вещественному корню.
    EXPECT_NEAR(r.x, -1.7692923542386314, kTol);
}

// 7. Нулевая производная в начальной точке: x^2 - 4 из x0 = 0 с отрезком [0, 5] -> бисекция.
// Проверяет: защиту от F'(x) = 0 — без отрезка метод сообщает о вырождении, с отрезком делает бисекцию.
TEST(Newton, ZeroDerivativeFallsBackToBisection) {
    // F(x) = x^2 - 4
    std::function<double(double)> F = [](double x) { return x * x - 4.0; };
    // F'(x) = 2x, в x0 = 0 равна нулю
    std::function<double(double)> dF = [](double x) { return 2.0 * x; };

    // Без отрезка: метод должен вернуть статус "вырожденная производная", а не упасть/поделить на 0.
    EXPECT_TRUE(newton(F, dF, 0.0).status == NewtonStatus::DegenerateDerivative);

    // С изолирующим отрезком:
    NewtonSettings s;
    // включаем отрезок,
    s.hasBracket = true;
    // a = -1 (F(-1) = -3 < 0),
    s.a = -1.0;
    // b = 5 (F(5) = 21 > 0).
    s.b = 5.0;
    // Запуск из той же точки x0 = 0.
    const NewtonResult r = newton(F, dF, 0.0, s);
    // Метод сходится,
    ASSERT_TRUE(r.converged());
    // к корню x = 2 (единственному на отрезке),
    EXPECT_NEAR(r.x, 2.0, kTol);
    // и при этом использовалась бисекция.
    EXPECT_GT(r.bisectionSteps, 0);
}

// 8. e^x = 2, численная производная.
// Проверяет: перегрузку newton без dF — производная считается центральной разностью.
TEST(Newton, NumericalDerivative) {
    // F(x) = e^x - 2, производную не передаём.
    std::function<double(double)> F = [](double x) { return std::exp(x) - 2.0; };
    // Запуск из x0 = 3 с численной производной.
    const NewtonResult r = newton(F, 3.0);
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Корень равен ln 2.
    EXPECT_NEAR(r.x, std::log(2.0), 1e-9);
}

// 9. Кратный корень (x - 1)^3 e^x: линейная сходимость, но корень всё равно найден.
// Проверяет: на корне кратности 3 метод сходится, но медленно (линейно), что видно по числу итераций.
TEST(Newton, MultipleRoot) {
    // F(x) = (x - 1)^3 e^x — корень x = 1 кратности 3
    std::function<double(double)> F = [](double x) { return std::pow(x - 1.0, 3) * std::exp(x); };
    // F'(x) = e^x (3(x - 1)^2 + (x - 1)^3)
    std::function<double(double)> dF = [](double x) {
        return std::exp(x) * (3.0 * std::pow(x - 1.0, 2) + std::pow(x - 1.0, 3));
    };
    // Настройки:
    NewtonSettings s;
    // f-критерий практически отключён (|F| около корня убывает как e^3, сработал бы слишком рано),
    s.ftol = 1e-30;
    // итераций нужно много.
    s.maxIter = 200;
    // Старт из x0 = 2.
    const NewtonResult r = newton(F, dF, 2.0, s);
    // Метод сошёлся.
    ASSERT_TRUE(r.converged());
    // Корень найден с точностью 1e-6 (для кратного корня точнее не получить).
    EXPECT_NEAR(r.x, 1.0, 1e-6);
    // Итераций больше 15 — признак линейной, а не квадратичной сходимости.
    EXPECT_GT(r.iterations, 15);  // сходимость линейная, а не квадратичная
}

// 10. Уравнение без корней x^2 + 1 = 0: метод не должен сообщать об успехе.
// Проверяет: отсутствие ложного "сошлось", когда корня нет.
TEST(Newton, NoRealRoot) {
    // F(x) = x^2 + 1 > 0 всюду
    std::function<double(double)> F = [](double x) { return x * x + 1.0; };
    // F'(x) = 2x
    std::function<double(double)> dF = [](double x) { return 2.0 * x; };
    // Из x0 = 0.5 метод не должен вернуть converged.
    EXPECT_FALSE(newton(F, dF, 0.5).converged());
}

// 11. Неверный изолирующий отрезок.
// Проверяет: если на [a, b] нет смены знака F, метод сразу возвращает InvalidBracket.
TEST(Newton, InvalidBracket) {
    // F(x) = x^2 + 1: F(-1) = F(1) = 2, знак не меняется.
    std::function<double(double)> F = [](double x) { return x * x + 1.0; };
    // Настройки с отрезком:
    NewtonSettings s;
    // включаем отрезок,
    s.hasBracket = true;
    // a = -1,
    s.a = -1.0;
    // b = 1.
    s.b = 1.0;
    // Ожидаем статус "неверный отрезок" (используется вариант с численной производной).
    EXPECT_TRUE(newton(F, 0.0, s).status == NewtonStatus::InvalidBracket);
}

// 12. Изоляция корней sin(x) на [0.5, 10] даёт 3 отрезка вокруг pi, 2pi, 3pi.
// Проверяет: функцию isolateRoots и последующее уточнение каждого корня Ньютоном на своём отрезке.
TEST(Newton, RootIsolationAndRefinement) {
    // F(x) = sin x
    std::function<double(double)> F = [](double x) { return std::sin(x); };
    // F'(x) = cos x
    std::function<double(double)> dF = [](double x) { return std::cos(x); };
    // Делим [0.5, 10] на 100 частей и ищем отрезки со сменой знака.
    const std::vector<Interval> intervals = isolateRoots(F, 0.5, 10.0, 100);
    // Таких отрезков ровно 3 (корни pi, 2pi, 3pi).
    ASSERT_EQ(intervals.size(), std::size_t(3));
    // Для каждого отрезка:
    for (std::size_t k = 0; k < intervals.size(); ++k) {
        // настройки с этим отрезком,
        NewtonSettings s;
        s.hasBracket = true;
        s.a = intervals[k].a;
        s.b = intervals[k].b;
        // старт из середины отрезка,
        const NewtonResult r = newton(F, dF, 0.5 * (s.a + s.b), s);
        // метод сходится,
        ASSERT_TRUE(r.converged());
        // к корню (k + 1) * pi.
        EXPECT_NEAR(r.x, (k + 1) * M_PI, kTol);
    }
}

// 13. Квадратичная сходимость: |e_{i+1}| / |e_i|^2 -> |F''| / (2|F'|) для x^2 - 2.
// Проверяет теорию: отношение ошибок соседних итераций стремится к константе F''/(2F') = 1/(2 sqrt 2).
TEST(Newton, QuadraticConvergenceRate) {
    // F(x) = x^2 - 2
    std::function<double(double)> F = [](double x) { return x * x - 2.0; };
    // F'(x) = 2x
    std::function<double(double)> dF = [](double x) { return 2.0 * x; };
    // Точный корень sqrt 2.
    const double root = std::sqrt(2.0);
    // Начальное приближение x0 = 1.
    double x = 1.0;
    // Начальная ошибка e0 = |x0 - root|.
    double e0 = std::fabs(x - root);
    // Сюда запишем последнее отношение e_{i+1} / e_i^2.
    double ratio = 0.0;
    // Делаем 3 шага Ньютона вручную (дальше ошибка упрётся в машинную точность).
    for (int i = 0; i < 3; ++i) {
        // Шаг Ньютона: x = x - F/F'.
        x -= F(x) / dF(x);
        // Новая ошибка.
        const double e1 = std::fabs(x - root);
        // Отношение новой ошибки к квадрату старой.
        ratio = e1 / (e0 * e0);
        // Сдвигаем ошибки.
        e0 = e1;
    }
    // Отношение близко к теоретическому |F''| / (2|F'|) = 2 / (2 * 2 sqrt 2) = 1 / (2 sqrt 2).
    EXPECT_NEAR(ratio, 1.0 / (2.0 * root), 1e-3);
}

