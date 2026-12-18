// Тесты задания 4: падение/всплытие сферы в жидкости. Проверяются формула c_d(Re), правая часть ОДУ
// и её производная, порядок методов RK4 и неявного Эйлера, жёсткость задачи для шарика пинг-понга.
#include <gtest/gtest.h>

#include "sphere_fall.h"

#include <cmath>

// Проверяет: коэффициент сопротивления c_d(Re) на каждом участке формулы (2) и почти-непрерывность
// на границах участков.
TEST(Drag, RegimesAndBoundaries) {
    EXPECT_NEAR(dragCoefficient(0.5), 48.0, 1e-12);                       // Стокс
    EXPECT_NEAR(dragCoefficient(1.0), 24.0, 1e-12);                       // граница Re = 1 (Стокс)
    EXPECT_NEAR(dragCoefficient(1.0 + 1e-12), 24.0, 1e-9);                // непрерывность при Re = 1
    // Промежуточный режим: c_d = 24 / Re^0.646.
    EXPECT_NEAR(dragCoefficient(100.0), 24.0 / std::pow(100.0, 0.646), 1e-12);
    EXPECT_NEAR(dragCoefficient(400.0), 0.5, 1e-12);                      // Re = 400 -> 0.5
    EXPECT_NEAR(dragCoefficient(399.999), 0.5, 2e-3);                     // почти непрерывно
    // Ньютоновский режим: c_d = 0.5 (постоянный).
    EXPECT_NEAR(dragCoefficient(1e5), 0.5, 1e-12);
    EXPECT_NEAR(dragCoefficient(3e5), 0.000366 * std::pow(3e5, 0.4275), 1e-12);  // кризис сопротивления
    // В кризисе сопротивление резко падает.
    EXPECT_LT(dragCoefficient(3e5), 0.1);
    // Закритический режим: c_d = 0.18.
    EXPECT_NEAR(dragCoefficient(2e6), 0.18, 1e-12);
}

// Проверяет: при v = 0 сопротивления нет, ускорение — только сила тяжести, Архимед и присоединённая масса;
// производная конечна (нет деления на 0); у пинг-понга ускорение направлено вверх.
TEST(Rhs, NoDragAtRest) {
    // Стальной шарик в воздухе.
    const SphereParams s = steelInAir();
    // Ожидаемое ускорение в покое: (1 - rhoF/rho) g / (1 + 0.5 rhoF/rho).
    const double expected = (1.0 - s.rhoF / s.rho) * s.g / (1.0 + 0.5 * s.rhoF / s.rho);
    // F(0) совпадает с формулой.
    EXPECT_NEAR(rhs(0.0, s), expected, 1e-14);
    // F'(0) — конечное число (не NaN/inf).
    EXPECT_TRUE(std::isfinite(rhsDerivative(0.0, s)));
    // Пинг-понг: тело легче воды, ускорение направлено вверх (v < 0).
    EXPECT_LT(rhs(0.0, pingPongInWater()), 0.0);
}

// Проверяет: аналитическая производная dF/dv совпадает с центральной разностью во всех режимах
// обтекания, для обоих тел и обоих направлений движения.
TEST(Rhs, DerivativeMatchesFiniteDifferences) {
    // Для обоих сценариев:
    for (const SphereParams& s : {steelInAir(), pingPongInWater()}) {
        // для чисел Рейнольдса из разных участков c_d(Re):
        for (double Re : {0.3, 20.0, 1000.0, 1e5}) {
            // для движения вниз и вверх:
            for (double sign : {1.0, -1.0}) {
                // скорость, соответствующая данному Re: v = Re nu / d.
                const double v = sign * Re * s.nu / s.d;
                // h не слишком мал: F ~ g, а F' может быть ~1e-4 — иначе доминирует округление.
                const double h = 1e-4 * std::fabs(v);
                // Центральная разность (F(v+h) - F(v-h)) / 2h.
                const double fd = (rhs(v + h, s) - rhs(v - h, s)) / (2.0 * h);
                // Совпадение с относительной точностью 1e-3.
                EXPECT_NEAR(rhsDerivative(v, s), fd, 1e-3 * std::fabs(fd));
            }
        }
    }
}

// Проверяет: сила сопротивления нечётна по скорости (меняет знак вместе с v).
TEST(Rhs, OddDragSymmetry) {
    // Сопротивление нечётно по v: F(v) + F(-v) = 2 F(0).
    const SphereParams s = steelInAir();
    // Проверяем для нескольких скоростей.
    for (double v : {1e-4, 0.3, 10.0, 40.0}) EXPECT_NEAR(rhs(v, s) + rhs(-v, s), 2.0 * rhs(0.0, s), 1e-12);
}

// Проверяет: экспериментальный порядок сходимости RK4 равен 4 (log2 отношения ошибок при h и h/2).
TEST(RK4, FourthOrderConvergence) {
    // Старт v0 = 5 м/с (Re ~ 3400): решение остаётся в режиме c_d = 0.5, где F гладкая.
    // При старте из v = 0 траектория пересекает изломы c_d(Re) (Re = 1, 400) и порядок падает.
    const SphereParams s = steelInAir();
    // Время интегрирования.
    const double T = 2.0;
    // "Эталон" — RK4 с очень мелким шагом 1e-4.
    const double ref = integrateRK4(s, 1e-4, T, 5.0).back().v;
    // Ошибка при шаге 0.2.
    const double e1 = std::fabs(integrateRK4(s, 0.2, T, 5.0).back().v - ref);
    // Ошибка при шаге 0.1.
    const double e2 = std::fabs(integrateRK4(s, 0.1, T, 5.0).back().v - ref);
    // Порядок p = log2(e(h) / e(h/2)).
    const double order = std::log2(e1 / e2);
    // p в диапазоне (3.5, 4.5), т.е. ~4.
    EXPECT_GT(order, 3.5);
    EXPECT_LT(order, 4.5);
}

// Проверяет: терминальная скорость стального шарика (корень F(v) = 0) и то, что RK4 к ней выходит.
TEST(RK4, SteelReachesTerminalVelocity) {
    const SphereParams s = steelInAir();
    // Терминальная скорость, найденная Ньютоном.
    const double vt = terminalVelocity(s);
    // В ней ускорение действительно нулевое.
    EXPECT_NEAR(rhs(vt, s), 0.0, 1e-10);
    EXPECT_NEAR(vt, terminalVelocityConstCd(s), 1e-9);  // режим c_d = 0.5
    // Интегрируем 60 с с шагом 0.1.
    const std::vector<State> traj = integrateRK4(s, 0.1, 60.0);
    // К концу скорость установилась на vt (с точностью 0.1%).
    EXPECT_NEAR(traj.back().v, vt, 1e-3 * vt);
}

// Проверяет жёсткость: явный RK4 с крупным шагом h = 0.1 для пинг-понга в воде неустойчив.
TEST(Stiff, ExplicitRK4UnstableWithLargeStep) {
    // Лёгкий шарик в воде — жёсткая задача (|F'| велик).
    const SphereParams s = pingPongInWater();
    // Терминальная скорость всплытия (отрицательная).
    const double vt = terminalVelocity(s);
    // RK4 с шагом 0.1 до T = 0.5.
    const std::vector<State> traj = integrateRK4(s, 0.1, 0.5);
    // h F'(v_t) ~ -4 вне области устойчивости RK4 (~ -2.785): скорость меняет знак на каждом шаге
    // (шарик "тонет"), амплитуда растёт, к терминальной скорости решение не выходит.
    // Считаем смены знака скорости между соседними шагами (с i = 2, пропуская стартовый v = 0).
    int signChanges = 0;
    for (std::size_t i = 2; i < traj.size(); ++i)
        if (traj[i].v * traj[i - 1].v < 0.0) ++signChanges;
    // Смен знака не меньше 3 — осцилляции.
    EXPECT_GE(signChanges, 3);
    // В конце скорость далеко от терминальной (отличие > 50%).
    EXPECT_GT(std::fabs(traj.back().v - vt), 0.5 * std::fabs(vt));
}

// Проверяет: при малом шаге h = 0.01 тот же RK4 устойчив, не проскакивает vt и выходит на неё.
TEST(Stiff, ExplicitRK4StableWithSmallStep) {
    const SphereParams s = pingPongInWater();
    const double vt = terminalVelocity(s);
    // RK4 с шагом 0.01.
    const std::vector<State> traj = integrateRK4(s, 0.01, 0.5);
    // На всей траектории |v| не превышает |vt| (нет перелёта).
    for (const State& st : traj) EXPECT_LE(std::fabs(st.v), std::fabs(vt) * (1.0 + 1e-9));
    // В конце скорость равна терминальной с точностью 0.1%.
    EXPECT_NEAR(traj.back().v, vt, 1e-3 * std::fabs(vt));
}

// Проверяет: неявный Эйлер (A-устойчивый) с тем же крупным шагом 0.1 устойчив — монотонный разгон
// без осцилляций, а внутри каждого шага реально работает Ньютон.
TEST(Stiff, ImplicitEulerStableWithLargeStep) {
    const SphereParams s = pingPongInWater();
    const double vt = terminalVelocity(s);
    // Счётчик итераций Ньютона.
    int iters = 0;
    // Неявный Эйлер с h = 0.1 до T = 0.5, старт v0 = 0, z0 = 0.
    const std::vector<State> traj = integrateImplicitEuler(s, 0.1, 0.5, 0.0, 0.0, &iters);
    // Для каждого шага:
    for (std::size_t i = 1; i < traj.size(); ++i) {
        EXPECT_LE(traj[i].v, traj[i - 1].v);              // монотонный разгон вверх, без осцилляций
        EXPECT_GE(traj[i].v, vt * (1.0 + 1e-9));          // не проскакивает терминальную скорость
    }
    // К T = 0.5 скорость близка к vt (5% — метод первого порядка).
    EXPECT_NEAR(traj.back().v, vt, 0.05 * std::fabs(vt));
    // Ньютон действительно вызывался.
    EXPECT_GT(iters, 0);
}

// Проверяет: экспериментальный порядок неявного Эйлера равен 1.
TEST(ImplicitEuler, FirstOrderConvergence) {
    const SphereParams s = steelInAir();
    const double T = 2.0;
    // Эталон — RK4 с мелким шагом.
    const double ref = integrateRK4(s, 1e-3, T).back().v;
    // Ошибка неявного Эйлера при h = 0.02.
    const double e1 = std::fabs(integrateImplicitEuler(s, 0.02, T).back().v - ref);
    // Ошибка при h = 0.01.
    const double e2 = std::fabs(integrateImplicitEuler(s, 0.01, T).back().v - ref);
    // log2(e1 / e2) ~ 1.
    EXPECT_NEAR(std::log2(e1 / e2), 1.0, 0.1);
}

