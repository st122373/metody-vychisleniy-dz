// =====================================================================================
// Задание 1. Метод Ньютона с глобализацией (+ самостоятельные эксперименты лекции 1, п. 3.7).
//
// Условие: Metody_vychisleniy_zadanie_1_1.pdf, слайд 19 ("Задание", п. 4);
//          настройка окружения и структура папок алгоритма — слайды 10-18.
// Теория:  Metody_Vychisleniy_Zanyatie_1.pdf
//            §2.2-2.3 Бисекция, regula falsi ......................................... стр. 6
//            §2.4-2.5 Сжимающие отображения, критерий устойчивости ................. стр. 7-10
//            §2.6     Простые итерации, выбор параметра релаксации ................. стр. 11-12
//            §2.7     Метод Ньютона, алгоритм и стратегия глобализации ............. стр. 12-14
//            §3       Критерии остановки (допуски x и F, таблица сценариев) ........ стр. 14-18
//            §3.7     Самостоятельные эксперименты 1-4 ................................ стр. 17
//            §4       Изоляция корней, кратные корни ............................... стр. 18-19
// =====================================================================================
#include <cmath>
#include <cstdio>
#include <iostream>

#include "newton.h"


// experimentScale — эксперимент 1: как ведут себя критерии остановки на задачах разного масштаба
// (x^2 = a при a = 1e-10, 1, 1e10) из "хорошей" и "плохой" начальной точки. Печатает таблицу.
static void experimentScale() {
    // Заголовок эксперимента.
    std::printf("\n=== Эксперимент 1: x^2 - a = 0, xtol = 1e-8, ftol = 1e-10 (масштаб по |F(x0)|) ===\n");
    // Шапка таблицы.
    std::printf("%10s %10s %6s %14s %14s %14s\n", "a", "x0", "iter", "|x - sqrt a|", "rel. error", "|F|");
    // Три масштаба задачи.
    for (double a : {1e-10, 1.0, 1e10}) {
        // F(x) = x^2 - a, корень sqrt(a).
        std::function<double(double)> F = [a](double x) { return x * x - a; };
        // F'(x) = 2x.
        std::function<double(double)> dF = [](double x) { return 2.0 * x; };
        // Два старта: "хороший" x0 = 2 sqrt(a) и "плохой" x0 = 1 + a (далеко от корня при a >> 1).
        for (double x0 : {2.0 * std::sqrt(a), 1.0 + a}) {
            // Решаем с настройками по умолчанию.
            const NewtonResult r = newton(F, dF, x0);
            // Абсолютная ошибка относительно точного корня.
            const double err = std::fabs(r.x - std::sqrt(a));
            // Строка таблицы: a, x0, число итераций, абс. и отн. ошибка, |F|, какой критерий сработал.
            std::printf("%10.0e %10.3e %6d %14.3e %14.3e %14.3e  %s%s\n", a, x0, r.iterations, err,
                        err / std::sqrt(a), std::fabs(r.fx), r.xConverged ? "[x]" : "",
                        r.fConverged ? "[f]" : "");
        }
    }
    // Текстовый вывод по эксперименту.
    std::printf("Вывод: x-допуск xtol(1+|x|) ведёт себя правильно на всех масштабах (абсолютный при\n"
                "|x| << 1, относительный при |x| >> 1). Слабое место — f-критерий, масштабированный по\n"
                "|F(x0)|: при a = 1e10 и далёком x0 = 1 + a имеем |F(x0)| ~ 1e20, допуск по F ~ 1e10, и метод\n"
                "останавливается с относительной ошибкой ~15%%. При a = 1e-10 f-критерий срабатывает при\n"
                "|F| ~ 1e-10 ~ a, т.е. тоже рано. Вывод: допуск по F надо задавать в единицах задачи\n"
                "(ftol ~ xtol*|F'(x*)|, формула (31)) и всегда смотреть на оба критерия.\n");
}

// experimentCriteria — эксперимент 2: сравнение трёх вариантов f-критерия (абсолютный,
// масштабированный по |F(x0)|, комбинированный) на линейной и нелинейной функции с большим масштабом.
static void experimentCriteria() {
    std::printf("\n=== Эксперимент 2: три варианта f-критерия ===\n");
    // Тестовая функция: имя, F и F'.
    struct Case {
        const char* name = nullptr;
        std::function<double(double)> F, dF;
    };
    // Две функции с корнем x = 1 и |F'| ~ 1e6.
    const Case cases[] = {
        // Линейная: F = 1e6 (x - 1).
        {"1e6*(x-1)", [](double x) { return 1e6 * (x - 1.0); }, [](double) { return 1e6; }},
        // Нелинейная: F = 1e6 (e^(x-1) - 1).
        {"1e6*(exp(x-1)-1)", [](double x) { return 1e6 * (std::exp(x - 1.0) - 1.0); },
         [](double x) { return 1e6 * std::exp(x - 1.0); }},
    };
    // Вариант критерия: имя и значение enum.
    struct Variant {
        const char* name = nullptr;
        FCriterion c = FCriterion::Absolute;
    };
    // Все три варианта.
    const Variant variants[] = {{"absolute", FCriterion::Absolute},
                    {"scaled by F0", FCriterion::ScaledByF0},
                    {"combined", FCriterion::Combined}};
    // Шапка таблицы.
    std::printf("%-18s %-14s %6s %14s %14s %6s\n", "F(x)", "criterion", "iter", "|x - 1|", "|F|", "stop");
    // Перебираем функции
    for (const Case& c : cases) {
        // и варианты критерия.
        for (const Variant& v : variants) {
            NewtonSettings s;
            // Выбранный вариант f-критерия.
            s.fCriterion = v.c;
            s.xtol = 1e-14;  // выключаем x-критерий, чтобы сравнить именно f-критерии
            // Базовый допуск по F.
            s.ftol = 1e-10;
            // Решаем из x0 = 3.
            const NewtonResult r = newton(c.F, c.dF, 3.0, s);
            // Строка: функция, критерий, итерации, ошибка, |F|, какой критерий остановил ("f", "x" или "-").
            std::printf("%-18s %-14s %6d %14.3e %14.3e %6s\n", c.name, v.name, r.iterations,
                        std::fabs(r.x - 1.0), std::fabs(r.fx), r.fConverged ? "f" : (r.xConverged ? "x" : "-"));
        }
    }
    // Вывод по эксперименту.
    std::printf("Вывод: для линейной F метод Ньютона точен за 1 шаг при любом критерии. Для нелинейной\n"
                "F с |F(x0)| ~ 6e6 масштабированный и комбинированный критерии останавливаются на итерацию\n"
                "раньше (допуск по F ~ 6e-4, ошибка по x ~ 3e-11 — более чем достаточно). Абсолютный\n"
                "критерий |F| < 1e-10 при |F'| ~ 1e6 требует |x - x*| ~ 1e-16, т.е. машинной точности:\n"
                "здесь это удалось, но в общем случае такой допуск может быть недостижим из-за округлений.\n"
                "Надёжнее масштабированный по |F(x0)| критерий в паре с x-критерием.\n");
}

// experimentDiagnostics — эксперимент 3: случаи, когда метод должен предупредить пользователя
// (малая производная, кратный корень) — проверяем, что печатается warning и какой статус.
static void experimentDiagnostics() {
    std::printf("\n=== Эксперимент 3: диагностика (предупреждение в stderr) ===\n");
    // Блок 1: функция с очень маленьким масштабом.
    {
        // F = 1e-6 x + sin(x) / 1000.
        std::function<double(double)> F = [](double x) { return 1e-6 * x + std::sin(x) / 1000.0; };
        // F' = 1e-6 + cos(x) / 1000.
        std::function<double(double)> dF = [](double x) { return 1e-6 + std::cos(x) / 1000.0; };
        // Две начальные точки.
        for (double x0 : {0.5, 3.0}) {
            NewtonSettings s;
            // Абсолютный f-критерий.
            s.fCriterion = FCriterion::Absolute;
            // Решаем.
            const NewtonResult r = newton(F, dF, x0, s);
            // Печатаем найденный корень, невязку, итерации и статус.
            std::printf("F = 1e-6 x + sin(x)/1000, x0 = %.1f: x = %.12f, |F| = %.2e, iter = %d, %s\n", x0, r.x,
                        std::fabs(r.fx), r.iterations, toString(r.status).c_str());
        }
    }
    // Блок 2: кратный корень.
    {
        // Корень кратности 5: F'(x*) = 0, x-критерий срабатывает при большой (относительно ftol) невязке.
        std::function<double(double)> F = [](double x) { return std::pow(x - 1.0, 5) + 1e-9 * (x - 1.0); };
        // F' = 5 (x-1)^4 + 1e-9.
        std::function<double(double)> dF = [](double x) { return 5.0 * std::pow(x - 1.0, 4) + 1e-9; };
        NewtonSettings s;
        // Абсолютный f-критерий
        s.fCriterion = FCriterion::Absolute;
        // с недостижимо маленьким допуском,
        s.ftol = 1e-20;
        // а x-критерий грубый — он и сработает первым.
        s.xtol = 1e-3;
        // Решаем из x0 = 2.
        const NewtonResult r = newton(F, dF, 2.0, s);
        // Печатаем: ожидается статус ConvergedWithWarning.
        std::printf("F = (x-1)^5 + 1e-9 (x-1), x0 = 2, xtol = 1e-3: x = %.6f, |F| = %.2e, %s\n", r.x,
                    std::fabs(r.fx), toString(r.status).c_str());
    }
}

// experimentSpring — эксперимент 4: подбор допусков xtol и ftol из физических требований
// к точности для нелинейной пружины k x + alpha x^3 = P.
static void experimentSpring() {
    std::printf("\n=== Эксперимент 4: нелинейная пружина k x + alpha x^3 = P ===\n");
    const double k = 1000.0;    // Н/м
    const double alpha = 1e5;   // Н/м^3
    const double P = 500.0;     // Н
    const double Lchar = 0.1;   // характерный размер, м
    // F(x) = k x + alpha x^3 - P.
    std::function<double(double)> F = [=](double x) { return k * x + alpha * x * x * x - P; };
    // F'(x) = k + 3 alpha x^2.
    std::function<double(double)> dF = [=](double x) { return k + 3.0 * alpha * x * x; };

    // Эталонное решение с очень жёсткими допусками:
    NewtonSettings ref;
    ref.xtol = 1e-15;
    ref.ftol = 1e-15;
    ref.fCriterion = FCriterion::Absolute;
    // x* — эталонный корень.
    const double xRef = newton(F, dF, 0.0, ref).x;

    // Требования: |x - x*| <= 1e-3 * Lchar = 1e-4 м,  |F| <= 1e-4 * P = 0.05 Н.
    // x-критерий: |dx| < xtol (1 + |x|). Вблизи корня Ньютона |x_{i+1} - x*| << |dx|,
    // поэтому достаточно xtol (1 + |x*|) <= 1e-4  =>  xtol = 1e-4 / (1 + |x*|).
    // f-критерий (абсолютный): ftol = 1e-4 * P. Согласование (31): ftol ~ xtol * |F'(x*)|.
    const double xtol = 1e-3 * Lchar / (1.0 + std::fabs(xRef));
    const double ftol = 1e-4 * P;
    // Настройки с подобранными допусками.
    NewtonSettings s;
    s.xtol = xtol;
    s.ftol = ftol;
    s.fCriterion = FCriterion::Absolute;
    // Решаем с ними из x0 = 0.
    const NewtonResult r = newton(F, dF, 0.0, s);
    // Печатаем эталон и жёсткость в корне.
    std::printf("x* = %.10f м, F'(x*) = %.1f Н/м\n", xRef, dF(xRef));
    // Печатаем выбранные допуски и проверку согласования (31).
    std::printf("выбрано: xtol = %.3e, ftol = %.3e Н (xtol*|F'| = %.3e Н)\n", xtol, ftol, xtol * dF(xRef));
    // Печатаем результат и фактические ошибки.
    std::printf("результат: x = %.10f, iter = %d, |x - x*| = %.3e м (допуск 1e-4), |F| = %.3e Н (допуск %.2e)\n",
                r.x, r.iterations, std::fabs(r.x - xRef), std::fabs(r.fx), ftol);
    // Итог: выполнены ли оба требования.
    std::printf("Оба требования выполнены: %s\n",
                (std::fabs(r.x - xRef) <= 1e-3 * Lchar && std::fabs(r.fx) <= ftol) ? "да" : "нет");
}

// demoGlobalization — демонстрация: на arctan(x) = 0 из x0 = 5 классический Ньютон расходится,
// а с демпфированием шага сходится. Печатает ход итераций обоих вариантов.
static void demoGlobalization() {
    std::printf("=== Глобализация: arctan(x) = 0, x0 = 5 ===\n");
    // F(x) = arctan x.
    std::function<double(double)> F = [](double x) { return std::atan(x); };
    // F'(x) = 1 / (1 + x^2).
    std::function<double(double)> dF = [](double x) { return 1.0 / (1.0 + x * x); };
    // Классический Ньютон:
    NewtonSettings plain;
    // без line search,
    plain.useLineSearch = false;
    // не более 10 итераций,
    plain.maxIter = 10;
    // с печатью каждой итерации.
    plain.verbose = true;
    std::printf("Классический Ньютон:\n");
    // Запуск классического варианта.
    const NewtonResult r1 = newton(F, dF, 5.0, plain);
    // Его статус.
    std::printf("-> %s\n", toString(r1.status).c_str());
    // Ньютон с демпфированием (по умолчанию) + печать итераций.
    NewtonSettings damped;
    damped.verbose = true;
    std::printf("Ньютон с демпфированием шага:\n");
    // Запуск глобализованного варианта.
    const NewtonResult r2 = newton(F, dF, 5.0, damped);
    // Статус, найденный корень и число демпфированных шагов.
    std::printf("-> %s, x = %.3e, damped steps = %d\n", toString(r2.status).c_str(), r2.x, r2.dampedSteps);
}

// main — точка входа программы задания 1: по очереди запускает демонстрацию и все 4 эксперимента.
int main() {
    demoGlobalization();
    experimentScale();
    experimentCriteria();
    experimentDiagnostics();
    experimentSpring();
    return 0;
}
