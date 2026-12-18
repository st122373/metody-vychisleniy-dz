// Реализация задания 1: скалярный метод Ньютона с глобализацией (демпфирование + бисекция),
// вариант с численной производной и изоляция корней.
#include "newton.h"

#include <cmath>
#include <iostream>
#include <limits>


// toString — переводит статус завершения метода в человекочитаемую строку (для печати в отчётах).
std::string toString(NewtonStatus status) {
    // Для каждого значения перечисления возвращаем своё описание.
    switch (status) {
        case NewtonStatus::Converged: return "converged";
        case NewtonStatus::ConvergedWithWarning: return "converged (x only, large residual)";
        case NewtonStatus::MaxIterations: return "max iterations reached";
        case NewtonStatus::DegenerateDerivative: return "degenerate derivative";
        case NewtonStatus::LineSearchFailed: return "line search failed";
        case NewtonStatus::InvalidBracket: return "invalid bracket";
    }
    // Сюда попадаем только при некорректном значении enum.
    return "unknown";
}


// fTolerance — вычисляет порог для f-критерия остановки |F(x)| < fTol в зависимости от выбранного
// варианта (абсолютный, масштабированный по |F(x0)|, комбинированный). fInitial = |F(x0)|.
static double fTolerance(const NewtonSettings& s, double fInitial) {
    switch (s.fCriterion) {
        // |F| < ftol
        case FCriterion::Absolute: return s.ftol;
        // |F| < ftol * (1 + |F(x0)|)
        case FCriterion::ScaledByF0: return s.ftol * (1.0 + fInitial);
        // |F| < ftolAbs + ftolRel * |F(x0)|
        case FCriterion::Combined: return s.ftolAbs + s.ftolRel * fInitial;
    }
    // Запасной вариант на случай некорректного enum.
    return s.ftol;
}

// sameSign — true, если u и v одного знака (нужно, чтобы понять, какую границу отрезка сдвигать).
static bool sameSign(double u, double v) { return (u > 0.0) == (v > 0.0); }


// newton — основной метод Ньютона для F(x) = 0 с аналитической производной dF.
// Глобализация: backtracking по |F|, при заданном отрезке [a, b] — замена плохого шага бисекцией.
// Возвращает NewtonResult: найденный x, F(x), число итераций/шагов и статус.
NewtonResult newton(const std::function<double(double)>& F, const std::function<double(double)>& dF, double x0,
                    const NewtonSettings& s) {
    // Результат, который будем заполнять.
    NewtonResult r;
    // Текущий изолирующий отрезок [a, b] и значение F(a) (используется только при hasBracket).
    double a = s.a, b = s.b, fa = 0.0;

    // Текущее приближение.
    double x = x0;
    // Если задан изолирующий отрезок — проверяем его корректность.
    if (s.hasBracket) {
        // Упорядочиваем концы, чтобы a < b.
        if (a > b) std::swap(a, b);
        // Значения функции на концах.
        fa = F(a);
        const double fb = F(b);
        // Нет смены знака — корень на отрезке не гарантирован: выходим с InvalidBracket.
        if (fa * fb > 0.0) {
            r.status = NewtonStatus::InvalidBracket;
            r.x = x0;
            r.fx = F(x0);
            return r;
        }
        // Один из концов сам является корнем — сразу возвращаем его.
        if (fa == 0.0 || fb == 0.0) {
            r.x = (fa == 0.0) ? a : b;
            r.status = NewtonStatus::Converged;
            r.fConverged = true;
            return r;
        }
        // Если начальная точка вне отрезка — стартуем из его середины.
        if (!(x > a && x < b)) x = 0.5 * (a + b);
    }

    // Невязка в начальной точке.
    double f = F(x);
    // |F(x0)| — нужен для масштабирования f-критерия.
    const double fInitial = std::fabs(f);
    // Порог f-критерия.
    const double fTol = fTolerance(s, fInitial);
    // Записываем стартовое состояние в результат.
    r.x = x;
    r.fx = f;
    // Попали точно в корень — итерации не нужны.
    if (f == 0.0) {
        r.status = NewtonStatus::Converged;
        r.fConverged = true;
        return r;
    }

    // Основной цикл итераций Ньютона.
    for (int iter = 1; iter <= s.maxIter; ++iter) {
        // Номер текущей итерации.
        r.iterations = iter;
        // Производная в текущей точке.
        const double d = dF(x);
        // Масштаб для x-критерия: |dx| < xtol (1 + |x|).
        const double xScale = s.xtol * (1.0 + std::fabs(x));

        // Флаг: на этой итерации делаем бисекцию вместо шага Ньютона.
        bool bisect = false;
        // Флаг: шаг Ньютона был укорочен (lambda < 1).
        bool damped = false;
        // Кандидат на новое приближение и невязку в нём.
        double xNew = x, fNew = f;

        // Производная бесконечна/NaN или почти ноль — шаг Ньютона делать нельзя.
        if (!std::isfinite(d) || std::fabs(d) < s.derivGuard) {
            // Без отрезка спасаться нечем — выходим со статусом "вырожденная производная".
            if (!s.hasBracket) {
                r.status = NewtonStatus::DegenerateDerivative;
                return r;
            }
            // С отрезком — делаем бисекцию.
            bisect = true;
        } else {
            // Полный шаг Ньютона: dx = -F / F'.
            const double step = -f / d;
            // Новое приближение при полном шаге.
            xNew = x + step;
            // Шаг вылетел за отрезок — заменяем его бисекцией.
            if (s.hasBracket && !(xNew > a && xNew < b)) {
                bisect = true;
            // Иначе, если включён line search и шаг не крошечный — делаем backtracking.
            } else if (s.useLineSearch && std::fabs(step) >= xScale) {
                // Backtracking: требуем монотонного убывания невязки |F|.
                // Начинаем с полного шага lambda = 1.
                double lambda = 1.0;
                // Невязка при полном шаге.
                fNew = F(xNew);
                // Пока |F| не уменьшилась и lambda ещё не слишком мала —
                while (!(std::fabs(fNew) < std::fabs(f)) && lambda > s.minLambda) {
                    // уменьшаем шаг вдвое,
                    lambda *= 0.5;
                    // пересчитываем точку,
                    xNew = x + lambda * step;
                    // и невязку в ней.
                    fNew = F(xNew);
                }
                // Шаг считается демпфированным, если lambda уменьшалась.
                damped = lambda < 1.0;
                // Считаем такие шаги для статистики.
                if (damped) ++r.dampedSteps;
                // Даже с минимальным lambda |F| не уменьшилась — line search провалился.
                if (!(std::fabs(fNew) < std::fabs(f))) {
                    // Без отрезка — выходим с ошибкой.
                    if (!s.hasBracket) {
                        r.status = NewtonStatus::LineSearchFailed;
                        return r;
                    }
                    // С отрезком — бисекция.
                    bisect = true;
                }
            } else {
                // Классический Ньютон (без line search) или уже маленький шаг: просто считаем F(xNew).
                fNew = F(xNew);
            }
        }

        // Шаг бисекции: новая точка — середина отрезка.
        if (bisect) {
            xNew = 0.5 * (a + b);
            fNew = F(xNew);
            // Статистика числа бисекций.
            ++r.bisectionSteps;
        }

        // Сужаем изолирующий отрезок, сохраняя смену знака на нём.
        if (s.hasBracket) {
            // F(xNew) того же знака, что F(a) — корень правее xNew: сдвигаем левую границу.
            if (sameSign(fNew, fa)) {
                a = xNew;
                fa = fNew;
            } else {
                // Иначе корень левее: сдвигаем правую границу.
                b = xNew;
            }
        }

        // Длина сделанного шага.
        const double dx = std::fabs(xNew - x);
        // Запоминаем её в результате.
        r.lastStep = dx;
        // Малый шаг после демпфирования ещё не означает сходимости — x-критерий только по полному шагу.
        // Также x-критерий выполнен, если отрезок сузился до xScale.
        r.xConverged = (!damped && dx < xScale) || (s.hasBracket && (b - a) < xScale);
        // f-критерий: невязка меньше порога.
        r.fConverged = std::fabs(fNew) < fTol;

        // Подробная печать хода итераций (если включена).
        if (s.verbose) {
            std::cout << "  iter " << iter << ": x = " << xNew << ", |dx| = " << dx
                      << ", |F| = " << std::fabs(fNew) << (bisect ? " (bisection)" : "") << "\n";
        }

        // Принимаем новую точку.
        x = xNew;
        f = fNew;
        // Обновляем результат.
        r.x = x;
        r.fx = f;

        // Точное попадание в корень — f-критерий заведомо выполнен.
        if (fNew == 0.0) {
            r.fConverged = true;
        }
        // Выполнен хотя бы один критерий остановки.
        if (r.xConverged || r.fConverged) {
            // Остановились только по x, а невязка всё ещё велика — подозрительно (кратный корень, малая F').
            if (!r.fConverged && std::fabs(f) > 100.0 * fTol) {
                r.status = NewtonStatus::ConvergedWithWarning;
                // Печатаем предупреждение в stderr.
                std::cerr << "warning: stopped by x-criterion, but |F(x)| = " << std::fabs(f)
                          << " > 100 * ftol = " << 100.0 * fTol
                          << " (F'(x*) may be small or the root may be multiple)\n";
            } else {
                // Нормальная сходимость.
                r.status = NewtonStatus::Converged;
            }
            return r;
        }
    }
    // Исчерпали лимит итераций без сходимости.
    r.status = NewtonStatus::MaxIterations;
    return r;
}

// newton (перегрузка без dF) — тот же метод, но производная считается численно центральной разностью.
NewtonResult newton(const std::function<double(double)>& F, double x0, const NewtonSettings& s) {
    // sqrt(машинного эпсилон) ~ 1.5e-8 — оптимальный порядок шага для разностной производной.
    const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
    // Численная производная как функция.
    std::function<double(double)> dF = [&F, eps](double x) {
        // Шаг h, масштабированный по |x|.
        const double h = eps * (1.0 + std::fabs(x));
        // Центральная разность (F(x+h) - F(x-h)) / 2h.
        return (F(x + h) - F(x - h)) / (2.0 * h);
    };
    // Вызываем основной метод с этой производной.
    return newton(F, dF, x0, s);
}

// isolateRoots — грубая изоляция корней: делит [a, b] на N равных частей и возвращает те отрезки,
// на концах которых F меняет знак (или обращается в ноль).
std::vector<Interval> isolateRoots(const std::function<double(double)>& F, double a, double b, int N) {
    // Найденные отрезки.
    std::vector<Interval> result;
    // Шаг сканирования.
    const double h = (b - a) / N;
    // Левый конец текущего подотрезка и F в нём.
    double xPrev = a, fPrev = F(a);
    // Перебираем правые концы подотрезков.
    for (int k = 1; k <= N; ++k) {
        // Правый конец.
        const double xk = a + k * h;
        // F в нём.
        const double fk = F(xk);
        // Смена знака (или корень в левом конце) — запоминаем подотрезок.
        if (fPrev * fk < 0.0 || fPrev == 0.0) result.push_back({xPrev, xk});
        // Сдвигаемся к следующему подотрезку.
        xPrev = xk;
        fPrev = fk;
    }
    // Корень ровно в точке b — добавляем последний подотрезок.
    if (fPrev == 0.0) result.push_back({b - h, b});
    return result;
}
