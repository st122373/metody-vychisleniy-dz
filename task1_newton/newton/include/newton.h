// Задание 1. Метод Ньютона с глобализацией для скалярного уравнения F(x) = 0.
//
// Глобализация:
//   1) демпфирование шага (backtracking): x_{i+1} = x_i - lambda F/F', lambda = 1, 1/2, 1/4, ...
//      пока |F(x_{i+1})| < |F(x_i)| не выполнено;
//   2) если задан изолирующий отрезок [a, b] с F(a)F(b) < 0, то шаг Ньютона, выходящий за отрезок,
//      или неудачный backtracking заменяется шагом бисекции, а отрезок сужается на каждой итерации;
//   3) защита от вырождения |F'(x)| < derivGuard.
// Защита от повторного включения заголовка.
#pragma once

#include <functional>
#include <string>
#include <vector>


// Вариант f-критерия остановки (лекция 1, п. 3.3).
enum class FCriterion {
    Absolute,     // |F| < ftol
    ScaledByF0,   // |F| < ftol * (1 + |F(x0)|)               (рекомендуется)
    Combined      // |F| < ftolAbs + ftolRel * |F(x0)|
};

// Настройки метода Ньютона (у всех полей есть значения по умолчанию).
struct NewtonSettings {
    double xtol = 1e-8;          // |dx| < xtol * (1 + |x|)
    double ftol = 1e-10;         // допуск f-критерия (для Absolute и ScaledByF0)
    double ftolAbs = 1e-12;      // только для FCriterion::Combined
    double ftolRel = 1e-8;       // только для FCriterion::Combined
    FCriterion fCriterion = FCriterion::ScaledByF0;  // какой вариант f-критерия использовать
    int maxIter = 100;           // максимальное число итераций
    double derivGuard = 1e-14;   // |F'| меньше этого считается нулём (вырождение)
    double minLambda = 1.0 / 1024.0;  // минимальный множитель шага при backtracking
    bool useLineSearch = true;   // false -> классический метод Ньютона без глобализации
    bool hasBracket = false;     // задан ли изолирующий отрезок [a, b]
    double a = 0.0;              // левый конец отрезка
    double b = 0.0;              // правый конец отрезка
    bool verbose = false;        // печатать |dx| и |F| на каждой итерации
};

// Чем закончился метод.
enum class NewtonStatus {
    Converged,              // выполнен x- или f-критерий
    ConvergedWithWarning,   // сработал только x-критерий, а невязка велика
    MaxIterations,          // исчерпан лимит итераций
    DegenerateDerivative,   // F'(x) ~ 0 и нет отрезка для бисекции
    LineSearchFailed,       // backtracking не смог уменьшить |F| и нет отрезка
    InvalidBracket          // на [a, b] нет смены знака F
};

// Результат работы метода Ньютона.
struct NewtonResult {
    double x = 0.0;           // найденное приближение к корню
    double fx = 0.0;          // F(x) в нём
    double lastStep = 0.0;    // |x_{i+1} - x_i| на последней итерации
    int iterations = 0;       // число выполненных итераций
    int bisectionSteps = 0;   // сколько раз вместо шага Ньютона делалась бисекция
    int dampedSteps = 0;      // сколько шагов было укорочено backtracking'ом
    bool xConverged = false;  // выполнен ли x-критерий
    bool fConverged = false;  // выполнен ли f-критерий
    NewtonStatus status = NewtonStatus::MaxIterations;  // итоговый статус

    // converged — true, если метод сошёлся (в том числе с предупреждением).
    bool converged() const {
        return status == NewtonStatus::Converged || status == NewtonStatus::ConvergedWithWarning;
    }
};

// toString — текстовое описание статуса (для печати).
std::string toString(NewtonStatus status);

// Решает F(x) = 0, dF — аналитическая производная.
NewtonResult newton(const std::function<double(double)>& F, const std::function<double(double)>& dF, double x0,
                    const NewtonSettings& s = {});

// То же с численной производной (центральная разность, h ~ sqrt(eps) * (1 + |x|)).
NewtonResult newton(const std::function<double(double)>& F, double x0, const NewtonSettings& s = {});

// Грубое сканирование [a, b] на N отрезков: возвращает отрезки со сменой знака (изоляция корней).
// Interval — отрезок [a, b].
struct Interval {
    double a = 0.0;  // левый конец
    double b = 0.0;  // правый конец
};
// isolateRoots — делит [a, b] на N частей и возвращает подотрезки, где F меняет знак.
std::vector<Interval> isolateRoots(const std::function<double(double)>& F, double a, double b, int N);
