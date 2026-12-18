# ДЗ 2. Системы нелинейных уравнений: Ньютон и Бройден.
# Заголовок: минимальная версия cmake и метаданные проекта.
# 3.23 — потому что общий код использует FILE_SET HEADERS (появился в 3.23); заодно включается
# политика CMP0079, позволяющая подключать зависимости к целям, объявленным в common/.
cmake_minimum_required(VERSION 3.23)
project(NumericalAnalysisRepoTemplate VERSION 02.2026 LANGUAGES CXX)

# Те же стандарт (C++23) и ключи компиляции (-Wall -Wextra -Wpedantic -Werror), что и в общем коде,
# чтобы программа main.cpp, объявленная ниже в этом файле, собиралась по тем же правилам.
include(common/cmake/configuration.cmake)

# Eigen — библиотека линейной алгебры (только заголовки). Ищем до add_subdirectory,
# чтобы цель Eigen3::Eigen была видна и внутри common/.
find_package(Eigen3 3.3 REQUIRED NO_MODULE)

# Включаем тесты на верхнем уровне, чтобы команда ctest работала прямо из папки build
# (сами тесты регистрируются в common/ через add_test).
enable_testing()

# Регистрируем общий код (он же по списку из assignments.cmake создаёт <алг>_lib и <алг>_test)
add_subdirectory(common)

# Eigen доступен всем алгоритмам: каждая <алг>_lib публично зависит от common_lib.
target_link_libraries(common_lib PUBLIC Eigen3::Eigen)

# Зависимости: newton_system использует метод Ньютона из ДЗ 1 и решатели СЛАУ из ДЗ 3 (копии лежат в папках newton/, linear_solvers/).
target_link_libraries(newton_system_lib PUBLIC newton_lib linear_solvers_lib)

# Папка для результатов (отчёт *.txt и данные *.csv для графиков) — внутри папки задания,
# независимо от того, из какой папки запущена программа.
set(RESULTS_DIR "${CMAKE_SOURCE_DIR}/results")
file(MAKE_DIRECTORY "${RESULTS_DIR}")

# Программы (src/main.cpp). Макрос addAssignment из общего кода ищет main.cpp
# не в папке алгоритма, а в common/src, поэтому программы объявляем здесь сами.
include(assignments.cmake)
foreach(task IN LISTS assignments)
    if(EXISTS "${CMAKE_SOURCE_DIR}/${task}/src/main.cpp" AND NOT TARGET ${task})
        # Исполняемый файл build/bin/<алг>.
        add_executable(${task} ${task}/src/main.cpp)
        # Программа использует библиотеку своего алгоритма.
        target_link_libraries(${task} PRIVATE ${task}_lib)
        # Путь к папке результатов передаётся в код макросом RESULTS_DIR.
        target_compile_definitions(${task} PRIVATE RESULTS_DIR="${RESULTS_DIR}")
    endif()
endforeach()
