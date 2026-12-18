# Заголовок: минимальная версия cmake и метаданные проекта
cmake_minimum_required(VERSION 3.12)
project(NumericalAnalysisHomeAssignmentCommonCode VERSION 02.2026 LANGUAGES CXX)

# Конфигурация
include(cmake/configuration.cmake)

# Запуск тестирования
include(cmake/testing.cmake)


# Настраиваем astyle
include(cmake/astyle.cmake)

# Регистрируем общий код
add_subdirectory(common)
include(cmake/task.cmake)

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../assignments.cmake")

    include("${CMAKE_CURRENT_SOURCE_DIR}/../assignments.cmake")
    foreach(task IN LISTS assignments)
        message(STATUS "${task}")
        addAssignment("${task}")
    endforeach(task IN LISTS assignments)
else()
    message(STATUS "Running stand-alone: no tasks found")
endif()