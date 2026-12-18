cmake_minimum_required(VERSION 3.12)

get_filename_component(ProjectId ${CMAKE_CURRENT_SOURCE_DIR} NAME)
string(REPLACE " " "_" ProjectId ${ProjectId})
project(${ProjectId} VERSION 1.0.0 LANGUAGES CXX)

# Весь исходный код (кроме main.cpp и исходников тестов) собираем в библиотеку: такой подход позволяет переиспользовать код без повторной сборки
add_library(${PROJECT_NAME}_lib)

#Директория с заголовками доступна самой библиотеке и всем, кто будет линковаться с ней
target_include_directories(${PROJECT_NAME}_lib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# Перечисляем все заголовочные файлы: так они станут доступны при компиляции исходников как при сборке библиотеки, так и при сборке программ
target_sources(${PROJECT_NAME}_lib PUBLIC FILE_SET HEADERS
    BASE_DIRS include
    FILES include/${ProjectId}.h
)

# Перечисляем все исходники
target_sources(${PROJECT_NAME}_lib PRIVATE
    src/${ProjectId}.cpp
)

# Пример того, как добавить цель - исполняемую программу
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp")
    add_executable(${PROJECT_NAME} src/main.cpp)
    # В зависимостях нашей программы указываем объявленную выще библиотеку
    target_link_libraries(${PROJECT_NAME} PRIVATE ${PROJECT_NAME}_lib)
else()
    message(STATUS "No particular executable for ${PROJECT_NAME} will be built")
endif()

# Добавляем цель с тестами. Потенциально, модно добавить любое количество таких целей
add_executable(${PROJECT_NAME}_test test/${ProjectId}_test.cpp)

# Кроме основной библиотеки, к испольнимому файлу теста подключаем также GTest
target_link_libraries(${PROJECT_NAME}_test PRIVATE ${PROJECT_NAME}_lib gtest_main)

# Регистрируем тест: теперь все тесты выполняются командой ctest
add_test(NAME ${PROJECT_NAME}_RunTests COMMAND ${PROJECT_NAME}_test)
