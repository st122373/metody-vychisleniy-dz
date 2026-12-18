
macro(addAssignment projectId)

    # Весь исходный код (кроме main.cpp и исходников тестов) собираем в библиотеку: такой подход позволяет переиспользовать код без повторной сборки
    add_library(${projectId}_lib)

    # Директория с заголовками доступна самой библиотеке и всем, кто будет компоноваться с ней
    target_include_directories(${projectId}_lib PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/../${projectId}/include>
        $<INSTALL_INTERFACE:include>
    )

    # Перечисляем все заголовочные файлы: так они станут доступны при компиляции исходников как при сборке библиотеки, так и при сборке программ
    target_sources(${projectId}_lib PUBLIC FILE_SET HEADERS
        BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/../${projectId}/include
        FILES ${CMAKE_CURRENT_SOURCE_DIR}/../${projectId}/include/${projectId}.h
    )

    # Перечисляем все исходники
    target_sources(${projectId}_lib PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../${projectId}/src/${projectId}.cpp
    )

    # Все зависящие от библиотеки программы (в том числе тесты) имеют доступ к заголовкам общей части
    target_link_libraries(${projectId}_lib PUBLIC common_lib)

    # Пример того, как добавить цель - исполняемую программу
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp")
        add_executable(${projectId} ${CMAKE_CURRENT_SOURCE_DIR}/../${projectId}/src/main.cpp)
        # В зависимостях нашей программы указываем объявленную выще библиотеку
        target_link_libraries(${projectId} PRIVATE ${projectId}_lib)
    else()
        message(STATUS "No particular executable for ${projectId} will be built")
    endif()

    # Добавляем цель с тестами.
    add_executable(${projectId}_test ${CMAKE_CURRENT_SOURCE_DIR}/../${projectId}/test/${projectId}_test.cpp)

    # Кроме основной библиотеки, к испольнимому файлу теста подключаем также GTest
    target_link_libraries(${projectId}_test PRIVATE ${projectId}_lib gtest_main)

    # Регистрируем тест: теперь все тесты выполняются командой ctest
    add_test(NAME ${projectId}_RunTests COMMAND ${projectId}_test)

endmacro()
