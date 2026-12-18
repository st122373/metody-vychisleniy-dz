# Настраиваем astyle
find_program(ASTYLE_EXECUTABLE astyle DOC "A tool to format the code")

# Инструмент для форматирования кода
add_custom_target("format" COMMAND
  "${ASTYLE_EXECUTABLE}"
  -r --options=${CMAKE_CURRENT_SOURCE_DIR}/astyle.ini
   ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp
   ${CMAKE_CURRENT_SOURCE_DIR}/*.h
  VERBATIM
)