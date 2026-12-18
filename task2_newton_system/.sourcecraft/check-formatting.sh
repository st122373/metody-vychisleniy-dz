#!/bin/bash
set -euo pipefail

echo "Проверка форматирования C++ файлов..."
FILES_TO_CHECK=$(find . -name "*.cpp" -o -name "*.h" -o -name "*.hpp")
if [ -z "$FILES_TO_CHECK" ]; then
  echo "Не найдено C++ файлов для проверки"
  exit 0
fi

# Используем astyle.ini если существует, иначе параметры из коммита (-A1s4)
if [ -f "astyle.ini" ]; then
  echo "Используется конфигурация из astyle.ini"
  OPTIONS="--options=astyle.ini"
else
  echo "Файл astyle.ini не найден, используются параметры -A1s4"
  OPTIONS="-A1s4"
fi

echo "Найдены файлы:"
echo "$FILES_TO_CHECK"
echo ""

ERROR_FOUND=0
for file in $FILES_TO_CHECK; do
  echo "Проверка $file"
  # Запускаем astyle с --dry-run и проверяем код возврата
  astyle $OPTIONS --dry-run "$file"
  ASTYLE_EXIT_CODE=$?
  
  if [ $ASTYLE_EXIT_CODE -eq 0 ]; then
    echo "  ✓ Файл правильно отформатирован"
  elif [ $ASTYLE_EXIT_CODE -eq 1 ]; then
    echo "  ✗ Ошибка: файл $file нуждается в форматировании"
    echo "    Запустите: astyle $OPTIONS $file"
    ERROR_FOUND=1
  else
    echo "  ⚠ Непредвиденная ошибка astyle (код: $ASTYLE_EXIT_CODE) для файла $file"
    ERROR_FOUND=1
  fi
done

if [ $ERROR_FOUND -eq 1 ]; then
  echo ""
  echo "Некоторые файлы нуждаются в форматировании. Пожалуйста, отформатируйте их и повторите коммит."
  exit 1
else
  echo ""
  echo "Все файлы правильно отформатированы"
fi