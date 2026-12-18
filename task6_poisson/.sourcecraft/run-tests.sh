#!/bin/bash
set -uo pipefail

echo "Запуск тестов и генерация отчетов..."
cd build || { echo "Ошибка: директория build не найдена"; exit 1; }

mkdir -p test-reports

echo "Поиск тестовых исполняемых файлов..."
# Безопасное чтение списка в массив (поддержка пробелов в путях)
mapfile -t TEST_BINARIES < <(find . -type f -name "*_test" -executable)

if [[ ${#TEST_BINARIES[@]} -eq 0 ]]; then
  echo "Не найдено тестовых исполняемых файлов"
  exit 1
fi

echo "Найдено ${#TEST_BINARIES[@]} тестовых файлов:"
printf "  %s\n" "${TEST_BINARIES[@]}"
echo

HAS_FAILURES=0

for test_bin in "${TEST_BINARIES[@]}"; do
  # Убираем "./" и заменяем "/" на "_", чтобы отчеты из разных директорий не перезаписывали друг друга
  TEST_NAME="${test_bin#./}"
  TEST_NAME="${TEST_NAME//\//_}"

  echo "Запуск: $test_bin"

  # ✅ Запускаем ОДИН раз: GTest сам пишет XML, stdout/stderr сохраняем в лог
  if ! "$test_bin" --gtest_output="xml:test-reports/${TEST_NAME}_gtest-results.xml" 2>&1 | \
     tee "test-reports/${TEST_NAME}_output.log"; then
    echo "✗ Ошибка в $TEST_NAME"
    HAS_FAILURES=1
  fi
done

if [[ $HAS_FAILURES -ne 0 ]]; then
  echo "✗ Некоторые тесты завершились с ошибкой"
  exit 1
fi

echo "Запуск CTest для общего отчета..."
# ✅ Запускаем CTest ОДИН раз: генерация JUnit + логирование + проверка exit-кода
if ! ctest --output-on-failure --output-junit test-reports/ctest-results.xml 2>&1 | \
   tee test-reports/ctest-output.log; then
  echo "✗ CTest завершился с ошибкой"
  exit 1
fi

echo "✓ Все тесты прошли успешно"
echo "Отчеты сохранены в test-reports/"
ls -la test-reports/