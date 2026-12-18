# Обёртка над шестью CMake-проектами (по одному на домашку). Каждую папку taskN_* можно собрать
# и отдельно, как в шаблоне курса:
#     cd task1_newton && mkdir build && cd build && cmake .. && make && cd bin
# Этот файл лишь даёт короткие команды сразу для всех заданий.
#
# Главная команда:     make demo     — собрать, прогнать тесты, запустить программы, построить графики
#
# Одно задание:        make task1 ... make task6 — тесты + вывод программы задания на экран
#
# По отдельности:      make          — собрать все 6 проектов (cmake + make в taskN_*/build/)
#                      make test     — запустить тесты всех заданий (GoogleTest)
#                      make run      — запустить все программы (отчёт и CSV — в taskN_*/results/)
#                      make plots    — построить графики (taskN_*/plots/*.png)
#                      make clean    — удалить все папки build/

# Папки домашек.
TASKS := task1_newton task2_newton_system task3_linear_solvers task4_sphere_fall task5_bvp task6_poisson
# Имя алгоритма каждой домашки (совпадает с папкой алгоритма и с assignments.cmake).
ALG_task1_newton         := newton
ALG_task2_newton_system  := newton_system
ALG_task3_linear_solvers := linear_solvers
ALG_task4_sphere_fall    := sphere_fall
ALG_task5_bvp            := bvp
ALG_task6_poisson        := poisson
# Домашки, у которых есть графики.
PLOT_TASKS := task2_newton_system task4_sphere_fall task5_bvp task6_poisson

# Где взять cmake и Eigen: если они установлены в системе — используем напрямую,
# иначе на NixOS временно берём их через nix-shell.
NIX_ENV := nix-shell -p cmake eigen gnumake --run
MODE := $(shell if command -v cmake >/dev/null 2>&1 && [ -d /usr/include/eigen3 -o -d /usr/local/include/eigen3 ]; then echo direct; elif command -v nix-shell >/dev/null 2>&1; then echo nix; else echo direct; fi)
# in_env(команда) — выполнить команду в нужном окружении.
in_env = if [ "$(MODE)" = nix ]; then $(NIX_ENV) '$(1)'; else $(1); fi

# Конфигурация (CMake сам скачает GoogleTest при первом запуске) и сборка каждого проекта.
BUILD_CMD := for t in $(TASKS); do cmake -S $$t -B $$t/build -DCMAKE_BUILD_TYPE=Release >/dev/null && cmake --build $$t/build -j || exit 1; done

# Цели, не являющиеся файлами.
.PHONY: all build test run plots demo clean task1 task2 task3 task4 task5 task6

# all (по умолчанию) — собрать всё.
all: build

# build — cmake + make в папке build/ каждой домашки.
build:
	@$(call in_env,$(BUILD_CMD))

# test — запустить тесты всех домашек, по каждой печатается итоговая строка GoogleTest.
test: build
	@set -e; for t in $(TASKS); do printf "%-22s " $$t; ./$$t/build/bin/$$(echo $$t | cut -d_ -f2-)_test 2>/dev/null | tail -1; done

# run — запустить все программы, вывод каждой пишется в taskN_*/results/<алгоритм>.txt.
run: build
	@set -e; for t in $(TASKS); do a=$$(echo $$t | cut -d_ -f2-); echo "##### $$t"; ./$$t/build/bin/$$a > $$t/results/$$a.txt 2>&1; done
	@echo "Отчёты программ и данные для графиков: taskN_*/results/"

# plots — построить графики скриптами taskN_*/plots/plot.py.
# Если у системного python3 есть matplotlib — используем его, иначе на NixOS берём его через nix-shell.
NIX_PY := nix-shell -p 'python3.withPackages(p: [p.matplotlib])' --run
PLOT_CMD := for t in $(PLOT_TASKS); do python3 $$t/plots/plot.py || exit 1; done
plots:
	@if python3 -c "import matplotlib" 2>/dev/null; then \
		$(PLOT_CMD); \
	elif command -v nix-shell >/dev/null 2>&1; then \
		echo "matplotlib не найден, запускаю через nix-shell..."; \
		$(NIX_PY) '$(PLOT_CMD)' 2>&1 | grep -v -e '^structuredAttrs' -e 'symlinks'; \
	else \
		echo "Нужен matplotlib: pip install matplotlib"; exit 1; \
	fi

# demo — всё сразу: тесты, программы, графики.
demo: test run plots
	@echo ""
	@echo "Готово:"
	@echo "  результаты и выводы  — taskN_*/results/<алгоритм>.txt"
	@echo "  графики              — taskN_*/plots/*.png"

# make task4 -> тесты и программа ДЗ 4 (номер задания -> папка).
task1: T := task1_newton
task2: T := task2_newton_system
task3: T := task3_linear_solvers
task4: T := task4_sphere_fall
task5: T := task5_bvp
task6: T := task6_poisson
task1 task2 task3 task4 task5 task6: build
	@echo "===== $(T): тесты ====="; ./$(T)/build/bin/$(ALG_$(T))_test 2>/dev/null | tail -1
	@echo "===== $(T): программа ====="; ./$(T)/build/bin/$(ALG_$(T)) 2>&1 | tee $(T)/results/$(ALG_$(T)).txt

# clean — удалить папки build со всеми собранными программами и скачанным GoogleTest.
clean:
	@for t in $(TASKS); do rm -rf $$t/build; done
