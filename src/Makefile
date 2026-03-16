CC = gcc
FLAGS = -Wall -Werror -Wextra --std=c11
LIBS = -lcheck -lsubunit -lm -lgcov
FUNC_FILES_C = *.c
FUNC_FILES_O = *.o
CHECKFLAGS = $(shell pkg-config --cflags --libs check)
GCOVFLAGS = -fprofile-arcs -ftest-coverage
LIBNAME = s21_matrix.a
GLFLAGS = --coverage

all: s21_matrix.a

build_object_files:
	$(CC) $(FLAGS) $(GCOVFLAGS) $(GLFLAGS) -c $(FUNC_FILES_C)

build_library:
	ar rcs $(LIBNAME) $(FUNC_FILES_O)

s21_matrix.a:
	$(CC) -g $(FLAGS) -c $(FUNC_FILES_C)
	make build_library
	rm -rf *.o

test: all
	$(CC) -g $(FLAGS) $(GCOVFLAGS) $(GLFLAGS) tests/test_matrix.c s21_matrix.a $(CHECKFLAGS) -o matrix_test
	./matrix_test

valgrind: test
	valgrind --trace-children=yes --track-fds=yes --track-origins=yes --leak-check=full --show-leak-kinds=all ./matrix_test

gcov_report: clean build_object_files build_library test
	lcov --capture --directory . --output-file coverage.info
	lcov --remove coverage.info --output-file coverage_filtered.info
	genhtml coverage_filtered.info --output-directory coverage_report
	xdg-open coverage_report/index.html

clean:
	rm -f *.o
	rm -f *.gcno
	rm -f *.gcov
	rm -f *.gcda
	rm -f *.a
	rm -f *.info
	rm -f *.html
	rm -f *.css
	rm -f *_test

rebuild:
	make clean
	make

