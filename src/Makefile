CC=g++
SRC=s21_matrix_oop.cpp
GCOV_FLAGS=-fprofile-arcs -ftest-coverage
FLAGS=-Wall -Wextra -Werror -std=c++17 -lgtest -lgtest_main -lpthread

all: s21_matrix_oop.a

s21_matrix_oop.a:
	$(CC) -c $(SRC)
	ar rc s21_matrix_oop.a *.o
	ranlib s21_matrix_oop.a

test:
	$(CC) $(SRC) test.cpp $(FLAGS) $(GCOV_FLAGS) -o test
	./test

clean:
	rm -rf *.o *.gch *.a *.out test *.gcno *.gcda *.info html_report

style:
	clang-format --style=google -i $(SRC) *.h *.cpp
	clang-format --style=google -n $(SRC) *.h *.cpp