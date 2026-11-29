#include <pthread.h>

// Всё, что нужно потоку для обращения матрицы, — через аргумент, без глобальных переменных (требование 6).
typedef struct solve_args_ {
	double *a;
	double *x;
	int *permutation;
	int *swap;                  // общий массив n: номер столбца, переставленного на шаге i
	int *fail;                  // общий флаг: поток 0 нашёл вырожденность
	int n;
	int th;                     // номер потока: 0 .. nth - 1
	int nth;                    // число потоков
	double c;                   // порог вырожденности
	pthread_barrier_t *barrier;
	int res;                    // 1 — обратная найдена, 0 — матрица вырождена
} solve_args;

// Аргументы потока для нормы невязки ||AB - E||.
typedef struct residual_args_ {
	const double *a;
	const double *b;
	double *work;               // общий массив 2n: суммы по столбцам и строка произведения
	int n;
	int th;
	int nth;
	double res;                 // максимум сумм по столбцам своего блока
} residual_args;

int is_equal(double a, double b, double c);

double nrm(double *a, int n);

void *solve_thread(void *ptr);

void *residual_thread(void *ptr);
