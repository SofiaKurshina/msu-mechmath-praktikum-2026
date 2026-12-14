#include <pthread.h>

// Всё, что нужно потоку, — через аргумент, без глобальных переменных (требование 5).
typedef struct solve_args_ {
	double *a;                  // матрица n x n; на выходе — трёхдиагональная (диагональ и поддиагональ)
	double *x;                  // найденное собственное значение
	double *cs;                 // общий массив n: косинусы поворотов шага, затем диагональ T
	double *sn;                 // общий массив n: синусы поворотов шага, затем квадраты поддиагонали T
	double eps;                 // точность
	int n;
	int l;                      // номер искомого собственного значения по возрастанию: 1 .. n
	int th;                     // номер потока: 0 .. nth - 1
	int nth;                    // число потоков
	pthread_barrier_t *barrier;
	int its;                    // число шагов бисекции
	double t1;                  // момент окончания приведения к трёхдиагональному виду
} solve_args;

double get_full_time(void);

int sign_changes(int n, const double *d, const double *e2, double lambda);

int bisection(int n, const double *a, double *x, double eps, int l, double *d, double *e2);

void *solve_thread(void *ptr);
