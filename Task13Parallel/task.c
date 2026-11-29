#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <pthread.h>
#include "array_io.h"
#include "solve.h"

// clock() суммирует процессорное время всех потоков — для параллельной программы нужно астрономическое
static double get_full_time(void)
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return ts.tv_sec + ts.tv_nsec / 1e9;
}

static double residual(const double *a, const double *b, int n, int nth, double *work, pthread_t *tids, residual_args *rargs)
{
	int i;
	double mx = 0;
	for (i = 0; i < nth; i++)
	{
		rargs[i].a = a;
		rargs[i].b = b;
		rargs[i].work = work;
		rargs[i].n = n;
		rargs[i].th = i;
		rargs[i].nth = nth;
		rargs[i].res = 0;
		if (pthread_create(tids + i, 0, residual_thread, rargs + i))
		{
			printf("Cannot create thread %d\n", i);
			exit(4);
		}
	}
	for (i = 0; i < nth; i++)
	{
		pthread_join(tids[i], 0);
		if (rargs[i].res > mx)
			mx = rargs[i].res;
	}
	return mx;
}

int main(int argc, char *argv[])
{
	double *a = 0;
	double *x = 0;
	double *work = 0;
	int *permutation = 0;
	int *swap = 0;
	pthread_t *tids = 0;
	solve_args *sargs = 0;
	residual_args *rargs = 0;
	pthread_barrier_t barrier;
	int task = 13, n, p, nth, k, i, res, fail = 0;
	double t, c, r1 = 0.0, r2 = 0.0;
	char *name = 0;
	io_status ret;
	if (!((argc == 5 || argc == 6) && sscanf(argv[1], "%d", &n) == 1 && sscanf(argv[2], "%d", &p) == 1 && sscanf(argv[3], "%d", &nth) == 1 && sscanf(argv[4], "%d", &k) == 1 && (((k > 0 && k <= 4) && argc == 5) ||(k == 0 && argc == 6))))
	{
		printf("Usage: %s n m p k [name] \n", argv[0]);
		return 0;
	}
	if (n < 0)
	{
		printf("Error lenght! \n");
		return 1;
	}
	if (nth < 1)
	{
		printf("Error threads number! \n");
		return 1;
	}
	if (argc == 6)
		name = argv[5];
	a = (double *)malloc(n * n * sizeof(double));
	x = (double *)malloc(n * n * sizeof(double));
	permutation = (int *)malloc(n * sizeof(int));
	swap = (int *)malloc(n * sizeof(int));
	work = (double *)malloc(2 * n * sizeof(double));
	tids = (pthread_t *)malloc(nth * sizeof(pthread_t));
	sargs = (solve_args *)malloc(nth * sizeof(solve_args));
	rargs = (residual_args *)malloc(nth * sizeof(residual_args));
	if (!(a && x && permutation && swap && work && tids && sargs && rargs))
	{
		printf("Not enought memory!\n");
		free(a);
		free(x);
		free(permutation);
		free(swap);
		free(work);
		free(tids);
		free(sargs);
		free(rargs);
		return 2;
	}
	if (name)
	{
		ret = read_matrix(a, n, name);
		do
		{
			switch (ret)
			{
				case SUCCESS:
					continue;
				case ERROR_OPEN:
					printf ("Cannot open %s\n", name);
					break;
				case ERROR_READ:
					printf ("Cannot read %s\n", name);
					break;
			}
			free(a);
			free(x);
			free(permutation);
			free(swap);
			free(work);
			free(tids);
			free(sargs);
			free(rargs);
			return 3;
		}while(0);
	}
	else
	{
		init_matrix(a, n, k);
	}
	printf("Initial matrix a: \n");
	print_matrix(a, n, p);
	pthread_barrier_init(&barrier, 0, nth);
	t = get_full_time();
	c = 1e-16 * nrm(a, n);   // если главный элемент меньше этого значения, матрица считается вырожденной
	for (i = 0; i < nth; i++)
	{
		sargs[i].a = a;
		sargs[i].x = x;
		sargs[i].permutation = permutation;
		sargs[i].swap = swap;
		sargs[i].fail = &fail;
		sargs[i].n = n;
		sargs[i].th = i;
		sargs[i].nth = nth;
		sargs[i].c = c;
		sargs[i].barrier = &barrier;
		sargs[i].res = 0;
		if (pthread_create(tids + i, 0, solve_thread, sargs + i))
		{
			printf("Cannot create thread %d\n", i);
			return 4;   // выход из main завершает и уже созданные потоки, ждущие на барьере
		}
	}
	for (i = 0; i < nth; i++)
		pthread_join(tids[i], 0);
	t = get_full_time() - t;
	pthread_barrier_destroy(&barrier);
	res = sargs[0].res;
	if (res != 1)
	{
		printf("Error!\n");
		free(a);
		free(x);
		free(permutation);
		free(swap);
		free(work);
		free(tids);
		free(sargs);
		free(rargs);
		return 3;
	}

	printf("Result matrix: \n");
	print_matrix(x, n, p);
	if (name)
	{
		ret = read_matrix(a, n, name);
	}
	else
	{
		init_matrix(a, n, k);
	}
	if (n <= 4000)
	{
		r1 = residual(a, x, n, nth, work, tids, rargs);
		r2 = residual(x, a, n, nth, work, tids, rargs);
	}
	printf ("%s : Task = %d Res1 = %e Res2 = %e Elapsed = %.2f K = %d N = %d P = %d\n", argv[0], task, r1, r2, t, k, n, nth);
	free(a);
	free(x);
	free(permutation);
	free(swap);
	free(work);
	free(tids);
	free(sargs);
	free(rargs);
	return 0;
}
