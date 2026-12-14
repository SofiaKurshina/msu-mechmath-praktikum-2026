#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>
#include "array_io.h"
#include "solve.h"

int main(int argc, char *argv[])
{
	double *a = 0;
	double *x = 0;
	double *cs = 0;
	double *sn = 0;
	pthread_t *tids = 0;
	solve_args *sargs = 0;
	pthread_barrier_t barrier;
	int task = 6, n, p, nth, l, k, i;
	double eps, t, t1, t2;
	char *name = 0;
	io_status ret;
	if (!((argc == 7 || argc == 8) && sscanf(argv[1], "%d", &n) == 1 && sscanf(argv[2], "%d", &p) == 1 && sscanf(argv[3], "%d", &nth) == 1 && sscanf(argv[4], "%lf", &eps) == 1 && sscanf(argv[5], "%d", &l) == 1 && sscanf(argv[6], "%d", &k) == 1 && (((k > 0 && k <= 4) && argc == 7) ||(k == 0 && argc == 8))))
	{
		printf("Usage: %s n m p eps l k [name] \n", argv[0]);
		return 0;
	}
	if (n < 1)
	{
		printf("Error lenght! \n");
		return 1;
	}
	if (nth < 1)
	{
		printf("Error threads number! \n");
		return 1;
	}
	if (!(eps > 0))
	{
		printf("Error eps! \n");
		return 1;
	}
	if (l < 1 || l > n)
	{
		printf("Error eigenvalue number! \n");
		return 1;
	}
	if (argc == 8)
		name = argv[7];
	a = (double *)malloc(n * n * sizeof(double));
	x = (double *)malloc(sizeof(double));
	cs = (double *)malloc(n * sizeof(double));
	sn = (double *)malloc(n * sizeof(double));
	tids = (pthread_t *)malloc(nth * sizeof(pthread_t));
	sargs = (solve_args *)malloc(nth * sizeof(solve_args));
	if (!(a && x && cs && sn && tids && sargs))
	{
		printf("Not enought memory!\n");
		free(a);
		free(x);
		free(cs);
		free(sn);
		free(tids);
		free(sargs);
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
			free(cs);
			free(sn);
			free(tids);
			free(sargs);
			return 3;
		}while(0);
		if (!is_symmetric(a, n))
		{
			printf("Matrix is not symmetric!\n");
			free(a);
			free(x);
			free(cs);
			free(sn);
			free(tids);
			free(sargs);
			return 3;
		}
	}
	else
	{
		init_matrix(a, n, k);
	}
	printf("Initial matrix a: \n");
	print_matrix(a, n, n, p);
	pthread_barrier_init(&barrier, 0, nth);
	t = get_full_time();
	for (i = 0; i < nth; i++)
	{
		sargs[i].a = a;
		sargs[i].x = x;
		sargs[i].cs = cs;
		sargs[i].sn = sn;
		sargs[i].eps = eps;
		sargs[i].n = n;
		sargs[i].l = l;
		sargs[i].th = i;
		sargs[i].nth = nth;
		sargs[i].barrier = &barrier;
		sargs[i].its = 0;
		sargs[i].t1 = 0;
		if (pthread_create(tids + i, 0, solve_thread, sargs + i))
		{
			printf("Cannot create thread %d\n", i);
			return 4;   // выход из main завершает и уже созданные потоки, ждущие на барьере
		}
	}
	for (i = 0; i < nth; i++)
		pthread_join(tids[i], 0);
	t2 = get_full_time();
	pthread_barrier_destroy(&barrier);
	t1 = sargs[0].t1 - t;      // приведение к трёхдиагональному виду
	t2 = t2 - sargs[0].t1;     // бисекция
	printf("Eigenvalue %d: \n", l);
	print_matrix(x, 1, 1, p);
	// Невязки в инвариантах (требование 7) не выводятся: найдено одно собственное значение из n
	printf ("%s : Task = %d Lambda = %.16e Its = %d Elapsed1 = %.2f Elapsed2 = %.2f K = %d N = %d L = %d P = %d\n", argv[0], task, x[0], sargs[0].its, t1, t2, k, n, l, nth);
	free(a);
	free(x);
	free(cs);
	free(sn);
	free(tids);
	free(sargs);
	return 0;
}
