#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "array_io.h"

io_status read_matrix(double *a, int n, const char *name)
{
	int i, j;
	FILE *fp;
	if (!(fp = fopen(name, "r")))
		return ERROR_OPEN;
	for (i = 0; i < n; i++)
	{
		for (j = 0; j < n; j++)
		{
			if (fscanf(fp, "%lf", a + i * n + j) != 1)
			{
				fclose(fp);
				return ERROR_READ;
			}
		}
	}
	fclose(fp);
	return SUCCESS;
}

// Печать l x n матрицы, не более m строк и столбцов (требование 6): и исходная матрица, и найденные собственные значения
void print_matrix(const double *a, int l, int n, int m)
{
	int lp = (l > m ? m : l);
	int np = (n > m ? m : n);
	int i, j;
	for (i = 0; i < lp; i++)
	{
		for (j = 0; j < np; j++)
			printf(" %10.3e", a[i * n + j]);
		printf("\n");
	}
}

int max(int m, int n)
{
	if (n > m)
		return n;
	return m;
}

double f1(int n, int i, int j)
{
	i++;
	j++;
	return n - max(i, j) + 1;
}

double f2(int n, int i, int j)
{
	(void)n;
	if (i == j)
		return 2;
	if (abs(i - j) == 1)
		return -1;
	return 0;
}

double f3(int n, int i, int j)
{
	i++;
	j++;
	if (i == j && i < n)
		return 1;
	if (j == n)
		return i;
	if (i == n)
		return j;
	return 0;
}

double f4(int n, int i, int j)
{
	(void)n;
	i++;
	j++;
	return 1. / (i + j - 1);
}

void init_matrix(double *a, int n, int k)
{
	double (*f[])(int, int, int) = {f1, f2, f3, f4};
	double (*q)(int, int, int);
	int i, j;
	q = f[k-1];
	for (i = 0; i < n; i++)
		for (j = 0; j < n; j++)
			a[i * n + j] = (*q)(n, i, j);
}

double nrm(const double *a, int n) // Вычисление нормы матрицы
{
	int i, j;
	double sm = 0, mx = 0;
	for (i = 0; i < n; i++)
	{
		sm = 0;
		for (j = 0; j < n; j++)
		{
			sm += fabs(a[i * n + j]);
		}
		if (sm > mx)
			mx = sm;
	}
	return mx;
}

// Метод — только для симметричных матриц; матрица из файла может быть несимметричной.
// Допуск относительно нормы: значения, записанные в файл с округлением, не должны отбрасываться
int is_symmetric(const double *a, int n)
{
	int i, j;
	double c = 1e-14 * nrm(a, n);
	for (i = 0; i < n; i++)
		for (j = 0; j < i; j++)
			if (fabs(a[i * n + j] - a[j * n + i]) > c)
				return 0;
	return 1;
}
