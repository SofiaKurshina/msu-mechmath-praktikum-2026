#include <stdio.h>
#include <stdlib.h>
#include "solve.h"
#include "array_io.h"
#include <math.h>

// Шагов прямого хода в одном блоке и строк X в одной группе обратного хода:
// строка, обработанная за блок, читается из памяти один раз, а не BLOCK раз
// (подобрано замером при n = 2000 на 4 ядрах: 16 / 32 / 64 строк, куски 128 / 256)
#define BLOCK 32
// Ширина куска столбцов: BLOCK строк такой ширины (32 КБ) помещаются в кэш L1
#define CHUNK 128

int is_equal(double a, double b, double c)
{
    return fabs(a - b) <= c;
}

double nrm(double *a, int n) // Вычисление нормы матрицы
{
	int i, j;
	double sm = 0, mx = 0;
	for (j = 0; j < n; j++)
	{
		sm = 0;
		for (i = 0; i < n; i++)
		{
			sm += fabs(a[i * n + j]);
		}
		if (sm > mx)
			mx = sm;
	}
	return mx;
}

// Шаги i0 .. i1 - 1 в строке k матрицы m (A или X) на столбцах c0 .. c1 - 1; множители — в a[k][i0 .. i1 - 1].
// Для каждого элемента вычитания идут по возрастанию шага — как в последовательной версии
static void update_chunk(double *m, const double *a, int n, int k, int i0, int i1, int c0, int c1)
{
	int i, j;
	double el;
	double *row = m + k * n;
	for (i = i0; i < i1; i++)
	{
		const double *piv = m + i * n;
		el = a[k * n + i];
		for (j = c0; j < c1; j++)
		{
			row[j] -= el * piv[j];
		}
	}
}

// Шаг i исключения в строке k по уже нормированной строке i — те же операции, что в последовательной версии
static void eliminate_row(double *a, double *x, int n, int k, int i)
{
	int j;
	int step1 = k * n, step2 = i * n;
	double el = a[step1 + i];
	for (j = 0; j < i; j++)
	{
		x[step1 + j] -= el * x[step2 + j];
	}
	for (j = i; j < n; j++)
	{
		a[step1 + j] -= el * a[step2 + j];
		x[step1 + j] -= el * x[step2 + j];
	}
}

// Перестановка столбцов i и mx_j в строке k матрицы A
static void swap_columns(double *a, int n, int k, int i, int mx_j)
{
	double el = a[k * n + i];
	a[k * n + i] = a[k * n + mx_j];
	a[k * n + mx_j] = el;
}

/*
 * Распределение работы:
 *  - прямой ход идёт блоками по BLOCK шагов. Ведущие строки блока обрабатывает поток 0
 *    (это O(BLOCK * n) операций на шаг против O(n^2) у остальных строк); затем каждый поток
 *    применяет к своим строкам (циклически: строка k у потока k % nth) все перестановки
 *    столбцов блока и все BLOCK шагов исключения подряд — строка остаётся в кэше,
 *    поэтому обмен с памятью уменьшается в BLOCK раз. Два барьера на блок;
 *  - обратный ход: столбцы X делятся на сплошные блоки — столбцы X независимы,
 *    поэтому обратный ход идёт без синхронизации.
 * Перестановки столбцов затрагивают только столбцы с номером не меньше текущего шага, а шаг
 * исключения читает лишь свой столбец, поэтому перестановки блока можно выполнить в строке
 * заранее: порядок арифметических операций для каждого элемента — как в последовательной версии.
 */
void *solve_thread(void *ptr)
{
	solve_args *arg = (solve_args *)ptr;
	double *a = arg->a;
	double *x = arg->x;
	int *permutation = arg->permutation;
	int *swap = arg->swap;
	int n = arg->n, th = arg->th, nth = arg->nth;
	int i, j, k, i0, i1, g0, g1, c0, c1, j0, j1, tmp, step1, step2, mx_j;
	double mx, el, c = arg->c;

	for (i = th; i < n; i += nth)
	{
		for (j = 0; j < n; j++)
		{
			x[i * n + j] = (i == j);
		}
		permutation[i] = i;
	}
	// перестановку меняет поток 0, в том числе чужие её элементы
	pthread_barrier_wait(arg->barrier);

	// Прямой ход Гаусса (привожу матрицу к верхнетреугольному виду)
	for (i0 = 0; i0 < n; i0 += BLOCK)
	{
		i1 = (i0 + BLOCK < n ? i0 + BLOCK : n);
		// Ведущие строки блока: поток 0 выполняет для них шаги i0 .. i1 - 1 последовательно
		if (th == 0)
		{
			for (i = i0; i < i1; i++)
			{
				step2 = i * n;
				mx = a[step2 + i];
				mx_j = i;
				for (j = i + 1; j < n; j++)
				{
					el = a[step2 + j];
					if (fabs(el) > fabs(mx))
					{
						mx = el;
						mx_j = j;
					}
				}
				if (fabs(mx) <= c)
				{
					*arg->fail = 1;
					break;
				}
				swap[i] = mx_j;
				if (mx_j != i)
				{
					for (k = i0; k < i1; k++)
					{
						swap_columns(a, n, k, i, mx_j);
					}
					tmp = permutation[i];
					permutation[i] = permutation[mx_j];
					permutation[mx_j] = tmp;
				}
				for (j = 0; j < i; j++)
				{
					x[step2 + j] /= mx;
				}
				for (j = i; j < n; j++)
				{
					a[step2 + j] /= mx;
					x[step2 + j] /= mx;
				}
				for (k = i + 1; k < i1; k++)
				{
					eliminate_row(a, x, n, k, i);
				}
			}
		}
		// ведущие строки и номера переставленных столбцов готовы — их читают все
		pthread_barrier_wait(arg->barrier);
		if (*arg->fail)
		{
			arg->res = 0; // флаг видят все потоки после одного и того же барьера — никто не останется ждать
			return 0;
		}
		// (а) в своих строках — перестановки столбцов блока; в строках ниже блока — ещё и множители:
		// шаги блока на столбцах i0 .. i1 - 1, множитель шага i остаётся на месте a[k][i]
		for (k = th; k < n; k += nth)
		{
			if (k >= i0 && k < i1)
				continue;
			step1 = k * n;
			for (i = i0; i < i1; i++)
			{
				if (swap[i] != i)
					swap_columns(a, n, k, i, swap[i]);
			}
			if (k >= i1)
			{
				for (i = i0; i < i1; i++)
				{
					el = a[step1 + i];
					step2 = i * n;
					for (j = i + 1; j < i1; j++)
					{
						a[step1 + j] -= el * a[step2 + j];
					}
				}
			}
		}
		// (б) остальные столбцы A (j >= i1) и все столбцы X — кусками по CHUNK: кусок ведущих строк
		// лежит в кэше, пока по нему проходят все строки потока
		for (c0 = i1; c0 < n; c0 += CHUNK)
		{
			c1 = (c0 + CHUNK < n ? c0 + CHUNK : n);
			for (k = i1 + (th - i1 % nth + nth) % nth; k < n; k += nth)
			{
				update_chunk(a, a, n, k, i0, i1, c0, c1);
			}
		}
		for (c0 = 0; c0 < n; c0 += CHUNK)
		{
			c1 = (c0 + CHUNK < n ? c0 + CHUNK : n);
			for (k = i1 + (th - i1 % nth + nth) % nth; k < n; k += nth)
			{
				update_chunk(x, a, n, k, i0, i1, c0, c1);
			}
		}
		// на месте множителя — то же значение, что оставляет последовательная версия
		for (k = i1 + (th - i1 % nth + nth) % nth; k < n; k += nth)
		{
			step1 = k * n;
			for (i = i0; i < i1; i++)
			{
				el = a[step1 + i];
				a[step1 + i] = el - el * a[i * n + i];
			}
		}
		// следующий блок меняет ведущие строки и swap, которые сейчас читают другие
		pthread_barrier_wait(arg->barrier);
	}

	// Обратный ход метода Гаусса (обнуляю элементы над диагональю) — по своему блоку столбцов X.
	// Строки X идут группами по BLOCK снизу вверх, столбцы — кусками по CHUNK; для каждого
	// элемента x[i][j] вычитаемые слагаемые идут по убыванию k, как в последовательной версии
	j0 = n * th / nth;
	j1 = n * (th + 1) / nth;
	for (g1 = n; g1 > 0; g1 -= BLOCK)
	{
		g0 = (g1 - BLOCK > 0 ? g1 - BLOCK : 0);
		for (c0 = j0; c0 < j1; c0 += CHUNK)
		{
			c1 = (c0 + CHUNK < j1 ? c0 + CHUNK : j1);
			// вклад уже готовых строк k >= g1
			for (k = n - 1; k >= g1; k--)
			{
				step2 = k * n;
				for (i = g1 - 1; i >= g0; i--)
				{
					step1 = i * n;
					el = a[step1 + k];
					for (j = c0; j < c1; j++)
					{
						x[step1 + j] -= el * x[step2 + j];
					}
				}
			}
			// внутри группы — обычный обратный ход
			for (k = g1 - 1; k > g0; k--)
			{
				step2 = k * n;
				for (i = k - 1; i >= g0; i--)
				{
					step1 = i * n;
					el = a[step1 + k];
					for (j = c0; j < c1; j++)
					{
						x[step1 + j] -= el * x[step2 + j];
					}
				}
			}
		}
	}
	// переставлять строки X можно только когда все блоки столбцов готовы
	pthread_barrier_wait(arg->barrier);
	// Восстанавливаю правильный порядок строк обратной матрицы: O(n^2) против O(n^3) всего
	// алгоритма, поэтому делает один поток — так не нужна копия перестановки на каждый поток
	if (th == 0)
	{
		k = -1;
		for (i = 0; i < n; i++)
		{
			while (i != k)
			{
				k = permutation[i];
				step1 = k * n;
				step2 = i * n;
				for (j = 0; j < n; j++)
				{
					el = x[step1 + j];
					x[step1 + j] = x[step2 + j];
					x[step2 + j] = el;
				}
				permutation[i] = permutation[k];
				permutation[k] = k;
			}
		}
	}
	arg->res = 1; // Ура! Нашли обратную матрицу
	return 0;
}

/*
 * Норма невязки ||AB - E|| (максимум сумм модулей по столбцам) по своему блоку столбцов.
 * Произведение считается построчно в буфер длины блока: B читается по строкам (подряд в памяти),
 * а порядок сложения для каждого элемента тот же, что в последовательной r() — результат совпадает.
 */
void *residual_thread(void *ptr)
{
	residual_args *arg = (residual_args *)ptr;
	const double *a = arg->a;
	const double *b = arg->b;
	int n = arg->n, th = arg->th, nth = arg->nth;
	int i, j, k, j0, j1;
	double *colsum = arg->work;
	double *row = arg->work + n;
	double el, mx = 0;

	j0 = n * th / nth;
	j1 = n * (th + 1) / nth;
	for (j = j0; j < j1; j++)
	{
		colsum[j] = 0;
	}
	for (i = 0; i < n; i++)
	{
		for (j = j0; j < j1; j++)
		{
			row[j] = 0;
		}
		for (k = 0; k < n; k++)
		{
			el = a[i * n + k];
			for (j = j0; j < j1; j++)
			{
				row[j] += el * b[k * n + j];
			}
		}
		if (i >= j0 && i < j1)
		{
			row[i] -= 1.0;
		}
		for (j = j0; j < j1; j++)
		{
			colsum[j] += fabs(row[j]);
		}
	}
	for (j = j0; j < j1; j++)
	{
		if (colsum[j] > mx)
			mx = colsum[j];
	}
	arg->res = mx;
	return 0;
}
