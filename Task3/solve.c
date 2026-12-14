#include <stdio.h>
#include <math.h>
#include <time.h>
#include "solve.h"

// clock() суммирует процессорное время всех потоков — для параллельной программы нужно астрономическое
double get_full_time(void)
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return ts.tv_sec + ts.tv_nsec / 1e9;
}

// Углы поворотов шага k: поворот в плоскости (k + 1, j) обнуляет a[j][k], j = k + 2 .. n - 1.
// Углы зависят только от столбца k, поэтому их за O(n) считает один поток заранее,
// а применение поворотов к остальной матрице — O(n^2) на шаг — делится между потоками
static void rotations(double *a, int n, int k, double *cs, double *sn)
{
	int j;
	double x = a[(k + 1) * n + k], y, r;
	for (j = k + 2; j < n; j++)
	{
		y = a[j * n + k];
		// sqrt(x^2 + y^2) с делением на max(|x|, |y|): квадраты элементов порядка 1e-200 или 1e+200 обратились бы в 0 или бесконечность
		r = (fabs(x) > fabs(y) ? fabs(x) : fabs(y));
		if (r > 0)
			r *= sqrt((x / r) * (x / r) + (y / r) * (y / r));
		// при y = 0 поворот не нужен: cs = 1, sn = 0 (при x < 0 формулы дали бы cs = -1 — лишнюю смену знака)
		if ((y > 0 || y < 0) && r > 0)
		{
			cs[j] = x / r;
			sn[j] = -y / r;
			x = r;
		}
		else
		{
			cs[j] = 1;
			sn[j] = 0;
		}
		// столбец и строка k после шага известны заранее: их повороты не применяются
		a[j * n + k] = 0;
		a[k * n + j] = 0;
	}
	a[(k + 1) * n + k] = x;
	a[k * n + k + 1] = x;
}

static int is_identity(double s)
{
	return !(s > 0 || s < 0);   // поворот на нулевой угол ничего не меняет (у трёхдиагональных и разреженных матриц таких много)
}

// Умножение слева (строки k + 1 и j) на столбцах c0 .. c1 - 1. Столбцы независимы, поэтому
// у каждого потока свой кусок столбцов; кусок строки k + 1 всё время лежит в кэше,
// а строки j читаются подряд
static void rotate_rows(double *a, int n, int k, const double *cs, const double *sn, int c0, int c1)
{
	int j, c;
	double *top = a + (k + 1) * n;
	for (j = k + 2; j < n; j++)
	{
		double *row = a + j * n;
		double cj = cs[j], sj = sn[j], u, v;
		if (is_identity(sj))
			continue;
		for (c = c0; c < c1; c++)
		{
			u = top[c];
			v = row[c];
			top[c] = cj * u - sj * v;
			row[c] = sj * u + cj * v;
		}
	}
}

// Умножение справа (столбцы k + 1 и j) в строках r0 .. r1 - 1. Строки независимы;
// элемент a[r][k + 1] накапливается в регистре: u = c u - s v — цепочка зависимых операций,
// её скорость ограничена задержкой умножения и сложения, а не памятью. Поэтому строки идут
// четвёрками — четыре независимые цепочки выполняются одновременно
// (замер при n = 2000, p = 1: 8,9 с по одной строке, 6,4 с четвёрками; восьмёрками не быстрее)
static void rotate_columns(double *a, int n, int k, const double *cs, const double *sn, int r0, int r1)
{
	int r, j;
	for (r = r0; r + 4 <= r1; r += 4)
	{
		double *w0 = a + r * n, *w1 = w0 + n, *w2 = w1 + n, *w3 = w2 + n;
		double u0 = w0[k + 1], u1 = w1[k + 1], u2 = w2[k + 1], u3 = w3[k + 1], v, c, s;
		for (j = k + 2; j < n; j++)
		{
			if (is_identity(sn[j]))
				continue;
			c = cs[j];
			s = sn[j];
			v = w0[j]; w0[j] = s * u0 + c * v; u0 = c * u0 - s * v;
			v = w1[j]; w1[j] = s * u1 + c * v; u1 = c * u1 - s * v;
			v = w2[j]; w2[j] = s * u2 + c * v; u2 = c * u2 - s * v;
			v = w3[j]; w3[j] = s * u3 + c * v; u3 = c * u3 - s * v;
		}
		w0[k + 1] = u0; w1[k + 1] = u1; w2[k + 1] = u2; w3[k + 1] = u3;
	}
	for (; r < r1; r++)
	{
		double *row = a + r * n;
		double u = row[k + 1], v;
		for (j = k + 2; j < n; j++)
		{
			if (is_identity(sn[j]))
				continue;
			v = row[j];
			row[j] = sn[j] * u + cs[j] * v;
			u = cs[j] * u - sn[j] * v;
		}
		row[k + 1] = u;
	}
}

// Число собственных значений трёхдиагональной матрицы T, меньших lambda, — число перемен знака
// в последовательности главных миноров D_0 = 1, D_1, ..., D_n матрицы T - lambda E:
// D_i = (d_i - lambda) D_{i-1} - e_{i-1}^2 D_{i-2}.
// Хранится пара (D_{i-1}, D_i), делённая на общий множитель: знаки те же, а переполнения
// и исчезновения порядка при больших n нет
int sign_changes(int n, const double *d, const double *e2, double lambda)
{
	int i, cnt = 0, ps = 1, s;
	double x = 0, y = 1, z, m;
	for (i = 0; i < n; i++)
	{
		if (i > 0 && !(e2[i - 1] > 0))
		{
			// e_{i-1} = 0: T распалась на блоки, перемены знака считаются в каждом блоке от D = 1;
			// иначе нулевой минор верхнего блока обнулил бы все следующие
			x = 0;
			y = 1;
			ps = 1;
		}
		z = (d[i] - lambda) * y - (i > 0 ? e2[i - 1] * x : 0);
		if (z < 0)
			s = -1;
		else if (z > 0)
			s = 1;
		else
			s = ps;             // нулевой минор — со знаком предыдущего: считаются значения строго меньше lambda
		if (s != ps)
			cnt++;
		ps = s;
		x = y;
		y = z;
		m = (fabs(x) > fabs(y) ? fabs(x) : fabs(y));
		if (m > 0)
		{
			x /= m;
			y /= m;
		}
	}
	return cnt;
}

// Бисекция l-го по возрастанию собственного значения трёхдиагональной матрицы,
// записанной в a (диагональ и поддиагональ). d, e2 — дополнительные векторы длины n.
// Возвращает число шагов
int bisection(int n, const double *a, double *x, double eps, int l, double *d, double *e2)
{
	int i, its = 0;
	double lo, hi, mid, nm = 0, s, e;
	for (i = 0; i < n; i++)
	{
		s = fabs(a[i * n + i]) + (i < n - 1 ? fabs(a[(i + 1) * n + i]) : 0) + (i > 0 ? fabs(a[i * n + i - 1]) : 0);
		if (s > nm)
			nm = s;
	}
	if (!(nm > 0))
	{
		x[0] = 0;               // T = 0: все собственные значения нулевые
		return 0;
	}
	// Бисекция — для T / ||T||: иначе квадраты поддиагонали у матриц с элементами ~1e-200 обратились бы в 0
	for (i = 0; i < n; i++)
	{
		d[i] = a[i * n + i] / nm;
		e = (i < n - 1 ? a[(i + 1) * n + i] / nm : 0);
		e2[i] = e * e;
	}
	// По Гершгорину все собственные значения T / ||T|| в [-1, 1]; запас — чтобы lambda = 1 было строго левее hi.
	// Инвариант: меньше lo — менее l собственных значений, меньше hi — не менее l
	lo = -(1 + 1e-10);
	hi = 1 + 1e-10;
	// Точность — относительно ||T||: абсолютная eps при больших ||A|| недостижима в double,
	// а погрешность приведения к трёхдиагональному виду и так порядка 1e-16 ||A||
	while (hi - lo > eps)
	{
		mid = 0.5 * (lo + hi);
		if (!(mid > lo && mid < hi))
			break;              // между lo и hi нет чисел double: точнее не получится
		its++;
		if (sign_changes(n, d, e2, mid) < l)
			lo = mid;
		else
			hi = mid;
	}
	x[0] = 0.5 * (lo + hi) * nm;
	return its;
}

/*
 * Распределение работы:
 * шаг k приведения к трёхдиагональному виду — поток 0 считает углы (O(n)), затем все потоки
 * применяют повороты слева, каждый к своему куску столбцов k + 1 .. n - 1, и после барьера —
 * справа, каждый к своему куску строк. Кусок — сплошной, равная доля активной части,
 * поэтому нагрузка остаётся равной при её сужении. Каждый элемент вычисляется теми же
 * операциями в том же порядке при любом числе потоков — результат от p не зависит.
 * Бисекция — O(n) на шаг, её выполняет поток 0.
 */
void *solve_thread(void *ptr)
{
	solve_args *s = (solve_args *)ptr;
	double *a = s->a;
	int n = s->n, th = s->th, nth = s->nth;
	int k, len, b0, b1;
	for (k = 0; k < n - 2; k++)
	{
		if (th == 0)
			rotations(a, n, k, s->cs, s->sn);
		pthread_barrier_wait(s->barrier);
		len = n - k - 1;
		b0 = k + 1 + len * th / nth;
		b1 = k + 1 + len * (th + 1) / nth;
		rotate_rows(a, n, k, s->cs, s->sn, b0, b1);
		pthread_barrier_wait(s->barrier);
		rotate_columns(a, n, k, s->cs, s->sn, b0, b1);
		pthread_barrier_wait(s->barrier);
	}
	if (th == 0)
	{
		s->t1 = get_full_time();
		s->its = bisection(n, a, s->x, s->eps, s->l, s->cs, s->sn);
	}
	return 0;
}
