#include "io_status.h"

io_status read_matrix(double *a, int n, const char *name);

void print_matrix(const double *a, int l, int n, int m);

int max(int m, int n);

double f1(int n, int i, int j);

double f2(int n, int i, int j);

double f3(int n, int i, int j);

double f4(int n, int i, int j);

void init_matrix(double *a, int n, int k);

double nrm(const double *a, int n);

int is_symmetric(const double *a, int n);
