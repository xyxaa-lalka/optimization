#ifdef DEBUG
#include <stdio.h>
#endif

double bisection(double (*fptr)(double), double a,
                 double b, double eps, int *iter)
{
    int k = 0;
    double x, y, z, f_x, f_z, f_y;
    x = (a + b) / 2;
    y = a + (b - a) / 4;
    z = b - (b - a) / 4;
    f_x = (*fptr)(x);
    f_y = (*fptr)(y);
    f_z = (*fptr)(z);
    while((b - a) > eps) {
        k++;
#ifdef DEBUG
        printf("Iteration k=%d, mod_L=%f\n", k, (b - a));
        printf("a=%f, y=%f, z=%f, b=%f\n", a, y, z, b);
        printf("x*=%f, f(y)=%f, f(x*)=%f, f(z)=%f\n\n", x, f_y, f_x, f_z);
#endif
        if(f_y < f_x) {
            b = x;
            x = y;      
            y = a + (b - a) / 4;
            z = b - (b - a) / 4;
            f_x = f_y;
            f_y = (*fptr)(y);
            f_z = (*fptr)(z);
        } else if(f_z < f_x) {
            a = x;
            x = z;
            y = a + (b - a) / 4;
            z = b - (b - a) / 4;
            f_x = f_z;
            f_y = (*fptr)(y);
            f_z = (*fptr)(z);
        } else {
            a = y;
            b = z;
            y = a + (b - a) / 4;
            z = b - (b - a) / 4;
            f_y = (*fptr)(y);
            f_z = (*fptr)(z);
        }
        x = (a + b) / 2;
    }
    if(iter)
        *iter = k;
    return x;
}
