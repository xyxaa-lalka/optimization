#include <stdio.h>
#include "vec2d.h"

#define ABS(x) (((x) >= 0) ? (x) : -(x))

double f(struct vec2d x)
{
    /* 3x^2_1 + 0.4x_1x_2 + 5x^2_2 */
    return 6*x.x[0]*x.x[0] + 0.6*x.x[0]*x.x[1] + x.x[1]*x.x[1];
}

struct vec2d grad_f(struct vec2d x)
{
    struct vec2d grad;
    double dx1, dx2;
    dx1 = 12*x.x[0] + 0.6*x.x[1]; 
    dx2 = 0.6*x.x[0] + 2*x.x[1];
    grad.x[0] = dx1;
    grad.x[1] = dx2;
    return grad;
}

#ifdef DEBUG
void print_vec(const char* label, struct vec2d vec)
{
    printf("%s: (x_1 = %f, x_2 = %f)\n", label, vec.x[0], vec.x[1]);
}
#endif

struct vec2d grad_decent(double (*fptr)(struct vec2d),
                         struct vec2d x, struct vec2d eps, 
                         double t, int *iter)
{
    int k = 0;
    static const int limit_of_iterations = 10;
    struct vec2d grad;
    struct vec2d x_n;
    double f_k, f_kn;
    double norm;
    char is_sectry = 0;
    
#ifdef DEBUG
    puts("** Шаг 1.** Задать x^0, eps1, eps2, M - предельное число итераций");
    printf("x^0: (x_1 = %f, x_2 = %f)\n", x.x[0], x.x[1]);
    printf("eps1 = %f, eps2 = %f, M = %d\n", eps.x[0], eps.x[1], limit_of_iterations);
    puts("** Шаг 2.** Положить k = 0");
#endif

    f_k = (*fptr)(x);
    
    while(1) {
#ifdef DEBUG
        printf("\n** Шаг 3.** Вычислить grad f(x^k)\n");
#endif
        k++;
        grad = grad_f(x);
        norm = norm2d(grad);
        
#ifdef DEBUG
        printf("k = %d\n", k);
        print_vec("x^k", x);
        printf("f(x^k) = %f\n", f_k);
        print_vec("grad f(x^k)", grad);
        printf("||grad f(x^k)|| = %f\n", norm);
        
        printf("** Шаг 4.** Проверить выполнение критерия окончания ||grad f(x^k)|| < eps1\n");
#endif
        if(norm < eps.x[0]) {
#ifdef DEBUG
            printf(" Критерий выполнен: ||grad f(x^k)|| = %f < eps1 = %f\n", norm, eps.x[0]);
            printf(" Расч