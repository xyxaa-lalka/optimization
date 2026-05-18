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
            printf(" Расчёт закончен, x* = x^k\n");
#endif
            break; 
        }
#ifdef DEBUG
        else {
            printf(" Критерий не выполнен: ||grad f(x^k)|| = %f >= eps1 = %f\n", norm, eps.x[0]);
        }
        
        printf("** Шаг 5.** Проверить выполнение неравенства k >= M\n");
#endif
        if(k >= limit_of_iterations) {
#ifdef DEBUG
            printf(" Неравенство выполнено: k = %d >= M = %d\n", k, limit_of_iterations);
            printf(" Расчёт окончен: x* = x^k\n");
#endif
            break;
        }
#ifdef DEBUG
        else {
            printf(" Неравенство не выполнено: k = %d < M = %d\n", k, limit_of_iterations);
        }
        
        printf("** Шаг 6.** Задать величину  Шага t_k = %f\n", t);
#endif

        while(1) {
#ifdef DEBUG
            printf("** Шаг 7.** Вычислить x^(k+1) = x^k - t_k * grad f(x^k)\n");
#endif
            x_n = sub2d(x, scale2d(grad, t));
            f_kn = (*fptr)(x_n);
            
#ifdef DEBUG
            print_vec("x^(k+1)", x_n);
            printf("f(x^(k+1)) = %f\n", f_kn);
            printf("f(x^(k+1)) - f(x^k) = %f\n", f_kn - f_k);
            
            printf("** Шаг 8.** Проверить выполнение условия f(x^(k+1)) - f(x^k) < 0\n");
#endif
            if(f_kn - f_k >= 0) {
#ifdef DEBUG
                printf(" Условие не выполнено: f(x^(k+1)) - f(x^k) = %f >= 0\n", f_kn - f_k);
                printf(" Положить t_k = t_k / 2 = %f / 2\n", t);
#endif
                t = t / 2;
#ifdef DEBUG
                printf("Новое t_k = %f\n", t);
#endif
            } else {
#ifdef DEBUG
                printf(" Условие выполнено: f(x^(k+1)) - f(x^k) = %f < 0\n", f_kn - f_k);
                printf(" Перейти к  Шагу 9\n");
#endif
                break;
            }
        } 
        
#ifdef DEBUG
        printf("** Шаг 9.** Проверить выполнение условий:\n");
        printf("  ||x^(k+1) - x^k|| < eps2\n");
        printf("  |f(x^(k+1)) - f(x^k)| < eps2\n");
#endif
        
        norm = norm2d(sub2d(x_n, x));
        double f_diff = ABS(f_kn - f_k);
        
#ifdef DEBUG
        printf("||x^(k+1) - x^k|| = %f, eps2 = %f\n", norm, eps.x[1]);
        printf("|f(x^(k+1)) - f(x^k)| = %f, eps2 = %f\n", f_diff, eps.x[1]);
#endif
        
        if(norm < eps.x[1] && f_diff < eps.x[1]) {
#ifdef DEBUG
            printf(" Оба условия выполнены\n");
#endif
            if(is_sectry) {
#ifdef DEBUG
                printf(" Условия выполнены при текущем k и k-1\n");
                printf(" Расчёт окончен, x* = x^(k+1)\n");
#endif
                x = x_n;
                break;
            } else {
#ifdef DEBUG
                printf(" Условия выполнены только для текущего k, продолжить\n");
#endif
                is_sectry = 1; 
            }
        } else {
#ifdef DEBUG
            printf(" Хотя бы одно условие не выполнено\n");
#endif
            is_sectry = 0;
        }
        
        x = x_n;
        f_k = f_kn;
    }
    
    if(iter)
        *iter = k;
    return x;
}

int main()
{
    struct vec2d x = { {0, 0.5} };
    struct vec2d eps = { {0.15, 0.2} };
    int iter;
    x = grad_decent(&f, x, eps, 0.5 ,&iter);
#ifdef DEBUG
    printf("\n Результаты:\n");
    printf(" Итераций: %d\n", iter);
    print_vec("x*", x);
    printf("f(x*): %f\n", f(x)); 
#endif
    return 0;
}
