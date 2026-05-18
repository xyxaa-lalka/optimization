#include "vec2d.h"
#include <math.h>

double 
norm2d(struct vec2d vec)
{
    double norm;
    norm = sqrt(vec.x[0] * vec.x[0] + vec.x[1] * vec.x[1]);
    return norm;
}

double
dot2d(struct vec2d vec_l, struct vec2d vec_r)
{
    double dot;
    dot = vec_l.x[0] * vec_r.x[0] + vec_l.x[1] * vec_r.x[1]; 
    return dot;
}

struct vec2d
scale2d(struct vec2d vec, double scale)
{
    struct vec2d scaled;
    scaled.x[0] = vec.x[0] * scale;
    scaled.x[1] = vec.x[1] * scale;
    return scaled;
}

struct vec2d
add2d(struct vec2d vec_l, struct vec2d vec_r)
{
    struct vec2d result;
    result.x[0] = vec_l.x[0] + vec_r.x[0];
    result.x[1] = vec_l.x[1] + vec_r.x[1];
    return result;
}

struct vec2d
sub2d(struct vec2d vec_l, struct vec2d vec_r)
{
    struct vec2d result;
    result.x[0] = vec_l.x[0] - vec_r.x[0];
    result.x[1] = vec_l.x[1] - vec_r.x[1];
    return result;
}


