#ifndef VEC2D_H 
#define VEC2D_H

struct vec2d {
    double x[2];
};

double 
norm2d(struct vec2d );

double 
dot2d(struct vec2d vec_l, struct vec2d vec_r);

struct vec2d 
scale2d(struct vec2d vec, double scale);

struct vec2d
add2d(struct vec2d vec_l, struct vec2d vec_r);

struct vec2d
sub2d(struct vec2d vec_l, struct vec2d vec_r);

#endif
