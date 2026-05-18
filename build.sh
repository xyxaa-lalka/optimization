#!/bin/sh
gcc vec2d.c -Wall -g -c 
gcc bisection.c -Wall -g -c -DDEBUG
gcc grad_decent.c vec2d.o -Wall -g -o grad_decent -lm -DDEBUG
gcc fast_grad_decent.c vec2d.o bisection.o -Wall -g -o fast_grad_decent -lm -DDEBUG
