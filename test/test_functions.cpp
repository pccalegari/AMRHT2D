#include <cstdio>
#include <cstdlib>
#include <cmath>
#include "test_functions.h"

#define PI 3.1415926535897

using namespace std;

double sol_u(double x, double y, double t) {
  return (sin(2.0 * PI * x) * sin(2.0 * PI * y));
  //return exp(0.5*x)*exp(0.5*y);
}

double f_rhs(double x, double y) {
  //return (8.0 * PI * PI * sin(2.0 * PI * x) * sin(2.0 * PI * y));
  double h = 1000;
  double d = 2.0;
  double sx = sin(2.0*PI*x);
  double sy = sin(2.0*PI*y);
  double cx = cos(2.0*PI*x);
  double t = 2.0*PI*d*(x - 0.5);
  double omega = c_alpha(x, y);
  double sech2 = 1.0 / pow(cosh(t), 2);
  double f = 8.0*PI*PI*omega*sx*sy + 4.0*PI*PI*d*h*sech2*cx*sy;
  return f;
}

double c_alpha(double x, double y){
  double d, h;
  d = 2.0;
  h = 1000;
  return 1.0 + h - h*tanh(2.0*PI*d*(x - 0.5));
}

double media_A(double x, double y){
  return (x + y)/2.0;
}

double media_H(double x, double y){
  return (2.0*x*y)/(x + y);
}

