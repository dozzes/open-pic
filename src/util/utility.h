#pragma once

#include "grid/vector_3d.h"
#include "config/constants.h"

#include <ctime>
#include <cmath>
#include <cstdlib>

inline
double rnd(double r_min = 0.0, double r_max = 1.0)
{
    // Uniform in [r_min, r_max].
    return r_min + ((double)rand()/(double)RAND_MAX)*(r_max - r_min);
}

typedef Vector3D<double> DblVector;

// Uniform point in a ball of radius R. Inline: the header is included by
// several translation units.
inline void rnd_ball(double R, DblVector& result)
{
    double r = R*pow(rnd(), 1.0/3.0);
    double t = acos(2.0*rnd() - 1);
    double f = 2.0*PIC::Constants::pi()*rnd();

    result.x = r*sin(t)*cos(f);
    result.y = r*sin(t)*sin(f);
    result.z = r*cos(t);
}
