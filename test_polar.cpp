/* test_polar.cpp: regression test for polar and near-polar orbit vectors

Copyright (C) 2026, Karan S.

This program is free software; you can redistribute it and/or
modify it under the terms of the GNU General Public License
as published by the Free Software Foundation; either version 2
of the License, or (at your option) any later version.
*/

#include <math.h>
#include <stdio.h>
#include <string.h>
#include "watdefs.h"
#include "comets.h"
#include "afuncs.h"

#define PI 3.1415926535897932384626433832795028841971693993751058209749445923
#define GAUSS_K 0.01720209895
#define SOLAR_GM (GAUSS_K * GAUSS_K)

static double vec_diff( const double *a, const double *b)
{
   const double dx = a[0] - b[0];
   const double dy = a[1] - b[1];
   const double dz = a[2] - b[2];

   return( sqrt( dx * dx + dy * dy + dz * dz));
}

int main( void)
{
   const double incls[] = { 0., 45., 89.999999, 90., 90.000001, 135., 180. };
   const double args[]  = { 0., 30., 90., 120., 180., 210., 270., 330. };
   const double nodes[] = { 0., 40., 175., 290. };
   const double eccs[]  = { 0., 0.2, 1.0, 1.5 };
   int fail = 0;

   for( size_t ii = 0; ii < sizeof( incls) / sizeof( incls[0]); ii++)
      for( size_t iw = 0; iw < sizeof( args) / sizeof( args[0]); iw++)
         for( size_t io = 0; io < sizeof( nodes) / sizeof( nodes[0]); io++)
            for( size_t ie = 0; ie < sizeof( eccs) / sizeof( eccs[0]); ie++)
               {
               ELEMENTS e;
               double loc[4], vel[3], p_exp[3], q_exp[3];
               const double ci = cos( incls[ii] * PI / 180.);
               const double si = sin( incls[ii] * PI / 180.);
               const double cO = cos( nodes[io] * PI / 180.);
               const double sO = sin( nodes[io] * PI / 180.);
               const double cw = cos( args[iw] * PI / 180.);
               const double sw = sin( args[iw] * PI / 180.);

               memset( &e, 0, sizeof( e));
               e.q = 1.0;
               e.ecc = eccs[ie];
               e.incl = incls[ii] * PI / 180.;
               e.asc_node = nodes[io] * PI / 180.;
               e.arg_per = args[iw] * PI / 180.;
               e.perih_time = 2451545.0;
               e.epoch = 2451545.0;
               e.gm = SOLAR_GM;
               derive_quantities( &e, SOLAR_GM);
               comet_posn_and_vel( &e, 2451545.0, loc, vel);

               p_exp[0] =  cO * cw - sO * sw * ci;
               p_exp[1] =  sO * cw + cO * sw * ci;
               p_exp[2] =  sw * si;
               q_exp[0] = -cO * sw - sO * cw * ci;
               q_exp[1] = -sO * sw + cO * cw * ci;
               q_exp[2] =  cw * si;

               const double perr = vec_diff( e.perih_vec, p_exp);
               const double qerr = vec_diff( e.sideways, q_exp);
               const double xerr = vec_diff( loc, p_exp);
               const double dot = e.perih_vec[0] * e.sideways[0]
                                + e.perih_vec[1] * e.sideways[1]
                                + e.perih_vec[2] * e.sideways[2];
               if( !isfinite( perr) || !isfinite( qerr) || !isfinite( xerr)
                     || perr > 1e-14 || qerr > 1e-14 || xerr > 1e-14
                     || fabs( dot) > 1e-14)
                  {
                  fprintf( stderr,
                        "FAIL i=%.6f w=%.1f O=%.1f e=%.1f perr=%.3e qerr=%.3e xerr=%.3e dot=%.3e\n",
                        incls[ii], args[iw], nodes[io], eccs[ie],
                        perr, qerr, xerr, dot);
                  fail = 1;
                  }
               }
   if( !fail)
      printf( "PASS: all %zu polar/inclined orbit vector checks within 1e-14\n",
              (sizeof( incls) / sizeof( incls[0]))
              * (sizeof( args) / sizeof( args[0]))
              * (sizeof( nodes) / sizeof( nodes[0]))
              * (sizeof( eccs) / sizeof( eccs[0])));
   return( fail);
}
