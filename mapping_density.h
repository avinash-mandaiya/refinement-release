#ifndef MAPPING_DENSITY_H
#define MAPPING_DENSITY_H

#include "shared_structs.h"  // Include struct definitions

// External variable declarations
extern int TotalMI;
extern Vec3D CrystalSize;
extern double (*KVectorSet)[3];
extern double *KVectorSetMag;

// Function declaration

//extern inline void get_space_group_atom (double atom_position_in[3], int which_unit, double atom_position_out[3]);
extern void mapping_RD_approx(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta);
extern void mapping_RD_newton(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta);
extern void mapping_RD_full_unit_tangent(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta);
extern void mapping_density_A(double rin[3], double rout[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq);
extern void mapping_density_newton(double rin[3], double rout[3], float (*RDin)[4][2], int num_iter, float *density_origin);
extern void mapping_RD_newton_full_unit(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta);
//extern void mapping_RD_full_unit_tangent_filter(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta, double kt);

#endif // MAPPING_DENSITY_H
