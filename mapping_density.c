#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <unistd.h>
#include <omp.h>
#include <lapacke.h>
#include "mapping_density.h"

#ifndef M_PI
    #define M_PI 3.14159265358979323846
#endif

static inline double sq(double diff)
        {
        return diff*diff;
        }

static inline double norm_3D(double vec[3])
        {
        return sqrt(vec[0]*vec[0] + vec[1]*vec[1] + vec[2]*vec[2]);
        }

static inline void get_space_group_atom (double atom_position_in[3], int which_unit, double atom_position_out[3])
        {
        if (which_unit == 0)
                memcpy(atom_position_out, atom_position_in, 3 * sizeof(double));
        else if (which_unit == 1)
                memcpy(atom_position_out, (double []) {-atom_position_in[0] + CrystalSize.X/2., -atom_position_in[1], atom_position_in[2] + CrystalSize.Z/2.}, 3 * sizeof(double));
        else if (which_unit == 2)
                memcpy(atom_position_out, (double []) {-atom_position_in[0], atom_position_in[1] + CrystalSize.Y/2., -atom_position_in[2] + CrystalSize.Z/2.}, 3 * sizeof(double));
        else if (which_unit == 3)
                memcpy(atom_position_out, (double []) {atom_position_in[0] + CrystalSize.X/2., -atom_position_in[1] + CrystalSize.Y/2., -atom_position_in[2]}, 3 * sizeof(double));
        }

double evaluate_distance(double point[3], double init_point[3], float (*RDin)[4][2], float *density_origin, double alpha, double gsq, double *eta)
	{
	double dis = 0.;
	double temp_point[3];

	for (int k = 0; k < TotalMI; ++k)
		for (int p = 0; p < 4; p++)
			{
			get_space_group_atom(point, p, temp_point);
			double theta = temp_point[0] * KVectorSet[k][0] + temp_point[1] * KVectorSet[k][1] + temp_point[2] * KVectorSet[k][2];
			double sin_theta = sin(theta);
			double cos_theta = cos(theta);
			dis -= sq(eta[k]) * density_origin[k] * (RDin[k][p][0] * cos_theta + RDin[k][p][1] * sin_theta);
			}

	dis *= 2. * gsq;
	dis += alpha * (sq(point[0] - init_point[0]) + sq(point[1] - init_point[1]) + sq(point[2] - init_point[2]));

	return dis;
	}

void mapping_RD_approx(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta)
        {
	//////// Testing

	double init_atom_position[3];	

        for (int i = 0; i < 3; i++)
		init_atom_position[i] = rin[i];

        double M_tilda[3][3];
        double C[3];


	// Only needed for tangent space approximation method rather than Newton's method

	double *sin_theta_values = malloc(TotalMI * sizeof(double));
	double *cos_theta_values = malloc(TotalMI * sizeof(double));

        for (int z = 0; z < num_iter; ++z)
                {
		//Compute M_tilda

		for (int i = 0; i < 3; i++)
			for (int j = i; j < 3; j++)
				M_tilda[i][j] = 0.;

		for (int k = 0; k < TotalMI; ++k)     
			{    
                        double theta = rin[0] * KVectorSet[k][0] + rin[1] * KVectorSet[k][1] + rin[2] * KVectorSet[k][2];
			sin_theta_values[k] = sin(theta);
			cos_theta_values[k] = cos(theta);
			double front_factor = sq(eta[k]) * density_origin[k] * (RDin[k][0][0] * cos_theta_values[k] + RDin[k][0][1] * sin_theta_values[k]);

			for (int i = 0; i < 3; i++)
				for (int j = i; j < 3; j++)
					M_tilda[i][j] += front_factor * KVectorSet[k][i] * KVectorSet[k][j];
			}

		// M_tilda is real and symmetric

		M_tilda[1][0] = M_tilda[0][1];
		M_tilda[2][0] = M_tilda[0][2];
		M_tilda[2][1] = M_tilda[1][2];

		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				M_tilda[i][j] *= gsq;

		// Compute C
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
                        {
                        double factor = sq(eta[k]) * density_origin[k] * ( RDin[k][0][1] * cos_theta_values[k] - RDin[k][0][0] * sin_theta_values[k]);

                        C[0] += factor * KVectorSet[k][0];
                        C[1] += factor * KVectorSet[k][1];
                        C[2] += factor * KVectorSet[k][2];
                        }

                C[0] *= gsq;
                C[1] *= gsq;
                C[2] *= gsq;
		
		// C get overwritten by deltaR and M_tilda get overwritten as well

		for (int i = 0; i < 3; i++)
			M_tilda[i][i] += alpha;

		// Solve for delta R
		int info;
		info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', 3, 1, &M_tilda[0][0], 3, &C[0], 1);

                // Once delta R is determined, then update the RDin

                for (int k = 0; k < TotalMI; ++k)
                        {
			double delta_phase = C[0] * KVectorSet[k][0] + C[1] * KVectorSet[k][1] + C[2] * KVectorSet[k][2];

                        RDin[k][0][0] = density_origin[k] * ( (1 - sq(delta_phase) / 2.) * cos_theta_values[k] - delta_phase * sin_theta_values[k]);
                        RDin[k][0][1] = density_origin[k] * ( (1 - sq(delta_phase) / 2.) * sin_theta_values[k] + delta_phase * cos_theta_values[k]);
                        }

                // get new R by converting fractional r into true r and adding delta r to it

                rin[0] += C[0];
                rin[1] += C[1];
                rin[2] += C[2];
                }

	free(sin_theta_values);
	free(cos_theta_values);
	}

void mapping_RD_full_unit_tangent(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta)
        {
	//////// Testing

	double init_atom_position[3];	
	double temp_k;

        for (int i = 0; i < 3; i++)
		init_atom_position[i] = rin[i];

	double diagonal_matrix[3];
        double C[3];
	double (*sin_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
	double (*cos_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
		
	for (int i = 0; i < 3; i++)
		diagonal_matrix[i] = 0.;

	for (int k = 0; k < TotalMI; ++k)
		for (int i = 0; i < 3; i++)
			diagonal_matrix[i] += sq(eta[k] * density_origin[k] * KVectorSet[k][i]);

	for (int i = 0; i < 3; i++)
		{
		diagonal_matrix[i] *= 4 * gsq;
		diagonal_matrix[i] += alpha;
		}

	double temp_rin[4][3];
	double space_group_deltar[4][3];

        for (int z = 0; z < num_iter; ++z)
		{
		for (int p = 0; p < 4; p++)
			get_space_group_atom(rin, p, temp_rin[p]);

		for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double theta = temp_rin[p][0] * KVectorSet[k][0] + temp_rin[p][1] * KVectorSet[k][1] + temp_rin[p][2] * KVectorSet[k][2];
				sin_theta_values[k][p] = sin(theta);
				cos_theta_values[k][p] = cos(theta);
				}

		// Compute C
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
			{
			temp_k = sq(eta[k]) * density_origin[k];
			for (int p = 0; p < 4; p++)
	                        {
	                        double factor = (RDin[k][p][1] * cos_theta_values[k][p] - RDin[k][p][0] * sin_theta_values[k][p]);
 
	                        C[0] += ((p == 0 || p == 3) ? 1 : -1)  * temp_k * factor * KVectorSet[k][0];
	                        C[1] += ((p == 0 || p == 2) ? 1 : -1)  * temp_k * factor * KVectorSet[k][1];
	                        C[2] += ((p == 0 || p == 1) ? 1 : -1)  * temp_k * factor * KVectorSet[k][2];
	                        }
			}
			
                C[0] *= gsq/diagonal_matrix[0];
                C[1] *= gsq/diagonal_matrix[1];
                C[2] *= gsq/diagonal_matrix[2];

                // Once delta R is determined, then update the RDin

		for (int p = 0; p < 4; p++)
			{
			space_group_deltar[p][0] = ((p == 0 || p == 3) ? 1 : -1) * C[0];
			space_group_deltar[p][1] = ((p == 0 || p == 2) ? 1 : -1) * C[1];
			space_group_deltar[p][2] = ((p == 0 || p == 1) ? 1 : -1) * C[2];
			}

                for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double delta_phase = space_group_deltar[p][0] * KVectorSet[k][0] + space_group_deltar[p][1] * KVectorSet[k][1] + space_group_deltar[p][2] * KVectorSet[k][2];

                        	RDin[k][p][0] = density_origin[k] * (cos_theta_values[k][p] - delta_phase * sin_theta_values[k][p]);
                        	RDin[k][p][1] = density_origin[k] * (sin_theta_values[k][p] + delta_phase * cos_theta_values[k][p]);
                        	}

                // get new R by converting fractional r into true r and adding delta r to it

                rin[0] += C[0];
                rin[1] += C[1];
                rin[2] += C[2];

		if (norm_3D(C) < 1e-6)
			break;
                }
/*
	double delta_position[3], mag;

	mag = 0.;
        for (int i = 0; i < 3; i++)
		{
		delta_position[i] = rin[i] - init_atom_position[i];  
		mag += sq(delta_position[i]);
		}

	mag = sqrt(mag);

	if (mag > 0.01)
		for (int i = 0; i < 3; i++)
			rin[i] = init_atom_position[i] + (0.01/mag)*delta_position[i];
*/
	free(sin_theta_values);
	free(cos_theta_values);
	}

/*
void mapping_RD_full_unit_tangent_filter(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta, double kt)
        {
	//////// Testing

	double init_atom_position[3];	
	double temp_k;

        for (int i = 0; i < 3; i++)
		init_atom_position[i] = rin[i];

	double diagonal_matrix[3];
        double C[3];
	double (*sin_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
	double (*cos_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
		
	for (int i = 0; i < 3; i++)
		diagonal_matrix[i] = 0.;

	for (int k = 0; k < TotalMI; ++k)
		for (int i = 0; i < 3; i++)
			{
			double rescale_factor = (1 - kt * exp(-sq(KVectorSetMag[k])));
			diagonal_matrix[i] += sq(eta[k] * density_origin[k] * KVectorSet[k][i] * rescale_factor);
			}

	for (int i = 0; i < 3; i++)
		{
		diagonal_matrix[i] *= 4 * gsq;
		diagonal_matrix[i] += alpha;
		}

	double temp_rin[4][3];
	double space_group_deltar[4][3];

        for (int z = 0; z < num_iter; ++z)
		{
		for (int p = 0; p < 4; p++)
			get_space_group_atom(rin, p, temp_rin[p]);

		for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double theta = temp_rin[p][0] * KVectorSet[k][0] + temp_rin[p][1] * KVectorSet[k][1] + temp_rin[p][2] * KVectorSet[k][2];
				sin_theta_values[k][p] = sin(theta);
				cos_theta_values[k][p] = cos(theta);
				}

		// Compute C
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
			{
			double rescale_factor = (1 - kt * exp(-sq(KVectorSetMag[k])));
			temp_k = sq(eta[k] * rescale_factor) * density_origin[k];
			
			for (int p = 0; p < 4; p++)
	                        {
	                        double factor = (RDin[k][p][1] * cos_theta_values[k][p] - RDin[k][p][0] * sin_theta_values[k][p]);
 
	                        C[0] += ((p == 0 || p == 3) ? 1 : -1)  * temp_k * factor * KVectorSet[k][0];
	                        C[1] += ((p == 0 || p == 2) ? 1 : -1)  * temp_k * factor * KVectorSet[k][1];
	                        C[2] += ((p == 0 || p == 1) ? 1 : -1)  * temp_k * factor * KVectorSet[k][2];
	                        }
			}
			
                C[0] *= gsq/diagonal_matrix[0];
                C[1] *= gsq/diagonal_matrix[1];
                C[2] *= gsq/diagonal_matrix[2];

                // Once delta R is determined, then update the RDin

		for (int p = 0; p < 4; p++)
			{
			space_group_deltar[p][0] = ((p == 0 || p == 3) ? 1 : -1) * C[0];
			space_group_deltar[p][1] = ((p == 0 || p == 2) ? 1 : -1) * C[1];
			space_group_deltar[p][2] = ((p == 0 || p == 1) ? 1 : -1) * C[2];
			}

                for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double delta_phase = space_group_deltar[p][0] * KVectorSet[k][0] + space_group_deltar[p][1] * KVectorSet[k][1] + space_group_deltar[p][2] * KVectorSet[k][2];

                        	RDin[k][p][0] = density_origin[k] * (cos_theta_values[k][p] - delta_phase * sin_theta_values[k][p]);
                        	RDin[k][p][1] = density_origin[k] * (sin_theta_values[k][p] + delta_phase * cos_theta_values[k][p]);
                        	}

                // get new R by converting fractional r into true r and adding delta r to it

                rin[0] += C[0];
                rin[1] += C[1];
                rin[2] += C[2];
                }

	free(sin_theta_values);
	free(cos_theta_values);
	}
*/


void mapping_RD_newton(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta)
        {
	//////// Testing

	double init_atom_position[3];	

        for (int i = 0; i < 3; i++)
		init_atom_position[i] = rin[i];

        double M_tilda[3][3];
        double C[3];


	// Only needed for tangent space approximation method rather than Newton's method

	double *sin_theta_values = malloc(TotalMI * sizeof(double));
	double *cos_theta_values = malloc(TotalMI * sizeof(double));

        for (int z = 0; z < num_iter; ++z)
                {
		//Compute M_tilda

		for (int i = 0; i < 3; i++)
			for (int j = i; j < 3; j++)
				M_tilda[i][j] = 0.;

		for (int k = 0; k < TotalMI; ++k)     
			{    
                        double theta = rin[0] * KVectorSet[k][0] + rin[1] * KVectorSet[k][1] + rin[2] * KVectorSet[k][2];
			sin_theta_values[k] = sin(theta);
			cos_theta_values[k] = cos(theta);
			double front_factor = sq(eta[k]) * density_origin[k] * (RDin[k][0][0] * cos_theta_values[k] + RDin[k][0][1] * sin_theta_values[k]);

			for (int i = 0; i < 3; i++)
				for (int j = i; j < 3; j++)
					M_tilda[i][j] += front_factor * KVectorSet[k][i] * KVectorSet[k][j];
			}

		// M_tilda is real and symmetric

		M_tilda[1][0] = M_tilda[0][1];
		M_tilda[2][0] = M_tilda[0][2];
		M_tilda[2][1] = M_tilda[1][2];

		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				M_tilda[i][j] *= gsq;

		for (int i = 0; i < 3; i++)
			M_tilda[i][i] += alpha;

		// Compute C
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
                        {
                        double factor = sq(eta[k]) * density_origin[k] * ( RDin[k][0][1] * cos_theta_values[k] - RDin[k][0][0] * sin_theta_values[k]);

                        C[0] += factor * KVectorSet[k][0];
                        C[1] += factor * KVectorSet[k][1];
                        C[2] += factor * KVectorSet[k][2];
                        }

                C[0] *= gsq;
                C[1] *= gsq;
                C[2] *= gsq;
		
                for (int i = 0; i < 3; i++)
			C[i] += (init_atom_position[i] - rin[i]) * alpha; 

		// C get overwritten by deltaR and M_tilda get overwritten as well

		// Solve for delta R
		int info;
		info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', 3, 1, &M_tilda[0][0], 3, &C[0], 1);

                rin[0] += C[0];
                rin[1] += C[1];
                rin[2] += C[2];
                }

	free(sin_theta_values);
	free(cos_theta_values);
	}


void mapping_density_A(double rin[3], double rout[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq)
        {
        //////// Testing

        double temp_atom_position[3];

        for (int i = 0; i < 3; i++)
                temp_atom_position[i] = rin[i];

	double temp_RD[TotalMI][2];
        for (int k = 0; k < TotalMI; ++k)
                {
                temp_RD[k][0] = RDin[k][0][0];
                temp_RD[k][1] = RDin[k][0][1];
                }

        double M_tilda[3][3];

        for (int i = 0; i < 3; i++)
                for (int j = i; j < 3; j++)
                        M_tilda[i][j] = 0.;

        for (int k = 0; k < TotalMI; ++k)
                {
                double front_factor = gsq * sq(density_origin[k]);

                for (int i = 0; i < 3; i++)
                        for (int j = i; j < 3; j++)
                                M_tilda[i][j] += front_factor * KVectorSet[k][i] * KVectorSet[k][j];
                }

        // M_tilda is real and symmetric

        M_tilda[1][0] = M_tilda[0][1];
        M_tilda[2][0] = M_tilda[0][2];
        M_tilda[2][1] = M_tilda[1][2];

        // Only needed for tangent space approximation method rather than Newton's method

        double *sin_theta_values = malloc(TotalMI * sizeof(double));
        double *cos_theta_values = malloc(TotalMI * sizeof(double));

        double C[3];

        for (int z = 0; z < num_iter; ++z)
                {
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
                        {
                        double theta = temp_atom_position[0] * KVectorSet[k][0] + temp_atom_position[1] * KVectorSet[k][1] + temp_atom_position[2] * KVectorSet[k][2];
                        sin_theta_values[k] = sin(theta);
                        cos_theta_values[k] = cos(theta);
                        double factor = density_origin[k] * ( temp_RD[k][1] * cos_theta_values[k] - temp_RD[k][0] * sin_theta_values[k]);

                        C[0] += factor * KVectorSet[k][0];
                        C[1] += factor * KVectorSet[k][1];
                        C[2] += factor * KVectorSet[k][2];
                        }

                C[0] *= gsq;
                C[1] *= gsq;
                C[2] *= gsq;

                // C get overwritten by deltaR

                double M[3][3];
                for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                                {
                                M[i][j] = M_tilda[i][j];
                                if (i == j)
                                        M[i][j] += alpha;
                                }

                int info;
                info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', 3, 1, &M[0][0], 3, &C[0], 1);

                for (int k = 0; k < TotalMI; ++k)
                        {
                        double delta_phase = C[0] * KVectorSet[k][0] + C[1] * KVectorSet[k][1] + C[2] * KVectorSet[k][2];

                        temp_RD[k][0] = density_origin[k] * (cos_theta_values[k] - delta_phase * sin_theta_values[k]);
                        temp_RD[k][1] = density_origin[k] * (sin_theta_values[k] + delta_phase * cos_theta_values[k]);
                        }

                temp_atom_position[0] += C[0];
                temp_atom_position[1] += C[1];
                temp_atom_position[2] += C[2];

		double dis = 0;
		for (int i = 0; i < 3; i++)
			dis += sq(C[i]); 
		dis = sqrt(dis);

		if (dis < 0.000001)
			break;
                }

	for (int i = 0; i < 3; i++)
		rout[i] = temp_atom_position[i]; 

	double dis = 0;
	for (int i = 0; i < 3; i++)
		dis += sq(rout[i] - rin[i]); 

	dis = sqrt(dis);

	if (dis > 1.0)
		{
		printf("%lf %lf %lf \t %lf %lf %lf\t\t",rin[0],rin[1],rin[2],rout[0],rout[1],rout[2]);
		printf("%lf %lf %lf \n\n",C[0],C[1],C[2]);
		}

        free(sin_theta_values);
        free(cos_theta_values);
        }

void mapping_density_newton(double rin[3], double rout[3], float (*RDin)[4][2], int num_iter, float *density_origin)
        {
        //////// Testing

        double temp_atom_position[3];

        for (int i = 0; i < 3; i++)
                temp_atom_position[i] = rin[i];

        double M_tilda[3][3];

        double *sin_theta_values = malloc(TotalMI * sizeof(double));
        double *cos_theta_values = malloc(TotalMI * sizeof(double));

        double C[3];

        for (int z = 0; z < num_iter; ++z)
                {
                //Compute M_tilda

                for (int i = 0; i < 3; i++)
                        for (int j = i; j < 3; j++)
                                M_tilda[i][j] = 0.;

                for (int k = 0; k < TotalMI; ++k)
                        {
                        double theta = temp_atom_position[0] * KVectorSet[k][0] + temp_atom_position[1] * KVectorSet[k][1] + temp_atom_position[2] * KVectorSet[k][2];
                        sin_theta_values[k] = sin(theta);
                        cos_theta_values[k] = cos(theta);
                        double front_factor = density_origin[k] * (RDin[k][0][0] * cos_theta_values[k] + RDin[k][0][1] * sin_theta_values[k]);

                        for (int i = 0; i < 3; i++)
                                for (int j = i; j < 3; j++)
                                        M_tilda[i][j] += front_factor * KVectorSet[k][i] * KVectorSet[k][j];
                        }

                // M_tilda is real and symmetric

                M_tilda[1][0] = M_tilda[0][1];
                M_tilda[2][0] = M_tilda[0][2];
                M_tilda[2][1] = M_tilda[1][2];

                // Compute C
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
                        {
                        double factor = density_origin[k] * ( RDin[k][0][1] * cos_theta_values[k] - RDin[k][0][0] * sin_theta_values[k]);

                        C[0] += factor * KVectorSet[k][0];
                        C[1] += factor * KVectorSet[k][1];
                        C[2] += factor * KVectorSet[k][2];
                        }

                // C get overwritten by deltaR

                int info;
                info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', 3, 1, &M_tilda[0][0], 3, &C[0], 1);

                temp_atom_position[0] += C[0];
                temp_atom_position[1] += C[1];
                temp_atom_position[2] += C[2];

		double dis = 0;
		for (int i = 0; i < 3; i++)
			dis += sq(C[i]); 
		dis = sqrt(dis);

		if (dis < 0.000001)
			break;
                }

	for (int i = 0; i < 3; i++)
		rout[i] = temp_atom_position[i]; 

	double dis = 0;
	for (int i = 0; i < 3; i++)
		dis += sq(rout[i] - rin[i]); 

	dis = sqrt(dis);

	if (dis > 1.0)
		{
		printf("%lf %lf %lf \t %lf %lf %lf\t\t",rin[0],rin[1],rin[2],rout[0],rout[1],rout[2]);
		printf("%lf %lf %lf \n\n",C[0],C[1],C[2]);
		}

        free(sin_theta_values);
        free(cos_theta_values);
        }


void mapping_RD_newton_full_unit(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta)
        {
	//////// Testing

	double init_atom_position[3];	

        for (int i = 0; i < 3; i++)
		init_atom_position[i] = rin[i];

        double Hessian[3][3];
        double Descent[3];
        double C[3];
	double temp_rin[4][3];
	double space_group_deltar[4][3];

	int kmatrix_sign[4][3][3];

	for (int p = 0; p < 4; p++)
		for (int i = 0; i < 3; i++)
			for (int j = i; j < 3; j++)
				kmatrix_sign[p][i][j] = 1;

	kmatrix_sign[1][0][2] = -1;
	kmatrix_sign[1][1][2] = -1;

	kmatrix_sign[2][0][1] = -1;
	kmatrix_sign[2][1][2] = -1;

	kmatrix_sign[3][0][1] = -1;
	kmatrix_sign[3][0][2] = -1;

	// Determine the diagonal Matrix that needs to be added if the hessian is not positive definite
	
	double diagonal_matrix[3];
	for (int i = 0; i < 3; i++)
		diagonal_matrix[i] = 0.;

	for (int k = 0; k < TotalMI; ++k)
		for (int i = 0; i < 3; i++)
			diagonal_matrix[i] += sq(eta[k] * density_origin[k] * KVectorSet[k][i]);

	for (int i = 0; i < 3; i++)
		diagonal_matrix[i] *= 4 * gsq;

	// Only needed for tangent space approximation method rather than Newton's method

	double (*sin_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
	double (*cos_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));

        for (int z = 0; z < num_iter; ++z)
                {
		double current_dis = 0.;
		//Compute Hessian and Descent direction (-ve of gradient)

		for (int i = 0; i < 3; i++)
			Descent[i] = 0.;

		for (int i = 0; i < 3; i++)
			for (int j = i; j < 3; j++)
				Hessian[i][j] = 0.;

		for (int p = 0; p < 4; p++)
			get_space_group_atom(rin, p, temp_rin[p]);

		for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double theta = temp_rin[p][0] * KVectorSet[k][0] + temp_rin[p][1] * KVectorSet[k][1] + temp_rin[p][2] * KVectorSet[k][2];
				sin_theta_values[k][p] = sin(theta);
				cos_theta_values[k][p] = cos(theta);

				double hess_front_factor = sq(eta[k]) * density_origin[k] * (RDin[k][p][0] * cos_theta_values[k][p] + RDin[k][p][1] * sin_theta_values[k][p]);
				double grad_front_factor = sq(eta[k]) * density_origin[k] * (RDin[k][p][1] * cos_theta_values[k][p] - RDin[k][p][0] * sin_theta_values[k][p]);
				current_dis -= hess_front_factor;

				for (int i = 0; i < 3; i++)
					for (int j = i; j < 3; j++)
						Hessian[i][j] += kmatrix_sign[p][i][j] * hess_front_factor * KVectorSet[k][i] * KVectorSet[k][j];


	                        Descent[0] += ((p == 0 || p == 3) ? 1 : -1)  * grad_front_factor * KVectorSet[k][0];
	                        Descent[1] += ((p == 0 || p == 2) ? 1 : -1)  * grad_front_factor * KVectorSet[k][1];
	                        Descent[2] += ((p == 0 || p == 1) ? 1 : -1)  * grad_front_factor * KVectorSet[k][2];
				}

		for (int i = 0; i < 3; i++)
			for (int j = i; j < 3; j++)
				Hessian[i][j] *= gsq;

		for (int i = 0; i < 3; ++i)
			for (int j = 0; j < i; ++j)
				Hessian[i][j] = Hessian[j][i];

		for (int i = 0; i < 3; i++)
			Descent[i] *= gsq;

		current_dis *= 2. * gsq;

		// position contribution

		for (int i = 0; i < 3; i++)
			Hessian[i][i] += alpha;

		for (int i = 0; i < 3; i++)
                        Descent[i] += (init_atom_position[i] - rin[i]) * alpha;

		current_dis += alpha * (sq(init_atom_position[0] - rin[0]) + sq(init_atom_position[1] - rin[1]) + sq(init_atom_position[2] - rin[2]));

                if (norm_3D(Descent) < 1e-6)
                        break;

                // Solve for delta R

		double temp_matrix[3][3];
		double temp_vec[3];
		double deltaR[3];
		for (int i = 0; i < 3; i++) 
			deltaR[i] = 0.;

		int info;

		for (int count = 0; count < 5; count++) 
			{
			for (int i = 0; i < 3; i++) 
				for (int j = i; j < 3; j++)
					{
					temp_matrix[i][j] = Hessian[i][j];
					if (i == j)
						temp_matrix[i][j] += count * diagonal_matrix[i];
					}

			for (int i = 0; i < 3; i++) 
				temp_vec[i] = Descent[i];

			info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', 3, 1, &temp_matrix[0][0], 3, &temp_vec[0], 1);

			if (info == 0)
				{
				for (int i = 0; i < 3; i++) 
					deltaR[i] = temp_vec[i];
				break;
				}
			}

		if (info != 0)
			break;

                if (norm_3D(deltaR) < 1e-6)
                        break;

		// C contains the direction of the descent. Use line-search to estimate the optimal descent

		double c1_func = 0.001;
		double alpha_func = 1.;
		double tau_func = 0.5; 
		double new_r[3];
		double new_dis = FLT_MAX;
		double criterion = 0.; 

		int count = 0;
		while (new_dis > criterion && count < 5)
			{
			criterion = current_dis - c1_func * alpha_func * 2. * (Descent[0] * deltaR[0] + Descent[1] * deltaR[1] + Descent[2] * deltaR[2]);
			for (int i = 0; i < 3; i++)
				new_r[i] = rin[i] + alpha_func * deltaR[i];
			
			new_dis = evaluate_distance(new_r, init_atom_position, RDin, density_origin, alpha, gsq, eta);

			if (new_dis <= criterion) 
				break;

			alpha_func *= tau_func;

			count++;
			}

		if (new_dis < criterion)
			{
			for (int i = 0; i < 3; i++)
				rin[i] += alpha_func * deltaR[i];
			}
		else
			break;

		if (norm_3D(deltaR) < 1e-6)
			break;
		}

	free(sin_theta_values);
	free(cos_theta_values);
	}

/*
void mapping_RD_full_unit_tangent_ls(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta)
        {
	//////// Testing

	double init_atom_position[3];	
	double temp_k;

        for (int i = 0; i < 3; i++)
		init_atom_position[i] = rin[i];

	double diagonal_matrix[3];
        double C[3];
	double (*sin_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
	double (*cos_theta_values)[4] = malloc(TotalMI * sizeof(double[4]));
		
	for (int i = 0; i < 3; i++)
		diagonal_matrix[i] = 0.;

	for (int k = 0; k < TotalMI; ++k)
		for (int i = 0; i < 3; i++)
			diagonal_matrix[i] += sq(eta[k] * density_origin[k] * KVectorSet[k][i]);

	for (int i = 0; i < 3; i++)
		{
		diagonal_matrix[i] *= 4 * gsq;
		diagonal_matrix[i] += alpha;
		}

	double temp_rin[4][3];
	double space_group_deltar[4][3];

        for (int z = 0; z < num_iter; ++z)
		{
		double current_dis = evaluate_distance(rin, init_atom_position, RDin, density_origin, alpha, gsq, eta);

		for (int p = 0; p < 4; p++)
			get_space_group_atom(rin, p, temp_rin[p]);

		for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double theta = temp_rin[p][0] * KVectorSet[k][0] + temp_rin[p][1] * KVectorSet[k][1] + temp_rin[p][2] * KVectorSet[k][2];
				sin_theta_values[k][p] = sin(theta);
				cos_theta_values[k][p] = cos(theta);
				}

		// Compute C
                for (int i = 0; i < 3; i++)
                        C[i] = 0.;

                for (int k = 0; k < TotalMI; ++k)
			{
			temp_k = sq(eta[k]) * density_origin[k];
			for (int p = 0; p < 4; p++)
	                        {
	                        double factor = (RDin[k][p][1] * cos_theta_values[k][p] - RDin[k][p][0] * sin_theta_values[k][p]);
 
	                        C[0] += ((p == 0 || p == 3) ? 1 : -1)  * temp_k * factor * KVectorSet[k][0];
	                        C[1] += ((p == 0 || p == 2) ? 1 : -1)  * temp_k * factor * KVectorSet[k][1];
	                        C[2] += ((p == 0 || p == 1) ? 1 : -1)  * temp_k * factor * KVectorSet[k][2];
	                        }
			}
			
                C[0] *= gsq/diagonal_matrix[0];
                C[1] *= gsq/diagonal_matrix[1];
                C[2] *= gsq/diagonal_matrix[2];

		// Check if adding C decreases the  cose similar to line search

		double r_new[3];
                for (int i = 0; i < 3; i++)
			r_new[i] = rin[i] + C[i];

		double new_dis = evaluate_distance(r_new, init_atom_position, RDin, density_origin, alpha, gsq, eta);

		if (new_dis > current_dis)
			break;

		if (norm_3D(C) < 1e-6)
			break;

                // Once delta R is determined, then update the RDin

		for (int p = 0; p < 4; p++)
			{
			space_group_deltar[p][0] = ((p == 0 || p == 3) ? 1 : -1) * C[0];
			space_group_deltar[p][1] = ((p == 0 || p == 2) ? 1 : -1) * C[1];
			space_group_deltar[p][2] = ((p == 0 || p == 1) ? 1 : -1) * C[2];
			}

                for (int k = 0; k < TotalMI; ++k)
			for (int p = 0; p < 4; p++)
				{
				double delta_phase = space_group_deltar[p][0] * KVectorSet[k][0] + space_group_deltar[p][1] * KVectorSet[k][1] + space_group_deltar[p][2] * KVectorSet[k][2];

                        	RDin[k][p][0] = density_origin[k] * (cos_theta_values[k][p] - delta_phase * sin_theta_values[k][p]);
                        	RDin[k][p][1] = density_origin[k] * (sin_theta_values[k][p] + delta_phase * cos_theta_values[k][p]);
                        	}

                // get new R by converting fractional r into true r and adding delta r to it

                rin[0] += C[0];
                rin[1] += C[1];
                rin[2] += C[2];
                }

	double delta_position[3], mag;

	mag = 0.;
        for (int i = 0; i < 3; i++)
		{
		delta_position[i] = rin[i] - init_atom_position[i];  
		mag += sq(delta_position[i]);
		}

	mag = sqrt(mag);

	if (mag > 0.01)
		for (int i = 0; i < 3; i++)
			rin[i] = init_atom_position[i] + (0.01/mag)*delta_position[i];

	free(sin_theta_values);
	free(cos_theta_values);
	}
*/
