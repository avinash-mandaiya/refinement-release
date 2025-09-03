#include <stdio.h> 
#include <stdlib.h>
#include <time.h> 
#include <string.h> 
#include <math.h> 
#include <float.h>
#include <stdbool.h>
#include <unistd.h> 
#include <fftw3.h>
#include <omp.h>
#include <lapacke.h>
#include "mincost.h"
#include "motifproj.h"
#include "mapping_density.h"
#include "shared_structs.h"
        
#ifndef M_PI
    #define M_PI 3.14159265358979323846
#endif  
        
#define MAX_PATH 256

// RRR parameters
int TotConst;
double toterr;
double beta,epsilon;
int iter,totiter,maxiter;
double rigid_error;

double metric_k;

double filter_strength;

// Crystallographic data
int Num_Miller_Indices;
int TotalMI;
double (*Scattering_data)[2];
double *Intensity_data;
int (*Miller_Indices)[3], *Miller_Indices_ROF;
double (*KVectorSet)[3];
double *KVectorSetMag;
double *rescale_factor;

// Physical Parameters
int NumConform;
double (***ActualCoor)[3], (**ActualSolCoor)[3];
double (***atom)[3], (**solatom)[3];
double **B_factors, **Occ_Prob;

// Protein/Amino Acid Parameters
char AA3_type[21][4] = {"", "ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "CYS", "MET", "GLY",
	"PRO", "SER", "THR", "TRP", "TYR", "ILE", "LEU", "VAL", "PHE", "ALA"};
char (**ResAtomName)[8];
int AA[91],lenAA[21], lenAAH[21],*ATR[21],NumSegs[21],*SegSize[21],**SegAtom[21];

int XPH = 1;
int Disulfide_Bonds;
int Histidine_Type;

char *Sequence;
char *ProID;
int *lenRP,*ATRP,*NumSegsRP,**SegSizeRP,***SegAtomRP;
double *PQ,PQS[3];
int ProLen,TotAtomsRP,TotAtoms,NumSol,*RT,NumCys,*CysIndex;

double (****INTRP)[3];
double (**parRP)[3],parSol[3][3];
int (*A2R)[2], **R2A, ****CONH;
double ****VXRR, (**VXRS)[3], VXSS[3][3];
double (*LJP)[2];

int (*BLAtoms)[2],NumBL;
int (*BAAtoms)[3],NumBA;
int NumDH,(*DHAtoms)[4];

// Motif Parametes
short int *SCMotifNum[21], SSMotifNum, CTMotifNum[21];
double NTMotif[5][3], OXTMotif[4][3], SolMotif[3][3];
double (**CTMotifs[21])[3],(***SCMotifs[21])[3], (*SSMotifs)[4][3];
double (*BAMotifs)[3][3];
double (**DHMotifs)[4][3];

// Constraint variables  and their weight/error variables

double (**DH)[4][3], (**DHA)[4][3], (**DHR)[4][3], (**DHB)[4][3], **etaDH, **DHerr, tDHerr;
double (**BA)[3][3], (**BAA)[3][3], (**BAR)[3][3], (**BAB)[3][3], **etaBA, **BAerr, tBAerr, (*BApar)[4];
double (**BL)[2][3], (**BLA)[2][3], (**BLR)[2][3], (**BLB)[2][3], **etaBL, **BLerr, tBLerr, (*BLpar)[2];
double (***SS)[2][3], (***SSA)[2][3], (***SSR)[2][3], (***SSB)[2][3], ***etaSS, ***SSerr, tSSerr; 
double (***CT)[3], (***CTA)[3], (***CTR)[3], (***CTB)[3], **etaCT, **CTerr, tCTerr;
double (****SC)[3], (****SCA)[3], (****SCR)[3], (****SCB)[3], ***etaSC, ***SCerr, tSCerr;
double (***VX)[16][3], (***VXA)[16][3], (***VXR)[16][3], (***VXB)[16][3], ***etaVX, ***VXerr, tVXerr;
float (***RD)[4][2], (***RDA)[4][2], (***RDB)[4][2];				// Reciprocal Density 
double *RDerr, *etaRD, tRDerr;

// Fourier Transform global variables
double *in_ft;
fftw_complex *out_ft;

// Variables needed for minimum cost matching (perm_proj)
int Match_Matrix_Size;  // Size of the Matrix
double **Match_Matrix;  // Cost Matrix
int *MinCost_Matching;  // Mincost matching

// Other Variables
int *SSBonds;
double **WeightsSS, (**SSStore)[4][3];
float ***Density_AllAtomO;

char errfile[50],statsfile[50],solfile[50],ProFile[50],etafile[50],reffile[50],initfile[50],pdbreffile[50];

int (*val_index), max_sort_size;
double *val;


// Structs

typedef struct {
	int X;
	int Y;
	int Z;
} Vec3DInt;
/*
typedef struct {
	double X;
	double Y;
	double Z;
} Vec3D;
*/

Vec3DInt MImax;
Vec3D CrystalSize;

static inline double sq(double diff)
        {
        return diff*diff;
        }

int valinc(const void *a,const void *b)
        {
        double arg1 = val[*(const int*)a];
        double arg2 = val[*(const int*)b];

        return (arg1 > arg2) - (arg1 < arg2);
        }


double urand(double a, double b)
        {
        double num;
        num = (b-a)*(((double)rand())/RAND_MAX)+a;
        return num;
        }


static inline double safexp(double x) 
	{
	return (x > 700) ? 1e300 : (x < -700) ? 0 : exp(x);
	}

static inline double norm(double u[3])
        {
        return u[0]*u[0]+u[1]*u[1]+u[2]*u[2];
        }

static inline double dot_prod(double u[3],double v[3])
        {
        return u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
        }

static inline double trip_prod(double n[3], double u[3],double v[3])
        {
        return n[0]*(u[1]*v[2]-u[2]*v[1]) + n[1]*(u[2]*v[0]-u[0]*v[2]) + n[2]*(u[0]*v[1]-u[1]*v[0]);
        }

int miller_to_reciprocal_index(int h, int k, int l)
	{

	if (h < 0 || k < 0 || l < 0) 
		{
		fprintf(stderr, "Error: h,k,l can not be negative\n");
		exit(EXIT_FAILURE);
		return -1; 
		}

	return h * MImax.Y * MImax.Z + k * MImax.Z + l;
	}

void reciprocal_index_to_miller(int index, int miller_index[3])
	{
	int h, k, l;

	if (index < 0) 
		{
		fprintf(stderr, "Error: index cannot be negative\n");
		exit(EXIT_FAILURE);
		}

	// Integer division and modulo to extract h,k,l
	miller_index[0] = index / (MImax.Y * MImax.Z);
	index = index % (MImax.Y * MImax.Z);

	miller_index[1] = index / MImax.Z;
	miller_index[2] = index % MImax.Z;

	if (miller_index[0] >= MImax.X || miller_index[1] >= MImax.Y || miller_index[2] >= MImax.Z) 
		{
		fprintf(stderr, "Error: index out of bounds\n");
		exit(EXIT_FAILURE);
		}
	}

void create_angle_motif(double motif[3][3], double parm[4])
	{
	// bond angle must be in radians
	
        for(int m=0;m<3;++m)
		for(int n=0;n<3;++n)
			motif[m][n] = 0.;

	// middle atom is at origin
	// first atom is along the x-axis
	// and the last atom is in the xy plane
	
	motif[0][0] = parm[0]; 	
	motif[2][0] = parm[1]*cos(parm[2]);
	motif[2][1] = parm[1]*sin(parm[2]);

	// shift the motif to the origin
	
	double COM[3];

	COM[0] = (motif[0][0] + motif[2][0])/3.;
	COM[1] = motif[2][1]/3.;
	COM[2] = 0.;

        for(int m=0;m<3;++m)
		for(int n=0;n<3;++n)
			motif[m][n] -= COM[n];
	
	// Check if leaving the z coordinates set to zero doesn't run into issues when doing motif projection.
	// When the motif is perfectly linear, I remember having to add epsilon to the motif to not run into issues.
	}

void VEProj (double atom1[3], double atom2[3], double newatom1[3], double newatom2[3], double dmin)
        {
        int i;
        double dist;

        dist = 0.;
        for(i=0;i<3;++i)
		{
                dist += sq(atom2[i]-atom1[i]);
		newatom1[i] = atom1[i];
		newatom2[i] = atom2[i];
		}

        dist = sqrt(dist);

        if (dist < dmin)
		for(i=0;i<3;++i)
                        {
                        newatom1[i] += ((dmin-dist)/(2*dist))*(atom1[i]-atom2[i]);
                        newatom2[i] -= ((dmin-dist)/(2*dist))*(atom1[i]-atom2[i]);
                        }
        }

void get_P212121_main_copy(double main_atom_position[3], double atom_position[3], int which_unit)
        {
        if (which_unit == 0)
                for(int i=0;i<3;++i)
                        main_atom_position[i] = atom_position[i];

        else if (which_unit == 1)
                {
                main_atom_position[0] = -atom_position[0] + CrystalSize.X/2.;
                main_atom_position[1] = -atom_position[1];
                main_atom_position[2] = atom_position[2] - CrystalSize.Z/2.;
                }

        else if (which_unit == 2)
                {
                main_atom_position[0] = -atom_position[0];
                main_atom_position[1] = atom_position[1] - CrystalSize.Y/2.;
                main_atom_position[2] = -atom_position[2] + CrystalSize.Z/2.;
                }

        else if (which_unit == 3)
                {
                main_atom_position[0] = atom_position[0] - CrystalSize.X/2.;
                main_atom_position[1] = -atom_position[1] + CrystalSize.Y/2.;
                main_atom_position[2] = -atom_position[2];
                }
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

static inline void get_space_group_kvector(double kin[3], int which_unit, double kout[3])
	{
        if (which_unit == 0)
		memcpy(kout, kin, 3 * sizeof(double));
        else if (which_unit == 1)
		memcpy(kout, (double []) {-kin[0], -kin[1], kin[2]}, 3 * sizeof(double));
        else if (which_unit == 2)
		memcpy(kout, (double []) {-kin[0], kin[1], -kin[2]}, 3 * sizeof(double));
        else if (which_unit == 3)
		memcpy(kout, (double []) {kin[0], -kin[1], -kin[2]}, 3 * sizeof(double));
	}

void VEProj_P212121 (double atom1[3], double atom2[3], double newatom1[3], double newatom2[3], double dmin, int space_group_units)
	{
	int index1 = space_group_units / 4;
	int index2 = space_group_units % 4;
	
	double temp_atom1[3], temp_atom2[3], diff_vector[3];

	get_space_group_atom (atom1, index1, temp_atom1);
	get_space_group_atom (atom2, index2, temp_atom2);

        double dist = 0.;

        for(int i=0;i<3;++i)
		{
                dist += sq(temp_atom2[i]-temp_atom1[i]);
                diff_vector[i] = temp_atom1[i] - temp_atom2[i];
		}

        dist = sqrt(dist);

        if (dist < dmin)
                for(int i=0;i<3;++i)
                        {
                        temp_atom1[i] += ((dmin-dist)/(2*dist))*diff_vector[i];
                        temp_atom2[i] -= ((dmin-dist)/(2*dist))*diff_vector[i];
                        }

	get_P212121_main_copy(newatom1, temp_atom1, index1);
	get_P212121_main_copy(newatom2, temp_atom2, index2);

	}


double get_gaussian_density(double disSquared,int atom_type, double bfactor)
	{
	static const double Gauss_Parms[5][5][2] = {
		{   // Group C
		    {2.310000, 20.843899},   // C_a1, C_b1
		    {1.020000, 10.207500},   // C_a2, C_b2
		    {1.588600, 0.568700},    // C_a3, C_b3
		    {0.865000, 51.651199},   // C_a4, C_b4
		    {0.215600, 0.0}    	     // C_c
		},
		{   // Group N
		    {12.212600, 0.005700},    // N_a1, N_b1
		    {3.132200, 9.893300},     // N_a2, N_b2
		    {2.012500, 28.997499},    // N_a3, N_b3
		    {1.166300, 0.582600},     // N_a4, N_b4
		    {-11.528999, 0.0}         // N_c
		},
		{   // Group O
		    {3.048500, 13.277100},    // O_a1, O_b1
		    {2.286800, 5.701100},     // O_a2, O_b2
		    {1.546300, 0.323900},     // O_a3, O_b3
		    {0.867000, 32.908897},    // O_a4, O_b4
		    {0.250800, 0.0}    	      // O_c
		},
		{   // Group S
		    {6.905300, 1.467900},     // S_a1, S_b1
		    {5.203400, 22.215099},    // S_a2, S_b2
		    {1.437900, 0.253600},     // S_a3, S_b3
		    {1.586300, 56.172001},    // S_a4, S_b4
		    {0.866900, 0.0}    	      // S_c
		},

//		{   // Group H
//		    {0.493002, 10.510900},     // H_a1, H_b1
//		    {0.322912, 26.125700},     // H_a2, H_b2
//		    {0.140191, 3.142360},      // H_a3, H_b3
//		    {0.040810, 57.799698},     // H_a4, H_b4
//		    {0.003038, 0.0}    	       // H_c
//		}

		{   // Group H
		    {0.489918, 20.6593},     // H_a1, H_b1
		    {0.262003, 7.74039},     // H_a2, H_b2
		    {0.196767, 49.5519},     // H_a3, H_b3
		    {0.049879, 2.20159},     // H_a4, H_b4
		    {0.001305, 0.0}          // H_c
		}
	};

	int n;
	double h,w,x;
	const double a1 = 4*M_PI*M_PI*disSquared;
	double temp_value = 0.;

	for (n=0;n<5;++n)
		{
		h = Gauss_Parms[atom_type][n][0];
		w = Gauss_Parms[atom_type][n][1] + bfactor;
		x = 4*M_PI/w;
		temp_value += x*sqrt(x)*h*safexp(-a1/w);
		}

	return temp_value;
	}

void get_reciprocal_density_allatoms_origin()
	{

	static const double Gauss_Parms[5][5][2] = {
		{   // Group C
		    {2.310000, 20.843899},   // C_a1, C_b1
		    {1.020000, 10.207500},   // C_a2, C_b2
		    {1.588600, 0.568700},    // C_a3, C_b3
		    {0.865000, 51.651199},   // C_a4, C_b4
		    {0.215600, 0.0}    	     // C_c
		},
		{   // Group N
		    {12.212600, 0.005700},    // N_a1, N_b1
		    {3.132200, 9.893300},     // N_a2, N_b2
		    {2.012500, 28.997499},    // N_a3, N_b3
		    {1.166300, 0.582600},     // N_a4, N_b4
		    {-11.528999, 0.0}         // N_c
		},
		{   // Group O
		    {3.048500, 13.277100},    // O_a1, O_b1
		    {2.286800, 5.701100},     // O_a2, O_b2
		    {1.546300, 0.323900},     // O_a3, O_b3
		    {0.867000, 32.908897},    // O_a4, O_b4
		    {0.250800, 0.0}    	      // O_c
		},
		{   // Group S
		    {6.905300, 1.467900},     // S_a1, S_b1
		    {5.203400, 22.215099},    // S_a2, S_b2
		    {1.437900, 0.253600},     // S_a3, S_b3
		    {1.586300, 56.172001},    // S_a4, S_b4
		    {0.866900, 0.0}    	      // S_c
		},
		{   // Group H
		    {0.493002, 10.510900},     // H_a1, H_b1
		    {0.322912, 26.125700},     // H_a2, H_b2
		    {0.140191, 3.142360},      // H_a3, H_b3
		    {0.040810, 57.799698},     // H_a4, H_b4
		    {0.003038, 0.0}    	       // H_c
		}

	};


	const int totalMI = MImax.X * MImax.Y * MImax.Z;

        Density_AllAtomO = malloc(NumConform*sizeof(float**));

	for (int c = 0; c < NumConform; ++c)
		{
		Density_AllAtomO[c] = malloc(TotAtoms*sizeof(float*));

		for (int m = 0; m < TotAtoms; ++m) 
			Density_AllAtomO[c][m] = malloc(totalMI*sizeof(float));
		}

	int miller_index[3];

	for (int c = 0; c < NumConform; ++c)
		for (int m = 0; m < TotAtoms; ++m) 
			{
			int atom_type = ATRP[m]; 
			
			for (int i = 0; i < totalMI; ++i)
				{
				Density_AllAtomO[c][m][i] = 0.;

				reciprocal_index_to_miller(i, miller_index);

				double miller_constant = sq(miller_index[0]/CrystalSize.X) + sq(miller_index[1]/CrystalSize.Y) + sq(miller_index[2]/CrystalSize.Z);

				for (int n = 0; n < 5; ++n)
					{
					double h = Gauss_Parms[atom_type][n][0];
					double w = Gauss_Parms[atom_type][n][1] + B_factors[c][m];
					
					Density_AllAtomO[c][m][i] += h * safexp(-w * miller_constant / 4.);
					}
				}
			}
	}

void get_reciprocal_density_atom(double atom_position[3], float (*new_density)[4][2], float *density_origin)
	{
	double kr;
	const int totalMI = MImax.X * MImax.Y * MImax.Z;
	int miller_index[3];
	double kvector[3];
	double p213_atom_position[3];

	for (int i = 0; i < totalMI; ++i)
		{
		reciprocal_index_to_miller(i, miller_index);

		kvector[0] = 2 * M_PI * miller_index[0]/CrystalSize.X;
		kvector[1] = 2 * M_PI * miller_index[1]/CrystalSize.Y;
		kvector[2] = 2 * M_PI * miller_index[2]/CrystalSize.Z;

		for (int p = 0; p < 4; ++p)
			{
			get_space_group_atom (atom_position, p, p213_atom_position);
			kr = dot_prod(kvector, p213_atom_position);

			new_density[i][p][0] = density_origin[i] * cos(kr);
			new_density[i][p][1] = density_origin[i] * sin(kr);
			}
		}
	}


void ShortProj(int num_atoms, double (*out)[3], double (*in)[3], double (*EP)[3], double shortrad)
        {
        int m,n;
        double rmsd = 0.;

        for(m=0;m<num_atoms;++m)
                for(n=0;n<3;++n)
                        rmsd += sq(EP[m][n] - in[m][n]);

        rmsd = sqrt(rmsd/num_atoms);

        shortrad /= rmsd;

        if (shortrad < 1.)
                {
                for(m=0;m<num_atoms;++m)
                        for(n=0;n<3;++n)
                                out[m][n] = (1.-shortrad)*EP[m][n] + shortrad*in[m][n];
                }
        else
                {
                for(m=0;m<num_atoms;++m)
                        for(n=0;n<3;++n)
                                out[m][n] = in[m][n];
                }
        }


void proj_bondlen( double at[2][3], double new_at[2][3], double actual_bond_length, double max_delta)
	{
	double proj_bond_length;
	int n;

	double cur_bond_length = 0.;
	for(n=0;n<3;++n)
		{
		cur_bond_length += sq(at[0][n] - at[1][n]);
		new_at[0][n] = at[0][n];
		new_at[1][n] = at[1][n];
		}

	cur_bond_length = sqrt(cur_bond_length);

	if (fabs(actual_bond_length - cur_bond_length) < max_delta)
		return;
	else if (actual_bond_length < cur_bond_length)
		proj_bond_length = actual_bond_length + max_delta;
	else
		proj_bond_length = actual_bond_length - max_delta;

	for(n=0;n<3;++n)
		{
		new_at[0][n] += ((proj_bond_length - cur_bond_length)/(2*cur_bond_length))*(at[0][n]-at[1][n]);
		new_at[1][n] -= ((proj_bond_length - cur_bond_length)/(2*cur_bond_length))*(at[0][n]-at[1][n]);
		}
	}

void mapping_RD_full_unit_tangent_filter(double rin[3], float (*RDin)[4][2], int num_iter, float *density_origin, double alpha, double gsq, double *eta)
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
			//diagonal_matrix[i] += sq(eta[k] * density_origin[k] * KVectorSet[k][i]) * rescale_factor[k];
			if (KVectorSetMag[k] > filter_strength)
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
			//temp_k = sq(eta[k]) * rescale_factor[k] * density_origin[k];

			if (KVectorSetMag[k] > filter_strength)
				temp_k = sq(eta[k]) * density_origin[k];
			else
				continue;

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


void initialize_weights()
        {
        for (int c=0;c<NumConform;++c)
                for(int i=0; i<TotAtoms; ++i)
                        for(int j=i+1; j<TotAtoms; ++j)
                                etaVX[c][i][j] = 1.;

        if (Disulfide_Bonds)
                for (int c=0;c<NumConform;++c)
                        for (int i=0;i<NumCys;++i)
                                for (int j=0;j<NumCys;++j)
                                        etaSS[c][i][j] = 1.;

        for (int c=0;c<NumConform;++c)
                for (int i=0;i<ProLen-1;++i)
                        etaCT[c][i] = 1.;

        for (int c=0;c<NumConform;++c)
                for (int i=0;i<ProLen;++i)
                        for(int j=0;j<NumSegsRP[i];++j)
                                etaSC[c][i][j] = 1.;

        for(int c=0;c<NumConform;++c)
                for(int i=0;i<NumBA;++i)
                        etaBA[c][i] = 1.;

        for(int c=0;c<NumConform;++c)
                for(int i=0;i<NumDH;++i)
                        etaDH[c][i] = 1.;

        for(int c=0;c<NumConform;++c)
                for(int i=0;i<NumBL;++i)
                        etaBL[c][i] = 1.;

        for (int i=0;i<TotalMI;++i)
                etaRD[i] = 1.;
        }

void manual_initialize_weights()
        {
        for (int c=0;c<NumConform;++c)
                for(int i=0; i<TotAtoms; ++i)
                        for(int j=i+1; j<TotAtoms; ++j)
                                etaVX[c][i][j] = 1.;

        if (Disulfide_Bonds)
                for (int c=0;c<NumConform;++c)
                        for (int i=0;i<NumCys;++i)
                                for (int j=0;j<NumCys;++j)
                                        etaSS[c][i][j] = 10.;

        for (int c=0;c<NumConform;++c)
                for (int i=0;i<ProLen-1;++i)
                        etaCT[c][i] = 10.;

        for (int c=0;c<NumConform;++c)
                for (int i=0;i<ProLen;++i)
                        for(int j=0;j<NumSegsRP[i];++j)
                                etaSC[c][i][j] = 10.;

        for(int c=0;c<NumConform;++c)
                for(int i=0;i<NumBA;++i)
                        etaBA[c][i] = 10.;

        for(int c=0;c<NumConform;++c)
                for(int i=0;i<NumBL;++i)
                        etaBL[c][i] = 10.;

        for(int c=0;c<NumConform;++c)
                for(int i=0;i<NumDH;++i)
                        etaDH[c][i] = 10.;

        for (int i=0;i<TotalMI;++i)
                etaRD[i] = 1.;
        }

void changeVar(double (***VXo)[16][3], double (****SCo)[3], double (***CTo)[3], double (***SSo)[2][3], double (**BLo)[2][3], double (**BAo)[3][3], double (**DHo)[4][3])
        {
        int i,j,m,n,k,c,p;

        for (c=0;c<NumConform;++c)
		for(i=0;i<NumBL;++i)
			for(m=0;m<2;++m)
				for (n=0;n<3;++n)
					BLo[c][i][m][n] = atom[c][A2R[BLAtoms[i][m]][0]][A2R[BLAtoms[i][m]][1]][n];
		
        for (c=0;c<NumConform;++c)
		for(i=0;i<NumBA;++i)
			for(m=0;m<3;++m)
				for (n=0;n<3;++n)
					BAo[c][i][m][n] = atom[c][A2R[BAAtoms[i][m]][0]][A2R[BAAtoms[i][m]][1]][n];

        for (c=0;c<NumConform;++c)
		for(i=0;i<NumDH;++i)
			for(m=0;m<4;++m)
				for (n=0;n<3;++n)
					DHo[c][i][m][n] = atom[c][A2R[DHAtoms[i][m]][0]][A2R[DHAtoms[i][m]][1]][n];

        for (c=0;c<NumConform;++c)
		for (i=0;i<NumCys;++i)
			for (j=0;j<NumCys;++j)
				for (n=0;n<3;++n)
					{
					SSo[c][i][j][0][n] = atom[c][CysIndex[i]][5][n];
					SSo[c][i][j][1][n] = atom[c][CysIndex[j]][5][n];
					}

        for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen-1;++i)
			for (n=0;n<3;++n)
				{
				CTo[c][i][0][n] = atom[c][i][1][n];
				CTo[c][i][1][n] = atom[c][i][2][n];
				CTo[c][i][2][n] = atom[c][i][3][n];

				CTo[c][i][3][n] = atom[c][i+1][0][n];
				CTo[c][i][4][n] = atom[c][i+1][1][n];

				if (RT[i+1] != 11)
					CTo[c][i][5][n] = atom[c][i+1][lenAAH[RT[i+1]]-1][n];
				}


        for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen;++i)
			for (j=0;j<NumSegsRP[i];++j)
				for (k=0;k<SegSizeRP[i][j];++k)
					for (n=0;n<3;++n)
						SCo[c][i][j][k][n] = atom[c][i][SegAtomRP[i][j][k]][n];

        for (c=0;c<NumConform;++c)
		for(i=0;i<TotAtoms;++i)
			for(j=0;j<TotAtoms;++j)
				for(p=0;p<16;++p)
					for (k=0;k<3;++k)
						{
						if (i < TotAtomsRP)
							{
							int res_num = A2R[i][0];
							int atom_num = A2R[i][1];
							VXo[c][i][j][p][k] = atom[c][res_num][atom_num][k]; 	
							}
						else
							VXo[c][i][j][p][k] = solatom[c][i - TotAtomsRP][k]; 	
						}
        }

void projA(double (***VXo)[16][3], double (****SCo)[3], double (***CTo)[3], double (***SSo)[2][3], double (**BLo)[2][3], double (**BAo)[3][3], double (**DHo)[4][3])
	{
        int i,j,m,n,p,c,z,sizeCT;
	double dis1,dis2,srad,temp_diff,curmin_diff;
	double max_delta_proj;
	
	// Bond Length Constraint

        for(c=0;c<NumConform;++c)
		for(i=0;i<NumBL;++i)
			proj_bondlen(BLo[c][i], BLA[c][i], BLpar[i][0], BLpar[i][1]);

	// Bond Angle Constraint

	double tempBA[3][3];

        for(c=0;c<NumConform;++c)
		for(i=0;i<NumBA;++i)
			{
			totiter = 10;
			motifproj(3,BAMotifs[i],BAo[c][i],tempBA);
			temp_diff = RMSD(3,BAo[c][i],tempBA);
			max_delta_proj = (BApar[i][0]+BApar[i][1])*BApar[i][3];
			if (max_delta_proj < 0.01)
				max_delta_proj = 0.01;
			ShortProj(3, BAA[c][i], BAo[c][i], tempBA, max_delta_proj);
			}

	// Dihedral Constraint

	double tempDH[4][3];

/*
        for(c=0;c<NumConform;++c)
		for(i=0;i<NumDH;++i)
			for(p=0;p<4;++p)
				for(n=0;n<3;++n)
					DHA[c][i][p][n] = DHo[c][i][p][n];
*/

        for(c=0;c<NumConform;++c)
		for(i=0;i<NumDH;++i)
			{
			if (ResAtomName[A2R[DHAtoms[i][0]][0]][A2R[DHAtoms[i][0]][1]][0] == 'H' || ResAtomName[A2R[DHAtoms[i][3]][0]][A2R[DHAtoms[i][3]][1]][0] == 'H')
				{
				for(p=0;p<4;++p)
					for(n=0;n<3;++n)
						DHA[c][i][p][n] = DHo[c][i][p][n];
			
				continue;
				}

			if (RT[A2R[DHAtoms[i][0]][0]] == 11 || RT[A2R[DHAtoms[i][1]][0]] == 11 || RT[A2R[DHAtoms[i][2]][0]] == 11 || RT[A2R[DHAtoms[i][3]][0]] == 11)
				{
				for(p=0;p<4;++p)
					for(n=0;n<3;++n)
						DHA[c][i][p][n] = DHo[c][i][p][n];
			
				continue;
				}

			curmin_diff = FLT_MAX;
			totiter = 20;
			for(z=0;z<2;++z)
				{
				motifproj(4,DHMotifs[i][z],DHo[c][i],tempDH);
				temp_diff = RMSD(4,DHo[c][i],tempDH);

				if (temp_diff < curmin_diff)
					{
					curmin_diff = temp_diff;
					ShortProj(4, DHA[c][i], DHo[c][i], tempDH, 0.03);
					}
				}
			}

	// Disulphide bond
	
	double SS_min = 2.01;
	double SS_max = 2.06;

	if (Disulfide_Bonds)
		for (c=0;c<NumConform;++c)
			{
			for (i=0;i<NumCys;++i)
				for (j=0;j<NumCys;++j)
					{
					WeightsSS[i][j] = FLT_MAX;

					if (i == j)
						continue;
			
					dis1 = 0.;
					for(n=0;n<3;++n)
						{
						dis1 += sq(SSo[c][i][j][0][n] -  SSo[c][i][j][1][n]);
						SSA[c][i][j][0][n] = SSo[c][i][j][0][n];
						SSA[c][i][j][1][n] = SSo[c][i][j][1][n];
						}

					dis1 = sqrt(dis1); 

					WeightsSS[i][j] = (dis1 < SS_min) ? 0.5*sq(SS_min - dis1) : ((dis1 > SS_max) ? 0.5*sq(dis1 - SS_max) : 0.);
					WeightsSS[i][j] *= sq(etaSS[c][i][j]);	
					}


			Match_Matrix_Size = NumCys; 
			Match_Matrix = WeightsSS;
			MinCost_Matching = SSBonds;

			perm_proj(Match_Matrix,MinCost_Matching);

			for (i=0;i<NumCys;++i)
				{
				j = SSBonds[i];

				dis1 = 0.;
				for(n=0;n<3;++n)
					dis1 += sq(SSo[c][i][j][0][n] -  SSo[c][i][j][1][n]);
				dis1 = sqrt(dis1); 

				dis2 = (dis1 < SS_min) ? SS_min : ((dis1 > SS_max) ? SS_max : dis1);  

				for(n=0;n<3;++n)
					{
					SSA[c][i][j][0][n] += ((dis2-dis1)/(2*dis1))*(SSo[c][i][j][0][n]-SSo[c][i][j][1][n]);
					SSA[c][i][j][1][n] -= ((dis2-dis1)/(2*dis1))*(SSo[c][i][j][0][n]-SSo[c][i][j][1][n]);
					}
				}
			}

	// CT constraint

	int MotifNum;
        double tempCT[6][3];
        srad = 0.08;

        for (c=0;c<NumConform;++c)
		for(i=0;i<ProLen-1;++i)
			{
			curmin_diff = FLT_MAX;
			totiter = 10;
			sizeCT = (RT[i+1] != 11) ? 6 : 5;

			//for(z=0;z<CTMotifNum[RT[i+1]];++z)
			MotifNum = (CTMotifNum[RT[i+1]] > 4) ? 4 : CTMotifNum[RT[i+1]];
			for(z=0;z<MotifNum;++z)
				{
				motifproj(sizeCT,CTMotifs[RT[i+1]][z],CTo[c][i],tempCT);
				temp_diff = RMSD(sizeCT,CTo[c][i],tempCT);

				if (temp_diff < curmin_diff)
					{
					curmin_diff = temp_diff;
					for(j=0;j<sizeCT;++j)
						for(n=0;n<3;++n)
							CTA[c][i][j][n] = tempCT[j][n];
					}
				}

			ShortProj(sizeCT, CTA[c][i], CTo[c][i], CTA[c][i], srad);
			temp_diff = RMSD(sizeCT,CTo[c][i],CTA[c][i]);
			}

        // SC Constraint

        double tempSC[16][3];
        srad = 0.04;

        for (c=0;c<NumConform;++c)
		{
		for(i=0;i<ProLen;++i)
			for(j=0;j<NumSegs[RT[i]];++j)
				{
				curmin_diff = FLT_MAX;

				MotifNum = (RT[i] != 11 && SCMotifNum[RT[i]][j] > 4) ? 4 : SCMotifNum[RT[i]][j];

				//for(z=0;z<SCMotifNum[RT[i]][j];++z)
				for(z=0;z<MotifNum;++z)
					{
					totiter = 10;

					motifproj(SegSize[RT[i]][j],SCMotifs[RT[i]][j][z],SCo[c][i][j],tempSC);

					temp_diff = RMSD(SegSize[RT[i]][j],SCo[c][i][j],tempSC);

					if (temp_diff < curmin_diff)
						{
						curmin_diff = temp_diff;

						for(m=0;m<SegSize[RT[i]][j];++m)
							for(n=0;n<3;++n)
								SCA[c][i][j][m][n] = tempSC[m][n];
						}
					}

				ShortProj(SegSize[RT[i]][j], SCA[c][i][j], SCo[c][i][j], SCA[c][i][j], srad);
				}

		// NTMotif projection can lead to issues when checking the algorithm around the true solution as hydrogen atoms might not be labelled correctly
	 
		motifproj(5,NTMotif,SCo[c][0][NumSegs[RT[0]]],SCA[c][0][NumSegs[RT[0]]]);
		ShortProj(5, SCA[c][0][NumSegs[RT[0]]], SCo[c][0][NumSegs[RT[0]]], SCA[c][0][NumSegs[RT[0]]], 0.05);

		motifproj(4,OXTMotif,SCo[c][ProLen-1][NumSegs[RT[ProLen-1]]],SCA[c][ProLen-1][NumSegs[RT[ProLen-1]]]);
		ShortProj(4,SCA[c][ProLen-1][NumSegs[RT[ProLen-1]]],SCo[c][ProLen-1][NumSegs[RT[ProLen-1]]],SCA[c][ProLen-1][NumSegs[RT[ProLen-1]]],srad);

		//printf("%lf\n",RMSD(5,SCo[c][0][NumSegs[RT[0]]],SCA[c][0][NumSegs[RT[0]]]));
		//printf("%lf\n",RMSD(4,SCo[c][ProLen-1][NumSegs[RT[ProLen-1]]],SCA[c][ProLen-1][NumSegs[RT[ProLen-1]]]));
		}

	// Density Constraint

	// Writing this in row-order form to read the values more efficiently

	int totalMI = MImax.X * MImax.Y * MImax.Z;
	int index;
	double scattering_diff[totalMI][2]; 

	for (i=0;i<totalMI;++i)
		{
		scattering_diff[i][0] = 0.;
		scattering_diff[i][1] = 0.;
		}

	for (i=0;i<Num_Miller_Indices;++i)
		{
		index =  Miller_Indices_ROF[i];

		scattering_diff[index][0] = -Scattering_data[i][0];
		scattering_diff[index][1] = -Scattering_data[i][1];
		}

	for (c=0;c<NumConform;++c)
		for(m=0;m<TotAtoms;++m)
			for (i=0;i<Num_Miller_Indices;++i)
				{

				index =  Miller_Indices_ROF[i];
				for (p=0;p<4;++p)
					{
					scattering_diff[index][0] += Occ_Prob[c][m] * RD[c][m][index][p][0];
					scattering_diff[index][1] += Occ_Prob[c][m] * RD[c][m][index][p][1];
					}
				}

	double lagrange_factor = 0.;

	for (c=0;c<NumConform;++c)
		for(m=0;m<TotAtoms;++m)
			lagrange_factor += 4. * sq(Occ_Prob[c][m]); 

	// No phase 
/*
	int index;
	double mean_scattering_vector[TotalMI][2]; 

	for (i=0;i<TotalMI;++i)
		{
		mean_scattering_vector[i][0] = 0.;
		mean_scattering_vector[i][1] = 0.;
		}

	for (c=0;c<NumConform;++c)
		for(m=0;m<TotAtoms;++m)
			for (i=0;i<Num_Miller_Indices;++i)
				{
				int h = Miller_Indices[i][0];
				int k = Miller_Indices[i][1];
				int l = Miller_Indices[i][2];

				index =  miller_to_reciprocal_index(h, k, l);

				for (p=0;p<4;++p)
					{
					mean_scattering_vector[index][0] += Occ_Prob[c][m] * RD[c][m][index][p][0];
					mean_scattering_vector[index][1] += Occ_Prob[c][m] * RD[c][m][index][p][1];
					}
				}

	double lagrange_factor = 0.;

	for (c=0;c<NumConform;++c)
		for(m=0;m<TotAtoms;++m)
			lagrange_factor += sq(Occ_Prob[c][m]); 

	lagrange_factor *= 4.; // Space Group Units
*/	
/*
	double allowed_error = 0.1;
	double dev_mag;	// dev can be dependent on k, e.g., 1% of Scattering_data[i] 	
	double phase;
	double dev;
		
	for (i=0;i<Num_Miller_Indices;++i)
		{
		int h = Miller_Indices[i][0];
		int k = Miller_Indices[i][1];
		int l = Miller_Indices[i][2];

		index =  miller_to_reciprocal_index(h, k, l);

		phase = atan2(Scattering_data[i][1], Scattering_data[i][0]);
		
		for (z=0;z<2;++z)
			{

			//if (z == 0)
			//	dev = allowed_error * Scattering_data[i][z] * cos(phase);
			//else
			//	dev = allowed_error * Scattering_data[i][z] * sin(phase);
				
			dev = allowed_error * Scattering_data[i][z]; 

			if (fabs(scattering_diff[index][z]) < dev)
				scattering_diff[index][z] = 0.;

			else if (scattering_diff[index][z] > dev)
				scattering_diff[index][z] -= dev;

			else
				scattering_diff[index][z] += dev;
			}
		}

*/

	// pragma needs to be tested to determine the optimal way of collapsing
	#pragma omp parallel for collapse(2) schedule(static) 
	for (int c = 0; c < NumConform; ++c)
		for (int m = 0; m < TotAtoms; ++m) 
			{
                        double factor = Occ_Prob[c][m] / lagrange_factor;
                        for (int i = 0; i < TotalMI; ++i) 
                                {    
				if (KVectorSetMag[i] < filter_strength)
					for (int p = 0; p < 4; ++p) 
						for (int z = 0; z < 2; ++z) 
							RDA[c][m][i][p][z] = RD[c][m][i][p][z];
				
				else	
					{
					double delta_z[2] = {scattering_diff[i][0] * factor , scattering_diff[i][1] * factor};
					for (int p = 0; p < 4; ++p) 
						for (int z = 0; z < 2; ++z) 
							RDA[c][m][i][p][z] = RD[c][m][i][p][z] - delta_z[z];
					}
                                }    


			//for (int i = 0; i < totalMI; ++i)
			//	for (int p = 0; p < 4; ++p)
			//		for (int z = 0; z < 2; ++z)
			//			RDA[c][m][i][p][z] = RD[c][m][i][p][z] - (scattering_diff[i][z] * Occ_Prob[c][m] / lagrange_factor);
/*
			for (int i = 0; i < TotalMI; ++i)
				{
				double mag_mean_z = sq(mean_scattering_vector[i][0]) + sq(mean_scattering_vector[i][1]);

				// This is needed for reflections that don't have experimental densities associated
				if (mag_mean_z < 0.000001) // Not sure about this
					for (int p = 0; p < 4; ++p)
						for (int z = 0; z < 2; ++z)
							RDA[c][m][i][p][z] = RD[c][m][i][p][z];

				else
					{
					double factor = (sqrt(Intensity_data[i] / mag_mean_z) - 1) * (Occ_Prob[c][m] / lagrange_factor);
					double delta_z[2] = {mean_scattering_vector[i][0] * factor , mean_scattering_vector[i][1] * factor};

					for (int p = 0; p < 4; ++p)
						for (int z = 0; z < 2; ++z)
							RDA[c][m][i][p][z] = RD[c][m][i][p][z] - delta_z[z];
					}
				}
*/
			//////////////////////////////
			// Volume Exclusion Constraint
			//////////////////////////////

			if (m < TotAtomsRP)
				{
				int res_num1 = A2R[m][0];
				int atom_num1 = A2R[m][1];

				for(int j=m+1;j<TotAtomsRP;++j)
					{
					int res_num2 = A2R[j][0];
					int atom_num2 = A2R[j][1];

					if (CONH[res_num1][res_num2][atom_num1][atom_num2] != 0 && CONH[res_num1][res_num2][atom_num1][atom_num2] != 3)
						{
						// Free Variables, only writing to make the code more readable in other parts (reflect)
						for(int p=0;p<16;++p)
							for(int n=0;n<3;++n)
								{
								VXA[c][m][j][p][n] = VXo[c][m][j][p][n];
								VXA[c][j][m][p][n] = VXo[c][j][m][p][n];
								}
						continue;
						}

					double dmin = VXRR[res_num1][res_num2][atom_num1][atom_num2];

					for(int p=0;p<16;++p)
						VEProj_P212121(VXo[c][m][j][p], VXo[c][j][m][p], VXA[c][m][j][p], VXA[c][j][m][p], dmin, p);

					}

				for(int j=TotAtomsRP;j<TotAtoms;++j)
					{
					double dmin = VXRS[res_num1][atom_num1][0];   // 0 as we're only looking at the oxygen atom and ignoring H atoms

					for(int p=0;p<16;++p)
						VEProj_P212121(VXo[c][m][j][p], VXo[c][j][m][p], VXA[c][m][j][p], VXA[c][j][m][p], dmin, p);
					}
				}

			else
				{
				double dmin = VXSS[0][0];
				for(int j=m+1;j<TotAtoms;++j)
					for(int p=0;p<16;++p)
						VEProj_P212121(VXo[c][m][j][p], VXo[c][j][m][p], VXA[c][m][j][p], VXA[c][j][m][p], dmin, p);
				}

			// Reflect
			for(int j=m+1;j<TotAtoms;++j)
				for(int p=0;p<16;++p)
					for(int k=0;k<3;++k)
						{
						VXR[c][m][j][p][k] = 2.*VXA[c][m][j][p][k] - VX[c][m][j][p][k];
						VXR[c][j][m][p][k] = 2.*VXA[c][j][m][p][k] - VX[c][j][m][p][k];
						}
			}
	}


void reflect(double (***VXo)[16][3], double (****SCo)[3], double (***CTo)[3], double (***SSo)[2][3], double (**BLo)[2][3], double (**BAo)[3][3], double (**DHo)[4][3])
	{
        int i,j,m,n,k,c,p;

	for (c=0;c<NumConform;++c)
		for(i=0;i<NumBL;++i)
			for(p=0;p<2;++p)
				for(n=0;n<3;++n)
					BLR[c][i][p][n] = 2.*BLo[c][i][p][n] - BL[c][i][p][n];

	for (c=0;c<NumConform;++c)
		for(i=0;i<NumBA;++i)
			for(p=0;p<3;++p)
				for(n=0;n<3;++n)
					BAR[c][i][p][n] = 2.*BAo[c][i][p][n] - BA[c][i][p][n];

	for (c=0;c<NumConform;++c)
		for(i=0;i<NumDH;++i)
			for(p=0;p<4;++p)
				for(n=0;n<3;++n)
					DHR[c][i][p][n] = 2.*DHo[c][i][p][n] - DH[c][i][p][n];

	// Moved this to projA to include it in the pragma call 
/*
        for (c=0;c<NumConform;++c)
		for(i=0;i<TotAtoms;++i)
			for(j=0;j<TotAtoms;++j)
				for(p=0;p<16;++p)
					for(k=0;k<3;++k)
						VXR[c][i][j][p][k] = 2.*VXo[c][i][j][p][k] - VX[c][i][j][p][k];
*/

	if (Disulfide_Bonds)
		for (c=0;c<NumConform;++c)
			for (i=0;i<NumCys;++i)
				for (j=0;j<NumCys;++j)
					for(p=0;p<2;++p)
						for(n=0;n<3;++n)
							SSR[c][i][j][p][n] = 2.*SSo[c][i][j][p][n] - SS[c][i][j][p][n];

	int SizeCT;
	for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen-1;++i)
			{
			SizeCT = (RT[i+1] != 11) ? 6 : 5;
			for(p=0;p<SizeCT;++p)
				for(n=0;n<3;++n)
					CTR[c][i][p][n] = 2.*CTo[c][i][p][n] - CT[c][i][p][n];
			}

	for (c=0;c<NumConform;++c)
		for(i=0;i<ProLen;++i)
			for(j=0;j<NumSegsRP[i];++j)
				for(m=0;m<SegSizeRP[i][j];++m)
					for(n=0;n<3;++n)
						SCR[c][i][j][m][n] = 2.*SCo[c][i][j][m][n] - SC[c][i][j][m][n];

/*
	// Reflecting RD in projB to avoid parallelization overhead
	// Moved to projB instead of projA as there is no RDR variables

	int totalMI = MImax.X * MImax.Y * MImax.Z;

	for (c = 0; c < NumConform; ++c)
		for (m = 0; m < TotAtoms; ++m) 
			for (i = 0; i < totalMI; ++i)
				for (p = 0; p < 4; ++p)
					for (int z = 0; z < 2; ++z)
						RDR[c][m][i][p][z] = 2. * RDo[c][m][i][p][z] - RD[c][m][i][p][z]; 
*/
	}


void projB(double (***VXo)[16][3], double (****SCo)[3], double (***CTo)[3], double (***SSo)[2][3], double (**BLo)[2][3], double (**BAo)[3][3], double (**DHo)[4][3])
	{
        int i,j,k,h,l,m,n,p,c,atom_type,SizeDE;
        double NumVar[NumConform][ProLen][26],NumVarSol[NumConform][NumSol];

	for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen;++i)
			for (j=0;j<lenRP[i];++j)
				{
				NumVar[c][i][j] = 0.;

				for (n=0;n<3;++n)
					atom[c][i][j][n] = 0.;
				}

	for (c=0;c<NumConform;++c)
		for (i=0;i<NumSol;++i)
			{
			NumVarSol[c][i] = 0.;

			for (n=0;n<3;++n)
				solatom[c][i][n] = 0.;
			}

	for(c=0;c<NumConform;++c)
		for(i=0;i<NumBL;++i)
			for(m=0;m<2;++m)
				{
				NumVar[c][A2R[BLAtoms[i][m]][0]][A2R[BLAtoms[i][m]][1]] += sq(etaBL[c][i]);

				for(k=0; k<3; ++k)
					atom[c][A2R[BLAtoms[i][m]][0]][A2R[BLAtoms[i][m]][1]][k] += sq(etaBL[c][i])*BLo[c][i][m][k];
				}

	for(c=0;c<NumConform;++c)
		for(i=0;i<NumBA;++i)
			for(m=0;m<3;++m)
				{
				NumVar[c][A2R[BAAtoms[i][m]][0]][A2R[BAAtoms[i][m]][1]] += sq(etaBA[c][i]);

				for(k=0; k<3; ++k)
					atom[c][A2R[BAAtoms[i][m]][0]][A2R[BAAtoms[i][m]][1]][k] += sq(etaBA[c][i])*BAo[c][i][m][k];
				}

	for(c=0;c<NumConform;++c)
		for(i=0;i<NumDH;++i)
			for(m=0;m<4;++m)
				{
				NumVar[c][A2R[DHAtoms[i][m]][0]][A2R[DHAtoms[i][m]][1]] += sq(etaDH[c][i]);

				for(k=0; k<3; ++k)
					atom[c][A2R[DHAtoms[i][m]][0]][A2R[DHAtoms[i][m]][1]][k] += sq(etaDH[c][i])*DHo[c][i][m][k];
				}

	#pragma omp parallel for collapse(2) shared(NumVar, NumVarSol, atom, solatom, etaVX, VXo, A2R)
        for (int c=0;c<NumConform;++c)
		for(int i=0;i<TotAtoms;++i)
			{
			if (i < TotAtomsRP)
				{
				int res_num1 = A2R[i][0];
				int atom_num1 = A2R[i][1];

				for(int j=0;j<TotAtoms;++j)
					{
					if (i < j)
						{
						NumVar[c][res_num1][atom_num1] += 16.*sq(etaVX[c][i][j]);
						for(int p=0;p<16;++p)
							for (int k=0;k<3;++k)
								atom[c][res_num1][atom_num1][k] += sq(etaVX[c][i][j]) * VXo[c][i][j][p][k];
						}

					else if (i > j)
						{
						NumVar[c][res_num1][atom_num1] += 16.*sq(etaVX[c][j][i]);
						for(int p=0;p<16;++p)
							for (int k=0;k<3;++k)
								atom[c][res_num1][atom_num1][k] += sq(etaVX[c][j][i]) * VXo[c][i][j][p][k];
						}
					}
				}

			else
				{
				int sol_num1 = i - TotAtomsRP;

				for(int j=0;j<TotAtoms;++j)
					{
					if (i < j)
						{
						NumVarSol[c][sol_num1] += 16.*sq(etaVX[c][i][j]);
						for(int p=0;p<16;++p)
							for (int k=0;k<3;++k)
								solatom[c][sol_num1][k] += sq(etaVX[c][i][j]) * VXo[c][i][j][p][k];
						}

					else if (i > j)
						{
						NumVarSol[c][sol_num1] += 16.*sq(etaVX[c][j][i]);
						for(int p=0;p<16;++p)
							for (int k=0;k<3;++k)
								solatom[c][sol_num1][k] += sq(etaVX[c][j][i]) * VXo[c][i][j][p][k];
						}
					}
				}
			}

	for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen-1;++i)
			{
			NumVar[c][i][1] += sq(etaCT[c][i]);
			NumVar[c][i][2] += sq(etaCT[c][i]);
			NumVar[c][i][3] += sq(etaCT[c][i]);
			NumVar[c][i+1][0] += sq(etaCT[c][i]);
			NumVar[c][i+1][1] += sq(etaCT[c][i]);

			for (n=0;n<3;++n)
				{
				atom[c][i][1][n] += sq(etaCT[c][i])*CTo[c][i][0][n];
				atom[c][i][2][n] += sq(etaCT[c][i])*CTo[c][i][1][n];
				atom[c][i][3][n] += sq(etaCT[c][i])*CTo[c][i][2][n];
				atom[c][i+1][0][n] += sq(etaCT[c][i])*CTo[c][i][3][n];
				atom[c][i+1][1][n] += sq(etaCT[c][i])*CTo[c][i][4][n];
				}

			if (RT[i+1] != 11)
				{
				NumVar[c][i+1][lenAAH[RT[i+1]]-1] += sq(etaCT[c][i]);

				for (n=0;n<3;++n)
					atom[c][i+1][lenAAH[RT[i+1]]-1][n] += sq(etaCT[c][i])*CTo[c][i][5][n];
				}
			}

	for (c=0;c<NumConform;++c)
		for(i=0;i<ProLen;++i)
			for(j=0;j<NumSegsRP[i];++j)
				for(m=0;m<SegSizeRP[i][j];++m)
					{
					atom_type = SegAtomRP[i][j][m];
					NumVar[c][i][atom_type] += sq(etaSC[c][i][j]);

					for(n=0;n<3;++n)
						atom[c][i][atom_type][n] += sq(etaSC[c][i][j])*SCo[c][i][j][m][n];
					}

	if (Disulfide_Bonds)
		{
		for (c=0;c<NumConform;++c)
			for (i=0;i<NumCys;++i)
				for (j=0;j<NumCys;++j)
					{
					if (i==j)
						continue;

					NumVar[c][CysIndex[i]][5] += sq(etaSS[c][i][j]);
					NumVar[c][CysIndex[j]][5] += sq(etaSS[c][i][j]);

					for (n=0;n<3;++n)
						{
						atom[c][CysIndex[i]][5][n] += sq(etaSS[c][i][j])*SSo[c][i][j][0][n];
						atom[c][CysIndex[j]][5][n] += sq(etaSS[c][i][j])*SSo[c][i][j][1][n];
						}
					}
		}

	// Zeroth Order Approximation of the atom's positions

	for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen;++i)
			for(m=0; m<lenRP[i]; ++m)
				for (n=0;n<3;++n)
					atom[c][i][m][n] /= NumVar[c][i][m];

	for (c=0;c<NumConform;++c)
		for (i=0;i<NumSol;++i)
			for (n=0;n<3;++n)
				solatom[c][i][n] /= NumVarSol[c][i];

	// B projection on density variables

	// New Projection using tangent space approximation
	int num_iter = 3;
	const int totalMI = MImax.X * MImax.Y * MImax.Z;

	for (int i = 0; i < totalMI; ++i)	
		RDerr[i] = 0.;

	const double metric_k_squared = sq(metric_k);

	#pragma omp parallel for collapse(2) reduction(+:RDerr[:totalMI]) schedule(static) 
	for (int c = 0; c < NumConform; ++c)
		for (int m = 0; m < TotAtoms; ++m)
			{
			for (int i = 0; i < totalMI; ++i)	
				for (int p = 0; p < 4; ++p)
					{
					// Reflecting the reciprocal density before using it in projB
					// Doing this avoid parallelization overhead 
					// No RDR but RDB is used instead

					RDB[c][m][i][p][0] = 2. * RDA[c][m][i][p][0] - RD[c][m][i][p][0]; 
					RDB[c][m][i][p][1] = 2. * RDA[c][m][i][p][1] - RD[c][m][i][p][1]; 
					}

			if (m < TotAtomsRP)
				{
				int res_num = A2R[m][0];
				int atom_num = A2R[m][1];

				//mapping_RD_newton_full_unit(atom[c][res_num][atom_num], RDB[c][m], num_iter, Density_AllAtomO[c][m], NumVar[c][res_num][atom_num], metric_k_squared, etaRD);
				//mapping_RD_full_unit_tangent_filter(atom[c][res_num][atom_num], RDB[c][m], num_iter, Density_AllAtomO[c][m], NumVar[c][res_num][atom_num], metric_k_squared, etaRD);
				
				mapping_RD_full_unit_tangent(atom[c][res_num][atom_num], RDB[c][m], num_iter, Density_AllAtomO[c][m], NumVar[c][res_num][atom_num], metric_k_squared, etaRD);
				get_reciprocal_density_atom(atom[c][res_num][atom_num], RDB[c][m], Density_AllAtomO[c][m]);
				}
			else
				{
				int sol_num = m - TotAtomsRP;

				//mapping_RD_newton_full_unit(solatom[c][sol_num], RDB[c][m], num_iter, Density_AllAtomO[c][m], NumVarSol[c][sol_num], metric_k_squared, etaRD);
				//mapping_RD_full_unit_tangent_filter(solatom[c][sol_num], RDB[c][m], num_iter, Density_AllAtomO[c][m], NumVarSol[c][sol_num], metric_k_squared, etaRD);
				
				mapping_RD_full_unit_tangent(solatom[c][sol_num], RDB[c][m], num_iter, Density_AllAtomO[c][m], NumVarSol[c][sol_num], metric_k_squared, etaRD);
				get_reciprocal_density_atom(solatom[c][sol_num], RDB[c][m], Density_AllAtomO[c][m]);
				}

			double diff;

			for (int i = 0; i < TotalMI; ++i)	
				for (int p = 0; p < 4; ++p)
					for (int z = 0; z < 2; ++z)
						{
						diff = RDB[c][m][i][p][z] - RDA[c][m][i][p][z];
						RD[c][m][i][p][z] += beta*diff;
						RDerr[i] += sq(diff);
						}
			}	

	changeVar(VXB, SCB, CTB, SSB, BLB, BAB, DHB);
	}


void RRR()
        {
        int i,j,k,m,n,c,p,SizeDE;
        double diff,avgerr,totCons,totVar;

	projA(VX, SC, CT, SS, BL, BA, DH);
	reflect(VXA, SCA, CTA, SSA, BLA, BAA, DHA);
	projB(VXR, SCR, CTR, SSR, BLR, BAR, DHR);

	tBLerr = 0.;
	tBAerr = 0.;
	tDHerr = 0.;
        tSCerr = 0.;
        tCTerr = 0.;
        tSSerr = 0.;
        tVXerr = 0.;
	tRDerr = 0.;
	
        totVar = 0.;
        totCons = 0.;
        toterr = 0.;
        rigid_error = 0.;
        avgerr = 0.;

	for(c=0;c<NumConform;++c)
		for(i=0;i<NumBL;++i)
			{
			BLerr[c][i] = 0.; 

			for(p=0;p<2;++p)
				for(n=0;n<3;++n)
					{
					diff = BLB[c][i][p][n] - BLA[c][i][p][n];
					BL[c][i][p][n] += beta*diff;
					BLerr[c][i] += sq(diff);
					}

			tBLerr += BLerr[c][i];
			BLerr[c][i] /= 6.;
			BLerr[c][i] = sqrt(BLerr[c][i]);
			avgerr += BLerr[c][i];
			}

	toterr += tBLerr;
	rigid_error += tBLerr;
	tBLerr /= NumConform*NumBL*6.;
	totVar += NumConform*NumBL*6; 
	totCons += NumConform*NumBL;

	// Bond Angle Constraint
	
	for(c=0;c<NumConform;++c)
		for(i=0;i<NumBA;++i)
			{
			BAerr[c][i] = 0.; 

			for(p=0;p<3;++p)
				for(n=0;n<3;++n)
					{
					diff = BAB[c][i][p][n] - BAA[c][i][p][n];
					BA[c][i][p][n] += beta*diff;
					BAerr[c][i] += sq(diff);
					}

			tBAerr += BAerr[c][i];
			BAerr[c][i] /= 9.;
			BAerr[c][i] = sqrt(BAerr[c][i]); 
			avgerr += BAerr[c][i];
			}

	toterr += tBAerr;
	rigid_error += tBAerr;
	tBAerr /= NumConform*NumBA*9.;
	totVar += NumConform*NumBA*9; 
	totCons += NumConform*NumBA;

	// Dihedral Constraint
	
	for(c=0;c<NumConform;++c)
		for(i=0;i<NumDH;++i)
			{
			DHerr[c][i] = 0.; 

			for(p=0;p<4;++p)
				for(n=0;n<3;++n)
					{
					diff = DHB[c][i][p][n] - DHA[c][i][p][n];
					DH[c][i][p][n] += beta*diff;
					DHerr[c][i] += sq(diff);
					}

			tDHerr += DHerr[c][i];
			DHerr[c][i] /= 12.;
			DHerr[c][i] = sqrt(DHerr[c][i]); 
			avgerr += DHerr[c][i];
			}

	toterr += tDHerr;
	rigid_error += tDHerr;
	tDHerr /= NumConform*NumDH*12.;
	totVar += NumConform*NumDH*12; 
	totCons += NumConform*NumDH;

	// Volume Exclusion
        int NumVXCons = NumConform * (TotAtoms*(TotAtoms-1)) / 2;

	for(c=0;c<NumConform;++c)
		for(i=0;i<TotAtoms;++i)
			for(j=i+1;j<TotAtoms;++j)
				{
				VXerr[c][i][j] = 0.;
				
				for(p=0;p<16;++p)
					for (k=0;k<3;++k)
						{
						diff = VXB[c][i][j][p][k] - VXA[c][i][j][p][k];
						VX[c][i][j][p][k] += beta*diff;
						VXerr[c][i][j] += sq(diff);
			
						diff = VXB[c][j][i][p][k] - VXA[c][j][i][p][k];
						VX[c][j][i][p][k] += beta*diff;
						VXerr[c][i][j] += sq(diff);
						}

				tVXerr += VXerr[c][i][j];

				VXerr[c][i][j] /= 96.; 		// 16*(2 atoms)*(3 dimensions) 
				VXerr[c][i][j] = sqrt(VXerr[c][i][j]);
				avgerr += VXerr[c][i][j];
				}

        toterr += tVXerr;
        tVXerr /= (NumVXCons*96.);

        totCons += NumVXCons;
        totVar += NumVXCons*96.;

	if (Disulfide_Bonds)
		{
		for(c=0;c<NumConform;++c)
			for (i=0;i<NumCys;++i)
				for (j=0;j<NumCys;++j)
					{
					if (i==j)
						continue;

					SSerr[c][i][j] = 0.;

					for(p=0;p<2;++p)
						for(n=0;n<3;++n)
							{
							diff = SSB[c][i][j][p][n] - SSA[c][i][j][p][n];
							SS[c][i][j][p][n] += beta*diff;
							SSerr[c][i][j] += sq(diff);
							}

					tSSerr += SSerr[c][i][j];
					SSerr[c][i][j] /= 6.;
					SSerr[c][i][j] = sqrt(SSerr[c][i][j]);
					avgerr += SSerr[c][i][j];
					}

		toterr += tSSerr;
		rigid_error += tSSerr;
		tSSerr /= (NumConform*NumCys*(NumCys-1)*6.);
		totVar += (NumConform*NumCys*(NumCys-1)*6); 
		totCons += (NumConform*NumCys*(NumCys-1));
		}

        int NumCTVar = 0, sizeCT;

	for(c=0;c<NumConform;++c)
		for (i=0;i<ProLen-1;++i)
			{
			CTerr[c][i] = 0.;

			sizeCT = (RT[i+1] != 11) ? 6 : 5;
			NumCTVar += sizeCT;

			for (j=0;j<sizeCT;++j)
				for (k=0;k<3;++k)
					{
					diff = CTB[c][i][j][k] - CTA[c][i][j][k];
					CT[c][i][j][k] += beta*diff;
					CTerr[c][i] += sq(diff);
					}

			tCTerr += CTerr[c][i];
			CTerr[c][i] /= sizeCT*3.;
			CTerr[c][i] = sqrt(CTerr[c][i]);
			avgerr += CTerr[c][i];
			}

        toterr += tCTerr;
        rigid_error += tCTerr;
        tCTerr /= (NumCTVar*3.);

        totVar += (NumCTVar*3);
        totCons += NumConform*(ProLen-1);

        int NumSCVar = 0;

	for(c=0;c<NumConform;++c)
		for (i=0;i<ProLen;++i)
			{
			totCons += NumSegsRP[i];
			for(j=0;j<NumSegsRP[i];++j)
				{
				SCerr[c][i][j] = 0.;
				for(m=0;m<SegSizeRP[i][j];++m)
					for(n=0;n<3;++n)
						{
						diff = SCB[c][i][j][m][n] - SCA[c][i][j][m][n];
						SC[c][i][j][m][n] += beta*diff;
						SCerr[c][i][j] += sq(diff);
						}

				tSCerr += SCerr[c][i][j];
				SCerr[c][i][j] /= (SegSizeRP[i][j]*3.);
				SCerr[c][i][j] = sqrt(SCerr[c][i][j]);
				NumSCVar += SegSizeRP[i][j];
				avgerr += SCerr[c][i][j];
				}
			}

        toterr += tSCerr;
        rigid_error += tSCerr;
        tSCerr /= (NumSCVar*3.);

        totVar += (NumSCVar*3);
/*
        ////////
        avgerr /= totCons;
        ////////


	double avgerrRD = 0.;

	// Reciprocal Density Constraint
	const int totalMI = MImax.X * MImax.Y * MImax.Z;
	for (i=0;i<totalMI;++i)
		{
		tRDerr += RDerr[i];
		RDerr[i] /= (NumConform * TotAtoms * 8.); // 4 space group atoms, 2 complex number
		RDerr[i] = sqrt(RDerr[i]);
		avgerrRD += RDerr[i];
		}

        toterr += tRDerr;
	tRDerr /= totalMI*(NumConform * TotAtoms * 8.); // for Testing
	totVar += totalMI*(NumConform * TotAtoms * 8.); // for Testing

	avgerrRD /= totalMI;

	toterr /= totVar;
*/

	// Reciprocal Density Constraint
	for (i=0;i<TotalMI;++i)
		{
		RDerr[i] *= sq(metric_k);
		tRDerr += RDerr[i];
		RDerr[i] /= (NumConform * TotAtoms * 8.); // 4 space group atoms, 2 due to the complex number
		RDerr[i] = sqrt(RDerr[i]);
		avgerr += RDerr[i];
		}

        toterr += tRDerr;
	tRDerr /= TotalMI*(NumConform * TotAtoms * 8.); 

	totCons += TotalMI;
	totVar += TotalMI*(NumConform * TotAtoms * 8.);
        ////////
	
        ////////
        toterr /= totVar;
        avgerr /= totCons;
        ////////

	rigid_error /= NumSCVar*3. + NumCTVar*3. + NumConform*NumDH*12. + NumConform*NumBA*9. + NumConform*NumBL*6. + NumConform*NumCys*(NumCys-1)*6.;  

	for (c=0;c<NumConform;++c)
		for(i=0; i<NumBL; ++i)
			etaBL[c][i] += epsilon*((BLerr[c][i]/avgerr)-etaBL[c][i]);

	for (c=0;c<NumConform;++c)
		for(i=0; i<NumBA; ++i)
			etaBA[c][i] += epsilon*((BAerr[c][i]/avgerr)-etaBA[c][i]);

	for (c=0;c<NumConform;++c)
		for(i=0; i<NumDH; ++i)
			etaDH[c][i] += epsilon*((DHerr[c][i]/avgerr)-etaDH[c][i]);

	for (c=0;c<NumConform;++c)
		for(i=0; i<TotAtoms; ++i)
			for(j=i+1; j<TotAtoms; ++j)
				etaVX[c][i][j] += epsilon*((VXerr[c][i][j]/avgerr)-etaVX[c][i][j]);

	if (Disulfide_Bonds)
		for (c=0;c<NumConform;++c)
			for (i=0;i<NumCys;++i)
				for (j=0;j<NumCys;++j)
					etaSS[c][i][j] += epsilon*((SSerr[c][i][j]/avgerr) - etaSS[c][i][j]);

	for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen-1;++i)
			etaCT[c][i] += epsilon*((CTerr[c][i]/avgerr)-etaCT[c][i]);

	for (c=0;c<NumConform;++c)
		for (i=0;i<ProLen;++i)
			for(j=0;j<NumSegsRP[i];++j)
				etaSC[c][i][j] += epsilon*((SCerr[c][i][j]/avgerr)-etaSC[c][i][j]);

	for (i=0;i<TotalMI;++i)
		etaRD[i] += epsilon*((RDerr[i]/avgerr)-etaRD[i]);

	//for (i=0;i<totalMI;++i)
	//	etaRD[i] += epsilon*((RDerr[i]/avgerrRD)-etaRD[i]);

	// Reciprocal Density Constraint

/*	//
	const int totalMI = MImax.X * MImax.Y * MImax.Z;

	tRDerr = 0.;
	avgerr = 0.;
	
	for (i=0;i<totalMI;++i)
		{
		// Including the metric parameter in RD
		//RDerr[i] *= sq(metric_k);

		tRDerr += RDerr[i];
		//RDerr[i] /= (NumConform * TotAtoms * 8.); // 4 space group atoms, 2 complex number
		RDerr[i] /= (NumConform * TotAtoms * 2.); // for Testing 
		//RDerr[i] = sqrt(RDerr[i]);
		avgerr += RDerr[i];
		}

	tRDerr /= totalMI*(NumConform * TotAtoms * 2.); // for Testing
        avgerr /= totalMI;
        ////////


	//for (i=0;i<totalMI;++i)
	//	etaRD[i] += epsilon*((RDerr[i]/avgerr)-etaRD[i]);
*/
        tBLerr = sqrt(tBLerr);
        tBAerr = sqrt(tBAerr);
        tDHerr = sqrt(tDHerr);
        tSSerr = sqrt(tSSerr);
        tSCerr = sqrt(tSCerr);
        tCTerr = sqrt(tCTerr);
        tVXerr = sqrt(tVXerr);

        tRDerr = sqrt(tRDerr);
        toterr = sqrt(toterr);

        rigid_error = sqrt(rigid_error);
        }


void printsol(char *solfile)
        {
        FILE *fp;
        int i,j,k,c;

        fp=fopen(solfile,"a");

        for(c=0;c<NumConform;++c)
		for(i=0;i<5;++i)
			for(j=0;j<ProLen;++j)
				{
				for(k=0;k<3;++k)
					fprintf(fp,"%lf ",atom[c][j][i][k]);
				fprintf(fp,"\n");
				}

//        for(j=0;j<3;++j)
//                for(i=0;i<NumSol;++i)
//                        {
//                        for(k=0;k<3;++k)
//                                fprintf(fp,"%lf ",solatom[i][j][k]);
//                        fprintf(fp,"\n");
//                        }

        fprintf(fp,"\n");

        fclose(fp);
        }

void create_refined_file(char *reffile)
        {
        FILE *fp;
        int i,j,k,c;

        fp=fopen(reffile,"w");

        for(c=0;c<NumConform;++c)
		{
		for(i=0;i<ProLen;++i)
			{
			for(j=0;j<lenRP[i];++j)
				{
				for(k=0;k<3;++k)
					fprintf(fp,"%lf ",atom[c][i][j][k]);
				fprintf(fp,"\n");
				}
			fprintf(fp,"\n");
			}

		for(i=0;i<NumSol;++i)
			{
			for(k=0;k<3;++k)
				fprintf(fp,"%lf ",solatom[c][i][k]);
			fprintf(fp,"\n");
			}

		fprintf(fp,"\n");
		}


        fclose(fp);
        }

void print_custom_aligned(const char *str, FILE* file)
	{
	int len = strlen(str);
	if (len <= 3) 
		fprintf(file,"  %-3s", str);  // 2 spaces, then left-aligned in 3 characters
	else if (len == 4)
		fprintf(file," %-4s", str);   // 1 space, then left-aligned in 4 characters
	else 
		fprintf(file,"%.5s", str);    // Truncate to 5 characters if longer
	}

void create_pdb_file(char *pdbreffile, int is_disordered)
	{
	FILE* pdb_file = fopen(pdbreffile, "w");
	if (!pdb_file) {
	fprintf(stderr, "Error opening file for writing\n");
	return;
	}

	char date[11];
	time_t current_time = time(NULL); // Get current time
	struct tm *tm_info = localtime(&current_time); // Convert to struct tm
	strftime(date, sizeof(date), "%d-%b-%y", tm_info);

	fprintf(pdb_file, "HEADER    ----                                    %s   XXXX              \n", date);
	fprintf(pdb_file, "TITLE     ---                                                                   \n");
	fprintf(pdb_file, "COMPND    ---                                                                   \n");

	for (int c = 0; c < NumConform; c++) 
		for (int i = 0; i < NumCys/2; i++) 
			fprintf(pdb_file, "LINKR        SG %cCYS %c  %2d                 SG %cCYS %c  %2d     1555   1555disulf\n", 'A'+c, 'A'+c, CysIndex[i] + 1, 'A'+c, 'A'+c, CysIndex[SSBonds[i]] + 1);

	// CRYST1 record 
	fprintf(pdb_file, "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s%4s\n",
	    CrystalSize.X, CrystalSize.Y, CrystalSize.Z, 90.00, 90.00, 90.00, "P 21 21 21", "");

	// SCALE records 
	
	double S[3][3], U[3];

	for (int i = 0; i < 3; i++) 
		{
		for (int j = 0; j < 3; j++) 
			S[i][j] = 0.0;
		U[i] = 0.0;
		}

	S[0][0] = 1./CrystalSize.X;
	S[1][1] = 1./CrystalSize.Y;
	S[2][2] = 1./CrystalSize.Z;

	for (int i = 0; i < 3; i++) 
		fprintf(pdb_file, "SCALE%d    %10.6f%10.6f%10.6f     %8.5f\n", i+1, S[i][0], S[i][1], S[i][2], U[i]);

	int atom_number = 0;
	char atom_name[8];
	char temp_str[4];
	char res_name[8];

	for (int i = 0; i < ProLen; i++) 
		for (int j = 0; j < lenRP[i]; j++) 
			{
			if (i == 0 && j >= lenAAH[RT[i]] - 1)
				{
				snprintf(temp_str, sizeof(temp_str), "%d", 4 - lenRP[i] + j);
				strcpy(atom_name, "H");
				strcat(atom_name, temp_str);
				}
			else if (i == ProLen - 1 && j == lenAAH[RT[i]])
				snprintf(atom_name, sizeof(atom_name), "%s", "OXT");
			else
				snprintf(atom_name, sizeof(atom_name), "%s", ResAtomName[i][j]);

			for (int c = 0; c < NumConform; c++) 
				{
				fprintf(pdb_file, "ATOM  %5d", ++atom_number);
				print_custom_aligned(atom_name, pdb_file);
				fprintf(pdb_file, "%c%3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f      %6c\n",
					is_disordered ? 'A'+c : ' ',
					AA3_type[RT[i]],
					'A',
					i + 1,
					atom[c][i][j][0], atom[c][i][j][1], atom[c][i][j][2],
					Occ_Prob[c][R2A[i][j]], // Occupancy
					B_factors[c][R2A[i][j]], // Temperature factor
					atom_name[0] // Element symbol (left empty for simplicity)
					);
				}
			}

	fprintf(pdb_file , "TER\n");
	
	for (int i=0; i < NumSol; ++i)
		for (int c = 0; c < NumConform; c++) 
			{
			fprintf(pdb_file, "%-6s%5d  %-3s%c%3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f      %6c\n",
				"HETATM",     
				++atom_number,     
				"O",       
				is_disordered ? 'A'+c : ' ',
				"HOH", 
				'S',  
				i+1, 
				solatom[c][i][0], solatom[c][i][1], solatom[c][i][2],
				Occ_Prob[c][TotAtomsRP+i], // Occupancy
				B_factors[c][TotAtomsRP+i], // Temperature factor
				'O' // Element symbol (left empty for simplicity)
				);
			}

	fprintf(pdb_file, "END\n");
        fclose(pdb_file);
	}
	
/*
double get_Rfactor(double (***protein_atoms)[3], double (**solvent_atoms)[3], double *rms_error)
	{
	float temp_array[GridSize.X*GridSize.Y*GridSize.Z];
	double total_density[GridSize.X*GridSize.Y*GridSize.Z];

	int SizeDE;
	double x,y,z;

	for (int p=0;p<GridSize.X*GridSize.Y*GridSize.Z;++p)
		total_density[p] = 0.;

	for (int c=0;c<NumConform;++c)
		for(int m=0;m<TotAtoms;++m)
			{
			x = (m < TotAtomsRP) ? protein_atoms[c][A2R[m][0]][A2R[m][1]][0] : solvent_atoms[c][m - TotAtomsRP][0];
			y = (m < TotAtomsRP) ? protein_atoms[c][A2R[m][0]][A2R[m][1]][1] : solvent_atoms[c][m - TotAtomsRP][1];
			z = (m < TotAtomsRP) ? protein_atoms[c][A2R[m][0]][A2R[m][1]][2] : solvent_atoms[c][m - TotAtomsRP][2];

			get_total_density_1atom_accurate(x, y, z, ATRP[m], B_factors[c][m], temp_array);

			for (int p=0;p<GridSize.X*GridSize.Y*GridSize.Z;++p)
				total_density[p] += Occ_Prob[c][m] * temp_array[p];
			}

	fftw_plan forward_plan = fftw_plan_dft_r2c_3d(GridSize.X, GridSize.Y, GridSize.Z, total_density, out_ft, FFTW_ESTIMATE);
	fftw_execute(forward_plan);

	int index;
	const double volume = GridLength.X*GridLength.Y*GridLength.Z;

	//double rms_error = 0.;
	double rfactor_num = 0.;
	double rfactor_den = 0.;
	double Fobs, Fcalc;
	
	int i;
	for (i=0;i<Num_Miller_Indices;++i)
		{
		int h = Miller_Indices[i][0];
		int k = Miller_Indices[i][1];
		int l = Miller_Indices[i][2];

		index = miller_to_index(h, k, l);
		if (index == -1)
			continue;

		*rms_error += sq(volume*out_ft[index][0] - Scattering_data[i][0]);
		*rms_error += sq(volume*out_ft[index][1] + Scattering_data[i][1]); // plus sign due to the convention used by the scattering data I have

		Fcalc = volume * sqrt( sq(out_ft[index][0]) + sq(out_ft[index][1]) ); 
		Fobs =  sqrt( sq(Scattering_data[i][0]) + sq(Scattering_data[i][1]) ); 
		rfactor_num += fabs(Fcalc - Fobs);
		rfactor_den += Fobs;
		
		//printf("%d %d %d %lf %lf %lf %lf\n",h,k,l,volume*out_ft[index][0],Scattering_data[i][0],-volume*out_ft[index][1],Scattering_data[i][1]);
		}

	*rms_error = sqrt(*rms_error/(2.*Num_Miller_Indices));
	//printf("%lf\n",sqrt(rms_error/(2.*Num_Miller_Indices)));
	
	return rfactor_num/rfactor_den;
	//return sqrt(rms_error/(2.*Num_Miller_Indices));
	}
*/

double get_Rfactor_kspace(double *rms_error, float (***RDo)[4][2])
	{
	// RDB has exact reciprocal density corresponding to the atom and solatom
	
	double Fmodel[Num_Miller_Indices][2];

	for (int i = 0; i < Num_Miller_Indices; ++i)
		{
		Fmodel[i][0] = 0.;
		Fmodel[i][1] = 0.;
		}

	for (int c = 0; c < NumConform; ++c)
		for(int m = 0; m < TotAtoms; ++m)
			for (int i = 0; i < Num_Miller_Indices; ++i)
				{
				int h = Miller_Indices[i][0];
				int k = Miller_Indices[i][1];
				int l = Miller_Indices[i][2];

				int index =  miller_to_reciprocal_index(h, k, l);

				for (int p = 0; p < 4; ++p)
				//for (int p = 0; p < 1; ++p)
					{
					Fmodel[i][0] += Occ_Prob[c][m] * RDo[c][m][index][p][0];
					Fmodel[i][1] += Occ_Prob[c][m] * RDo[c][m][index][p][1];
					}
				}

	*rms_error = 0.;
	double rfactor_num = 0.;
	double rfactor_den = 0.;
	double Fobs, Fcalc;
	
	int count_miller = 0;

	for (int i = 0; i < Num_Miller_Indices; ++i)
		{
		int h = Miller_Indices[i][0];
		int k = Miller_Indices[i][1];
		int l = Miller_Indices[i][2];

		//if (sqrt(sq(h/CrystalSize.X) + sq(k/CrystalSize.Y) + sq(l/CrystalSize.Z)) < 0.4) // Means correlation within 2.5 Angstroms are more important	
		//	continue;

		count_miller++;

		*rms_error += sq(Fmodel[i][0] - Scattering_data[i][0]);
		*rms_error += sq(Fmodel[i][1] - Scattering_data[i][1]); 

		Fcalc = sqrt( sq(Fmodel[i][0]) + sq(Fmodel[i][1]) ); 
		Fobs =  sqrt( sq(Scattering_data[i][0]) + sq(Scattering_data[i][1]) ); 
		rfactor_num += fabs(Fcalc - Fobs);
		rfactor_den += Fobs;
		}

	*rms_error = sqrt(*rms_error/(2.*count_miller));
	
	return rfactor_num/rfactor_den;
/*
	double intensity_rmsd = 0.;
	double phase_rmsd = 0.;

	intensity_rmsd += sq(Fcalc - Fobs); 

	double phase_calc = atan2(Fmodel[i][1], Fmodel[i][0]);
	double phase_obs = atan2(Scattering_data[i][1], Scattering_data[i][0]);
	double delta_phi = phase_obs - phase_calc;
	delta_phi -= 2 * M_PI * floor((delta_phi + M_PI) / (2 * M_PI));

	intensity_rmsd = sqrt(intensity_rmsd/count_miller);
	phase_rmsd = sqrt(phase_rmsd/count_miller);
	printf("\n%d %lf %lf %lf %lf %lf\n",count_miller, intensity_rmsd, phase_rmsd, *rms_error, max1, max2);
*/
	}

int solve(int maxiter,int iterstride,double stoperr)
        {
        FILE *fperr;
	char filename[256];
	double threshold = 0.03;
	snprintf(filename, sizeof(filename), "R%s", pdbreffile);

	for(iter=0;iter<=maxiter;++iter)
		{
		RRR();

		if((iter%iterstride==0) || (toterr < stoperr))
			{
			double rms_error;
			double rfactor = get_Rfactor_kspace(&rms_error, RDB);
			fperr=fopen(errfile,"a");
			fprintf(fperr,"%.2e \t %.2e \t %.2e %.2e %.2e %.2e \t %.2e %.2e \t %.2e \t  %lf    %lf \t %.3e\n",toterr,tVXerr,tBLerr,tBAerr,tDHerr,tSSerr,tCTerr,tSCerr,tRDerr,rfactor,rms_error,rigid_error);
			fclose(fperr);

			printsol(solfile);

			if(rfactor < threshold)
				{
				create_pdb_file(filename, 1);
				threshold -= 0.001;
				printf("%d\n",iter);
				}

			if(toterr<stoperr)
				{
				create_refined_file(reffile);
				create_pdb_file(pdbreffile, 1);
				return iter;
				}
			}

		//if(iter%500==0)
		//	changeVar(VX, SC, CT, SS, BL, BA, DH);
		}

	create_refined_file(reffile);
	create_pdb_file(pdbreffile, 1);
	return 0;
	}

void makevars()
        {
	int c,i,j,k,m,n,sizeCT;

	//Variables corresponding to the atomic coordinates
	
	// Bond Length Constraints
	
        BL = malloc(NumConform*sizeof(double*));
        BLA = malloc(NumConform*sizeof(double*));
        BLR = malloc(NumConform*sizeof(double*));
        BLB = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		BL[c] = malloc(NumBL*sizeof(double*[2][3]));
		BLA[c] = malloc(NumBL*sizeof(double*[2][3]));
		BLR[c] = malloc(NumBL*sizeof(double*[2][3]));
		BLB[c] = malloc(NumBL*sizeof(double*[2][3]));
		}

        etaBL = malloc(NumConform*sizeof(double*));
        BLerr = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		etaBL[c] = malloc(NumBL*sizeof(double));
		BLerr[c] = malloc(NumBL*sizeof(double));
		}

	// Bond Angle Constraints
	
        BA = malloc(NumConform*sizeof(double*));
        BAA = malloc(NumConform*sizeof(double*));
        BAR = malloc(NumConform*sizeof(double*));
        BAB = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		BA[c] = malloc(NumBA*sizeof(double*[3][3]));
		BAA[c] = malloc(NumBA*sizeof(double*[3][3]));
		BAR[c] = malloc(NumBA*sizeof(double*[3][3]));
		BAB[c] = malloc(NumBA*sizeof(double*[3][3]));
		}

        etaBA = malloc(NumConform*sizeof(double*));
        BAerr = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		etaBA[c] = malloc(NumBA*sizeof(double));
		BAerr[c] = malloc(NumBA*sizeof(double));
		}

	// Dihedral Constraints
	
        DH = malloc(NumConform*sizeof(double*));
        DHA = malloc(NumConform*sizeof(double*));
        DHR = malloc(NumConform*sizeof(double*));
        DHB = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		DH[c] = malloc(NumDH*sizeof(double*[4][3]));
		DHA[c] = malloc(NumDH*sizeof(double*[4][3]));
		DHR[c] = malloc(NumDH*sizeof(double*[4][3]));
		DHB[c] = malloc(NumDH*sizeof(double*[4][3]));
		}

        etaDH = malloc(NumConform*sizeof(double*));
        DHerr = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		etaDH[c] = malloc(NumDH*sizeof(double));
		DHerr[c] = malloc(NumDH*sizeof(double));
		}

	// Disulfide bonds

        SS = malloc(NumConform*sizeof(double**));
        SSA = malloc(NumConform*sizeof(double**));
        SSR = malloc(NumConform*sizeof(double**));
        SSB = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		SS[c] = malloc(NumCys*sizeof(double*));
		SSA[c] = malloc(NumCys*sizeof(double*));
		SSR[c] = malloc(NumCys*sizeof(double*));
		SSB[c] = malloc(NumCys*sizeof(double*));

		for(i=0;i<NumCys;i++)
			{
			SS[c][i] = malloc(NumCys*sizeof(double*[4][3]));
			SSA[c][i] = malloc(NumCys*sizeof(double*[4][3]));
			SSR[c][i] = malloc(NumCys*sizeof(double*[4][3]));
			SSB[c][i] = malloc(NumCys*sizeof(double*[4][3]));
			}
		}

        etaSS = malloc(NumConform*sizeof(double**));
        SSerr = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		etaSS[c] = malloc(NumCys*sizeof(double*));
		SSerr[c] = malloc(NumCys*sizeof(double*));

		for(i=0;i<NumCys;i++)
			{
			etaSS[c][i] = malloc(NumCys*sizeof(double));
			SSerr[c][i] = malloc(NumCys*sizeof(double));
			}
		}

        WeightsSS = malloc(NumCys*sizeof(double*));
        for(i=0;i<NumCys;++i)
                WeightsSS[i] = malloc(NumCys*sizeof(double));

        SSBonds = malloc(NumCys*sizeof(int));

	// Cis-Trans Planarity constraint

        CT = malloc(NumConform*sizeof(double**));
        CTA = malloc(NumConform*sizeof(double**));
        CTR = malloc(NumConform*sizeof(double**));
        CTB = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		CT[c] = malloc((ProLen-1)*sizeof(double*));
		CTA[c] = malloc((ProLen-1)*sizeof(double*));
		CTR[c] = malloc((ProLen-1)*sizeof(double*));
		CTB[c] = malloc((ProLen-1)*sizeof(double*));

		for(i=0;i<ProLen-1;i++)
			{
			sizeCT = (RT[i+1] != 11) ? 6 : 5;
			CT[c][i] = malloc(sizeCT*sizeof(double*[3]));
			CTA[c][i] = malloc(sizeCT*sizeof(double*[3]));
			CTR[c][i] = malloc(sizeCT*sizeof(double*[3]));
			CTB[c][i] = malloc(sizeCT*sizeof(double*[3]));
			}
		}

        etaCT = malloc(NumConform*sizeof(double*));
        CTerr = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		etaCT[c] = malloc((ProLen-1)*sizeof(double));
		CTerr[c] = malloc((ProLen-1)*sizeof(double));
		}

        //WeightsCT = malloc((ProLen-1)*sizeof(double));
	
	// Side chain rigid units constraint

        SC = malloc(NumConform*sizeof(double***));
        SCA = malloc(NumConform*sizeof(double***));
        SCR = malloc(NumConform*sizeof(double***));
        SCB = malloc(NumConform*sizeof(double***));

        for (c=0;c<NumConform;++c)
		{
		SC[c] = malloc(ProLen*sizeof(double**));
		SCA[c] = malloc(ProLen*sizeof(double**));
		SCR[c] = malloc(ProLen*sizeof(double**));
		SCB[c] = malloc(ProLen*sizeof(double**));

		for(i=0;i<ProLen;i++)
			{
			SC[c][i] = malloc(NumSegsRP[i]*sizeof(double*));
			SCA[c][i] = malloc(NumSegsRP[i]*sizeof(double*));
			SCR[c][i] = malloc(NumSegsRP[i]*sizeof(double*));
			SCB[c][i] = malloc(NumSegsRP[i]*sizeof(double*));

			for(j=0;j<NumSegsRP[i];j++)
				{
				SC[c][i][j] = malloc(SegSizeRP[i][j]*sizeof(double*[3]));
				SCA[c][i][j] = malloc(SegSizeRP[i][j]*sizeof(double*[3]));
				SCR[c][i][j] = malloc(SegSizeRP[i][j]*sizeof(double*[3]));
				SCB[c][i][j] = malloc(SegSizeRP[i][j]*sizeof(double*[3]));
				}
			}
		}

        etaSC = malloc(NumConform*sizeof(double**));
        SCerr = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		etaSC[c] = malloc(ProLen*sizeof(double*));
		SCerr[c] = malloc(ProLen*sizeof(double*));
		
		for(i=0;i<ProLen;i++)
			{
			etaSC[c][i] = malloc(NumSegsRP[i]*sizeof(double));
			SCerr[c][i] = malloc(NumSegsRP[i]*sizeof(double));
			}
		}

	// Volume exclusion between the atomic pairs of protein chain

        VX = malloc(NumConform*sizeof(double**));
        VXA = malloc(NumConform*sizeof(double**));
        VXR = malloc(NumConform*sizeof(double**));
        VXB = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		VX[c] = malloc(TotAtoms*sizeof(double*));
		VXA[c] = malloc(TotAtoms*sizeof(double*));
		VXR[c] = malloc(TotAtoms*sizeof(double*));
		VXB[c] = malloc(TotAtoms*sizeof(double*));

		for(i=0; i<TotAtoms; ++i)
			{
			VX[c][i] = malloc(TotAtoms*sizeof(double*[16][3]));
			VXA[c][i] = malloc(TotAtoms*sizeof(double*[16][3]));
			VXR[c][i] = malloc(TotAtoms*sizeof(double*[16][3]));
			VXB[c][i] = malloc(TotAtoms*sizeof(double*[16][3]));
			}
		}

        etaVX = malloc(NumConform*sizeof(double**));
        VXerr = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		etaVX[c] = malloc(TotAtoms*sizeof(double*));
		VXerr[c] = malloc(TotAtoms*sizeof(double*));

		for (i=0;i<TotAtoms;++i)
			{
			etaVX[c][i] = malloc(TotAtoms*sizeof(double));
			VXerr[c][i] = malloc(TotAtoms*sizeof(double));
			}
		}

	// Constraint that requires sorting based on the projection distance and then a fraction is chosen invoking a need for storage
	// Nearest projection might need to be stored when dealing with short projections.
 
        SSStore = malloc(NumCys*sizeof(double*));
        for (i=0;i<NumCys;++i)
                SSStore[i] =  malloc(NumCys*sizeof(double*[4][3]));

	// Variables corresponding to the density

	// the density constraint is applied at every single grid point

	const int totalMI = MImax.X * MImax.Y * MImax.Z;

        RD = malloc(NumConform*sizeof(float**));
        RDA = malloc(NumConform*sizeof(float**));
        RDB = malloc(NumConform*sizeof(float**));

        for (c=0;c<NumConform;++c)
		{
		RD[c] = malloc(TotAtoms*sizeof(float*));
		RDA[c] = malloc(TotAtoms*sizeof(float*));
		RDB[c] = malloc(TotAtoms*sizeof(float*));

		for (m=0;m<TotAtoms;++m)
			{
			RD[c][m] = malloc(totalMI*sizeof(float*[4][2]));
			RDA[c][m] = malloc(totalMI*sizeof(float*[4][2]));
			RDB[c][m] = malloc(totalMI*sizeof(float*[4][2]));
			}
		}

        etaRD = malloc(totalMI*sizeof(double));
        RDerr = malloc(totalMI*sizeof(double));
	}


int getRigidMotifs()
        {
        int i,j,k,r1,z,m,n,sizeCT;
        FILE *fp;
        char buf[1024];
        unsigned char a1;

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        char filename[1024];
        snprintf(filename, sizeof(filename), "%s.ctmtf3", ProID);
        fp = fopen(filename,"r");
        if(!fp)
                {
                printf("CT motif file not found\n");
                return 0;
                }

        while(fgets(buf, sizeof buf, fp))
                {
                if (strlen(buf)<10 && buf[0] != '\n')
                        {
                        sscanf(buf, "%c%*[ ]%d",&a1,&z);
                        r1 = AA[a1];
                        CTMotifNum[r1] = z;

                        sizeCT = (r1 != 11) ? 6 : 5;
                        CTMotifs[r1] = malloc(CTMotifNum[r1]*sizeof(double*));
                        for (z=0;z<CTMotifNum[r1];++z)
                                CTMotifs[r1][z] = malloc(sizeCT*sizeof(double*[3]));

                        for (z=0;z<CTMotifNum[r1];++z)
                                for(m=0;m<sizeCT;++m)
                                        for(n=0;n<3;++n)
                                                fscanf(fp,"%lf%*[ \t ]%*[\n]",&CTMotifs[r1][z][m][n]);
                        }
                }

        fclose(fp);

        fp=fopen("terminal.mtf","r");
        if(!fp)
                {
                printf("Terminal Motifs file not found\n");
                return 0;
                }

        for(j=0;j<5;++j)
                for(k=0;k<3;++k)
                        fscanf(fp,"%lf%*[ \t ]%*[\n]",&NTMotif[j][k]);

        for(j=0;j<4;++j)
                for(k=0;k<3;++k)
                        fscanf(fp,"%lf%*[ \t ]%*[\n]",&OXTMotif[j][k]);

        //for(j=0;j<3;++j)
        //        for(k=0;k<3;++k)
        //                fscanf(fp,"%lf%*[ \t ]%*[\n]",&SolMotif[j][k]);

        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

        return 1;
        }


int getMotifsSC()
        {
        int i,j,m,n,z,r1;
        FILE *fp;
        char buf[1024];
        unsigned char a1;

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        char filename[1024];
        snprintf(filename, sizeof(filename), "%s.scmtf", ProID);
        fp = fopen(filename,"r");
        if(!fp)
                {
                printf("SC motif_file not found\n");
                return 0;
                }

        for (i=0;i<21;++i)
                {
                SCMotifNum[i] = malloc((NumSegs[i]+1)*sizeof(int));
                SCMotifs[i] = malloc((NumSegs[i]+1)*sizeof(double**));
                }

        while(fgets(buf, sizeof buf, fp))
                {
                if (strlen(buf)<10 && buf[0] != '\n')
                        {
                        sscanf(buf, "%c%*[ ]%d%*[ ]%d",&a1,&j,&z);
                        r1 = AA[a1];
                        SCMotifNum[r1][j] = z;

                        // if the last two atoms are Hydrogens then invert them and create another motif

                        int invertH = 0;
                        if (ATR[r1][SegAtom[r1][j][SegSize[r1][j]-1]] == 4 && ATR[r1][SegAtom[r1][j][SegSize[r1][j]-2]] == 4)
                                {
                                invertH = 1;
                                SCMotifs[r1][j] = malloc((2*SCMotifNum[r1][j])*sizeof(double*));
                                }
                        else
                                SCMotifs[r1][j] = malloc(SCMotifNum[r1][j]*sizeof(double*));

                        if (invertH)
				{
                                for (z=0;z<2*SCMotifNum[r1][j];z++)
                                        SCMotifs[r1][j][z] = malloc(SegSize[r1][j]*sizeof(double*[3]));

                                for (z=0;z<2*SCMotifNum[r1][j];z+=2)
                                        {
                                        for(m=0;m<SegSize[r1][j];++m)
                                                for(n=0;n<3;++n)
                                                        fscanf(fp,"%lf%*[ \t ]%*[\n]",&SCMotifs[r1][j][z][m][n]);

                                        for(m=0;m<SegSize[r1][j]-2;++m)
                                                for(n=0;n<3;++n)
                                                        SCMotifs[r1][j][z+1][m][n] = SCMotifs[r1][j][z][m][n];

                                        for(n=0;n<3;++n)
                                                {
                                                SCMotifs[r1][j][z+1][m][n] = SCMotifs[r1][j][z][m+1][n];
                                                SCMotifs[r1][j][z+1][m+1][n] = SCMotifs[r1][j][z][m][n];
                                                }
                                        }

				SCMotifNum[r1][j] *= 2;
				}
                        else
                                for (z=0;z<SCMotifNum[r1][j];z++)
                                        {
                                        SCMotifs[r1][j][z] = malloc(SegSize[r1][j]*sizeof(double*[3]));

                                        for(m=0;m<SegSize[r1][j];++m)
                                                for(n=0;n<3;++n)
                                                        fscanf(fp,"%lf%*[ \t ]%*[\n]",&SCMotifs[r1][j][z][m][n]);
                                        }
                        }
                }

        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

        return 1;
        }


int get_protein(char *protein_file)
        {
        FILE *fp;
        char buf[1024];

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        fp=fopen(protein_file,"r");
        if(!fp)
                {
                printf("protein_file not found\n");
                return 0;
                }

        fscanf(fp,"%d%*[ ]%d%*[\n]",&ProLen,&NumSol);
        fscanf(fp,"%d%*[ ]%d%*[\n]",&Disulfide_Bonds,&Histidine_Type);

        fgets(buf, sizeof buf, fp);

	Sequence = malloc((ProLen + 1) * sizeof(char));	
	strncpy(Sequence, buf, ProLen);
	Sequence[ProLen] = '\0';
	
        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}

int allocate_protein_parms()
        {
        int i,j,k,m,n,c,p,q,CountCys;

        RT=malloc(ProLen*sizeof(int));

        NumCys = 0;

        for(i=0;i<ProLen;++i)
                {
                RT[i] = AA[(unsigned char)Sequence[i]];
                if (RT[i] == 8 )
                        NumCys++;
                }

        CysIndex = malloc(NumCys*sizeof(int));

        CountCys = 0;
        for(i=0;i<ProLen;++i)
                {
                if (RT[i] == 8)
                        {
                        CysIndex[CountCys] = i;
                        CountCys++;
                        }
                }

        lenRP = malloc(ProLen*sizeof(double));
        NumSegsRP = malloc(ProLen*sizeof(int));
        SegSizeRP = malloc(ProLen*sizeof(int*));

        for(i=0;i<ProLen;++i)
                {
                if (i == 0)
                        {
                        lenRP[i] = lenAAH[RT[i]]+2;
                        NumSegsRP[i] = NumSegs[RT[i]]+1;
                        }

                else if (i == ProLen-1)
                        {
                        lenRP[i] = lenAAH[RT[i]]+1;
                        NumSegsRP[i] = NumSegs[RT[i]]+1;
                        }

                else
                        {
                        lenRP[i] = lenAAH[RT[i]];
                        NumSegsRP[i] = NumSegs[RT[i]];
                        }
                }

	TotAtomsRP = 0;
        for(i=0;i<ProLen;++i)
		TotAtomsRP += lenRP[i];

	TotAtoms = TotAtomsRP + NumSol;		

        for(i=0;i<ProLen;++i)
                {
                SegSizeRP[i] = malloc((NumSegsRP[i])*sizeof(int));

                for(j=0;j<NumSegs[RT[i]];++j)
                        SegSizeRP[i][j] = SegSize[RT[i]][j];
                }

        SegSizeRP[0][NumSegs[RT[0]]] = 5;
        SegSizeRP[ProLen-1][NumSegs[RT[ProLen-1]]] = 4;

        SegAtomRP = malloc(ProLen*sizeof(int**));
        for(i=0;i<ProLen;++i)
                {
                SegAtomRP[i] = malloc((NumSegsRP[i])*sizeof(int*));

                for(j=0;j<NumSegsRP[i];++j)
                        SegAtomRP[i][j] = malloc((SegSizeRP[i][j])*sizeof(int));
                }

        for(i=0;i<ProLen;++i)
                for(j=0;j<NumSegs[RT[i]];++j)
                        for(k=0;k<SegSize[RT[i]][j];++k)
                                SegAtomRP[i][j][k] = SegAtom[RT[i]][j][k];

        memcpy(SegAtomRP[0][NumSegs[RT[0]]], (const int []) {0,1,lenRP[0]-3,lenRP[0]-2,lenRP[0]-1}, 5 * sizeof(int));
        memcpy(SegAtomRP[ProLen-1][NumSegs[RT[ProLen-1]]], (const int []) {1,2,3,lenRP[ProLen-1]-1}, 4 * sizeof(int));


        atom = malloc(NumConform*sizeof(double**));

        for (c=0;c<NumConform;++c)
		{
		atom[c] = malloc(ProLen*sizeof(double*));

		for (i=0;i<ProLen;++i)
			atom[c][i] = malloc(lenRP[i]*sizeof(double*[3]));
		}

        solatom = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		solatom[c] = malloc(NumSol*sizeof(double*[3]));

        return 1;
	}

int atom_type_int(char c)
	{
	switch (c) 
		{
		case 'C': return 0;
		case 'N': return 1;
		case 'O': return 2;
		case 'S': return 3;
		case 'H': return 4;
		default: return -1; // Return -1 if the character is not in the mapping
		}
	}

//
//void index_to_miller(int *h, int *k, int *l, int index)
//	{
//	// Backward mapping (FFT indices to Miller indices)
//	*h = (i > GridSize.X/2) ? i - GridSize.X : i;
//	*k = (j > GridSize.Y/2) ? j - GridSize.Y : j;
//	*l = (k > GridSize.Z/2) ? k - GridSize.Z : k;
//	}


int get_atoms_info()
	{
	int i;
        FILE *fp;
        char buf[1024];
        char file[50];

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        PQ = malloc(TotAtomsRP*sizeof(double));
        ATRP = malloc(TotAtoms*sizeof(int));

        PQS[1] = 0.417;
        PQS[2] = 0.417;
        PQS[0] = -2.0*PQS[1];

        parSol[0][0] = -0.834;
        parSol[1][0] = 0.417;
        parSol[2][0] = 0.417;

        parSol[0][1] = -0.1521;
        parSol[1][1] = -0.046;
        parSol[2][1] = -0.046;

	// Charmm Van der Wall Radii
        //parSol[0][2] = 1.7682;
        //parSol[1][2] = 0.2245;
        //parSol[2][2] = 0.2245;

	// MolProbity Van der Wall Radii
        parSol[0][2] = 1.4;
        parSol[1][2] = 1.05;
        parSol[2][2] = 1.05;

        // Parameters and Protein information (parRP contains the charge,epsilon_LJ,sigma/2_LJ)

        parRP = malloc(ProLen*sizeof(double*));

        for (i=0;i<ProLen;++i)
                parRP[i] = malloc(lenRP[i]*sizeof(double*[3]));

        A2R = malloc(TotAtomsRP*sizeof(int*[2]));

        R2A = malloc(ProLen*sizeof(int*));
        for(i=0; i<ProLen; ++i)
                R2A[i] = malloc(lenRP[i]*sizeof(int));

        ResAtomName = malloc(ProLen*sizeof(char*));
        for(i=0; i<ProLen; ++i)
                ResAtomName[i] = malloc(lenRP[i]*sizeof(char*[8]));

        snprintf(file, 50, "%s.parm2",ProID);

        fp = fopen(file,"r");
        if(!fp)
                {
                printf("Atom parameter file not found\n");
                return 0;
                }

	int totatoms_infile;
        fscanf(fp,"%d%*[\n]",&totatoms_infile);
	if (totatoms_infile != TotAtomsRP)
		{perror("Discrepancy found in number of atoms in the python generated file and this code"); return 0;}

	int items_read;
	int atom_num, res_num, res_atom;
	double charge, eps, radius;
	char atom_type[8];

        while(fgets(buf, sizeof buf, fp))
                {
                items_read = sscanf(buf, "%d %d %d %lf %lf %lf %4s",&atom_num,&res_num,&res_atom,&charge,&eps,&radius,atom_type);
		if (items_read != 7)
			{perror("error in scanning atoms"); return 0;}

		A2R[atom_num][0] = res_num;
		A2R[atom_num][1] = res_atom;
		R2A[res_num][res_atom] = atom_num;
		ATRP[atom_num] = atom_type_int(atom_type[0]);
		snprintf(ResAtomName[res_num][res_atom], sizeof(atom_type), "%s", atom_type);

                parRP[res_num][res_atom][0] = charge;
                parRP[res_num][res_atom][1] = eps;
                parRP[res_num][res_atom][2] = radius;

		//printf("%d %d %d %lf %lf %lf %s\n",R2A[res_num][res_atom],A2R[atom_num][0],A2R[atom_num][1],charge,eps,radius,atom_type);
                }

        fclose(fp);

        for (i=0;i<NumSol;++i)
		ATRP[TotAtomsRP+i] = 2;   // Oxygen Atoms only

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}

int get_non_bonded_info()
	{
	int i,j,k,m,n,p,q;
        FILE *fp;
        char buf[1024];
        char file[50];

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

	// Interaction info (volume exclusion for non-bonded atoms)

        CONH = malloc(ProLen*sizeof(int***));
        INTRP = malloc(ProLen*sizeof(double***));
        VXRR = malloc(ProLen*sizeof(double***));

        for(i=0; i<ProLen; ++i)
                {
                CONH[i] = malloc(ProLen*sizeof(int**));
                INTRP[i] = malloc(ProLen*sizeof(double**));
                VXRR[i] = malloc(ProLen*sizeof(double**));

                for(j=0; j<ProLen; ++j)
                        {
                        CONH[i][j] = malloc(lenRP[i]*sizeof(int*));
                        INTRP[i][j] = malloc(lenRP[i]*sizeof(double*));
                        VXRR[i][j] = malloc(lenRP[i]*sizeof(double*));

                        for(k=0; k<lenRP[i]; ++k)
                                {
                                CONH[i][j][k] = malloc(lenRP[j]*sizeof(int));
                                INTRP[i][j][k] = malloc(lenRP[j]*sizeof(double*[3]));
                                VXRR[i][j][k] = malloc(lenRP[j]*sizeof(double));

                                for(m=0; m<lenRP[j]; ++m)
                                        {
                                        CONH[i][j][k][m] = 0;
                                        INTRP[i][j][k][m][0] = 0.;
                                        INTRP[i][j][k][m][1] = 0.;
                                        INTRP[i][j][k][m][2] = 0.;
                                        }
                                }
                        }
                }

        snprintf(file, 50, "%s.nonb3",ProID);

        fp = fopen(file,"r");
        if(!fp)
                {
                printf("interaction file not found\n");
                return 0;
                }

	double charge, eps, sigma;
	int interaction_type;
        while(fgets(buf, sizeof buf, fp))
                {
                sscanf(buf, "%d%*[ ]%d%*[ ]%lf%*[ ]%lf%*[ ]%lf%*[ ]%d ",&p,&q,&charge,&eps,&sigma,&interaction_type);
                i = A2R[p][0];
                m = A2R[p][1];
                j = A2R[q][0];
                n = A2R[q][1];

                CONH[i][j][m][n] = interaction_type;
                INTRP[i][j][m][n][0] = charge;
                INTRP[i][j][m][n][1] = eps;
                INTRP[i][j][m][n][2] = sigma;
                }

        fclose(fp);

        // Volume exclusion parameters (minimum allowed distance if the atoms are not "bonded together") based on maximum LJ potential energy for each atom pair 

        //double Emax = 9.0;
	double tolerance = 0.4;

        for(i=0; i<ProLen; ++i)
                for(j=i; j<ProLen; ++j)
                        for(m=0; m<lenRP[i]; ++m)
                                for(n=0; n<lenRP[j]; ++n)
                                        if (CONH[i][j][m][n] == 0 || CONH[i][j][m][n] == 3)
                                                {
                                                sigma = (parRP[i][m][2] + parRP[j][n][2]);
                                                eps = sqrt(parRP[i][m][1]*parRP[j][n][1]);
						VXRR[i][j][m][n] = sigma - tolerance;

						// Hydrogen Bonds have higher tolerance
						if (CONH[i][j][m][n] == 0)  // Only considering non-local interactions (dihedrals not included)
							{
							if (ResAtomName[i][m][0] == 'O' || ResAtomName[j][n][0] == 'H') 
								VXRR[i][j][m][n] = sigma - 0.6;

							if (ResAtomName[i][m][0] == 'H' || ResAtomName[j][n][0] == 'O') 
								VXRR[i][j][m][n] = sigma - 0.6;
							}

						// Dihedrals

						if (CONH[i][j][m][n] == 3)  
							{
							if (ResAtomName[i][m][0] != 'H') 
								VXRR[i][j][m][n] -= 0.1;
	
							if (ResAtomName[j][n][0] != 'H') 
								VXRR[i][j][m][n] -= 0.1;
							}

							

                                                //VXRR[i][j][m][n] = 1/(1. + sqrt(1. + Emax/eps)); 
                                                //VXRR[i][j][m][n] = sigma*pow(VXRR[i][j][m][n],1./6.);
                                                }


        VXRS = malloc(ProLen*sizeof(double*));
        for(i=0; i<ProLen; ++i)
                VXRS[i] = malloc(lenRP[i]*sizeof(double*[3]));


	tolerance = 0.4;
        for (i=0;i<ProLen;++i)
                for(m=0;m<lenRP[i];++m)
                        for(n=0; n<3; ++n)
                                {
                                sigma = (parRP[i][m][2] + parSol[n][2]);
                                eps = sqrt(parRP[i][m][1]*parSol[n][1]);
				VXRS[i][m][n] = sigma - tolerance;

				if (ResAtomName[i][m][0] == 'H')   // Hydrogens are not included in solvents. If you include them then this needs to be updated 
					VXRS[i][m][n] = sigma - 0.5;
		
				//if (ResAtomName[i][m][0] == 'N' || ResAtomName[i][m][0] == 'O') 
				//	Emax = 22.;
				//else
				//	Emax = 2.;

				//VXRS[i][m][n] = 1/(1. + sqrt(1. + Emax/eps));
				//VXRS[i][m][n] = sigma*pow(VXRS[i][m][n],1./6.);
                                }

	// Manual Change
	VXRR[11][11][2][8] = 2.4;
	VXRS[63][6][0] = 2.4;
	VXRS[53][6][0] = 2.38;
	VXRS[24][8][0] = 2.37;
	VXRS[57][20][0] = 1.93;

	tolerance = 0.5;
        for(m=0; m<3; ++m)
                for(n=0; n<3; ++n)
                        {
                        sigma = (parSol[m][2] + parSol[n][2]);
                        eps = sqrt(parSol[m][1]*parSol[n][1]);
			VXSS[m][n] = sigma - tolerance;
			//VXSS[m][n] = 1/(1. + sqrt(1. + Emax/eps));
			//VXSS[m][n] = sigma*pow(VXSS[m][n],1./6.);
                        }

	VXSS[0][0] = 1.9;  // Manually overriding the minimum separation for solvents in the ground truth 

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}


int get_protein_geometry()
	{
	// Using the updated geometry file that takes the bond length and bond angle from the ground truth
	// instead of the CHARMM parameters
	
	int i;
        FILE *fp;
        char buf[1024];
        char file[50];

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        snprintf(file, 50, "%s.geom3",ProID);

        fp=fopen(file,"r");
        if(!fp)
                {
                printf("geometry file not found\n");
                return 0;
                }

        fscanf(fp,"%d%*[\n]",&NumBL);

	BLAtoms = malloc(NumBL*sizeof(int*[2]));
	BLpar = malloc(NumBL*sizeof(double*[2]));

	double Charmm_kb, Charmm_bo, truth_bo_mean, truth_bo_median;
	for(i=0;i<NumBL;++i)
		{
		int count = fscanf(fp,"%d %d %lf %lf%*[\n]",&BLAtoms[i][0],&BLAtoms[i][1],&BLpar[i][0],&BLpar[i][1]);
		if (count != 4)
			{
			printf("error in reading geometry file\n");
			return 0;
			}
		}

        fscanf(fp,"%d%*[\n]",&NumBA);

	BAAtoms = malloc(NumBA*sizeof(int*[3]));
	BApar = malloc(NumBA*sizeof(double*[4]));

	double Charmm_kt, Charmm_bo1, Charmm_bo2, Charmm_to, truth_bo1, truth_bo2, truth_to_mean, truth_to_median; 
	for(i=0;i<NumBA;++i)
		{
		int count = fscanf(fp,"%d %d %d %lf %lf %lf %lf %*[\n]",&BAAtoms[i][0],&BAAtoms[i][1],&BAAtoms[i][2],&BApar[i][0],&BApar[i][1],&BApar[i][2],&BApar[i][3]);
				
		if (count != 7)
			{
			printf("error in reading geometry file\n");
			return 0;
			}
		}

        fclose(fp);

	// Create Bond Angle Motifs
	
	BAMotifs = malloc(NumBA*sizeof(double*[3][3]));

	for(i=0;i<NumBA;++i)
		create_angle_motif(BAMotifs[i],BApar[i]);

	// Dihedral Constraint

        snprintf(file, 50, "%s.dhd",ProID);

        fp=fopen(file,"r");
        if(!fp)
                {
                printf("dihedral file not found\n");
                return 0;
                }

        fscanf(fp,"%d%*[\n]",&NumDH);

	DHAtoms = malloc(NumDH*sizeof(int*[4]));

	DHMotifs = malloc(NumDH*sizeof(double*));
	for(i=0;i<NumDH;++i)
		DHMotifs[i] = malloc(NumConform*sizeof(double*[4][3]));

	for(i=0;i<NumDH;++i)
		{
		int count = fscanf(fp,"%d %d %d %d %*[\n]",&DHAtoms[i][0],&DHAtoms[i][1],&DHAtoms[i][2],&DHAtoms[i][3]);
		if (count != 4)
			{
			printf("error in reading dihedral file\n");
			return 0;
			}

		for(int z = 0; z < NumConform; ++z)
			for(int p = 0; p < 4; ++p)
				fscanf(fp,"%lf %lf %lf %*[\n]",&DHMotifs[i][z][p][0],&DHMotifs[i][z][p][1],&DHMotifs[i][z][p][2]);

		}

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}


void AAmapping()
        {
        int i,j;
        //char a1;

        for(i=65;i<=90;++i)
                AA[i]=0;

        AA['R']=1;
        AA['N']=2;
        AA['D']=3;
        AA['Q']=4;
        AA['E']=5;
        AA['H']=6;
        AA['K']=7;

        AA['C']=8;
        AA['M']=9;
        AA['G']=10;
        AA['P']=11;
        AA['S']=12;
        AA['T']=13;
        AA['W']=14;
        AA['Y']=15;

        AA['I']=16;
        AA['L']=17;
        AA['V']=18;
        AA['F']=19;
        AA['A']=20;

        // number of heavy atoms in all the amino acids

        lenAA[1] = 11;
        lenAA[2] = 8;
        lenAA[3] = 8;
        lenAA[4] = 9;
        lenAA[5] = 9;
        lenAA[6] = 10;
        lenAA[7] = 9;

        lenAA[8] = 6;
        lenAA[9] = 8;
        lenAA[10] = 4;
        lenAA[11] = 7;
        lenAA[12] = 6;
        lenAA[13] = 7;
        lenAA[14] = 14;
        lenAA[15] = 12;

        lenAA[16] = 8;
        lenAA[17] = 8;
        lenAA[18] = 7;
        lenAA[19] = 11;
        lenAA[20] = 5;

        // number of total atoms in all the amino acids after peptide bonds on both sides

        lenAAH[1] = 24;
        lenAAH[2] = 14;
        lenAAH[3] = 12;
        lenAAH[4] = 17;
        lenAAH[5] = 15;

	lenAAH[6] = (Histidine_Type == 2) ? 18 : 17; // if histidine is protonated
        lenAAH[7] = 22;
	lenAAH[8] = (Disulfide_Bonds) ? 10 : 11; // if cysteines are bonded (disulphide bonds)

        lenAAH[9] = 17;
        lenAAH[10] = 7;
        lenAAH[11] = 14;
        lenAAH[12] = 11;
        lenAAH[13] = 14;
        lenAAH[14] = 24;
        lenAAH[15] = 21;

        lenAAH[16] = 19;
        lenAAH[17] = 19;
        lenAAH[18] = 16;
        lenAAH[19] = 20;
        lenAAH[20] = 10;

	if (XPH) 		// If the Polar hydrogens are not present for H,S,T,Y
		{
		lenAAH[6] = 16;
		lenAAH[12] = 10;
		lenAAH[13] = 13;
		lenAAH[15] = 20;
		}

        // atom types in all the amino acids. Atoms "CNOSH" are indexed by 0,1,2,3,4 respectively 

        for(i=1;i<21;++i)
                {
                ATR[i] = malloc(lenAAH[i]*sizeof(int));
		
                for(j=0;j<lenAA[i];++j)
                        ATR[i][j] = 0;

                for(j=lenAA[i];j<lenAAH[i];++j)
                        ATR[i][j] = 4;

                ATR[i][0] = 1;
                ATR[i][3] = 2;
                }

        ATR[AA['C']][5] = 3;
        ATR[AA['W']][8] = 1;
        ATR[AA['D']][6] = 2;
        ATR[AA['D']][7] = 2;
        ATR[AA['N']][6] = 2;
        ATR[AA['N']][7] = 1;
        ATR[AA['Y']][11] = 2;
        ATR[AA['S']][5] = 2;
        ATR[AA['Q']][7] = 2;
        ATR[AA['Q']][8] = 1;
        ATR[AA['E']][7] = 2;
        ATR[AA['E']][8] = 2;
        ATR[AA['K']][8] = 1;
        ATR[AA['R']][7] = 1;
        ATR[AA['R']][9] = 1;
        ATR[AA['R']][10] = 1;
        ATR[AA['T']][5] = 2;
        ATR[AA['M']][6] = 3;
        ATR[AA['H']][6] = 1;
        ATR[AA['H']][9] = 1;
        }


void SCAtomMapping()
        {
        int i,j;

        NumSegs[0] = 0;
        NumSegs[1] = 5;
        NumSegs[2] = 3;
        NumSegs[3] = 3;
        NumSegs[4] = 4;
        NumSegs[5] = 4;
        NumSegs[6] = 3;
        NumSegs[7] = 6;
	
	NumSegs[8] = (Disulfide_Bonds) ? 2 : 3; // if cysteines are bonded (disulphide bonds)

        NumSegs[9] = 5;
        NumSegs[10] = 1;
        NumSegs[11] = 2;
        NumSegs[12] = 3;
        NumSegs[13] = 4;
        NumSegs[14] = 3;
        NumSegs[15] = 3;
        NumSegs[16] = 5;
        NumSegs[17] = 5;
        NumSegs[18] = 4;
        NumSegs[19] = 3;
        NumSegs[20] = 2;

	if (XPH)
		{
		NumSegs[12] = 2;
		NumSegs[13] = 3;
		}

        for (i=0;i<21;++i)
                {
                SegSize[i] = malloc((NumSegs[i])*sizeof(int));
                SegAtom[i] = malloc((NumSegs[i])*sizeof(int*));
                }

        memcpy(SegSize[1], (const int []) {5,5,5,5,10}, (NumSegs[1]) * sizeof(int));
        memcpy(SegSize[2], (const int []) {5,5,6}, (NumSegs[2]) * sizeof(int));
        memcpy(SegSize[3], (const int []) {5,5,4}, (NumSegs[3]) * sizeof(int));
        memcpy(SegSize[4], (const int []) {5,5,5,6}, (NumSegs[4]) * sizeof(int));
        memcpy(SegSize[5], (const int []) {5,5,5,4}, (NumSegs[5]) * sizeof(int));

	if (XPH)
		memcpy(SegSize[6], (const int []) {5,5,8}, (NumSegs[6]) * sizeof(int));  // No H on amides
	else
		{
		if (Histidine_Type == 2)
			memcpy(SegSize[6], (const int []) {5,5,10}, (NumSegs[6]) * sizeof(int));  // Protonated Histidine
		else
			memcpy(SegSize[6], (const int []) {5,5,9}, (NumSegs[6]) * sizeof(int)); // Neutral Histidine
		}

        memcpy(SegSize[7], (const int []) {5,5,5,5,5,5}, (NumSegs[7]) * sizeof(int));

	if (Disulfide_Bonds)
		memcpy(SegSize[8], (const int []) {5,5}, (NumSegs[8]) * sizeof(int));
	else
		memcpy(SegSize[8], (const int []) {5,5,3}, (NumSegs[8]) * sizeof(int));

        memcpy(SegSize[9], (const int []) {5,5,5,3,5}, (NumSegs[9]) * sizeof(int));
        memcpy(SegSize[10], (const int []) {5}, (NumSegs[10]) * sizeof(int));
        memcpy(SegSize[11], (const int []) {5,11}, (NumSegs[11]) * sizeof(int));

	if (XPH)
		{
		memcpy(SegSize[12], (const int []) {5,5}, (NumSegs[12]) * sizeof(int));
		memcpy(SegSize[13], (const int []) {5,5,5}, (NumSegs[13]) * sizeof(int));
		}
	else
		{
		memcpy(SegSize[12], (const int []) {5,5,3}, (NumSegs[12]) * sizeof(int));
		memcpy(SegSize[13], (const int []) {5,5,3,5}, (NumSegs[13]) * sizeof(int));
		}

        memcpy(SegSize[14], (const int []) {5,5,16}, (NumSegs[14]) * sizeof(int));

	if (XPH)
		memcpy(SegSize[15], (const int []) {5,5,12}, (NumSegs[15]) * sizeof(int));
	else
		memcpy(SegSize[15], (const int []) {5,5,13}, (NumSegs[15]) * sizeof(int));

        memcpy(SegSize[16], (const int []) {5,5,5,5,5}, (NumSegs[16]) * sizeof(int));
        memcpy(SegSize[17], (const int []) {5,5,5,5,5}, (NumSegs[17]) * sizeof(int));
        memcpy(SegSize[18], (const int []) {5,5,5,5}, (NumSegs[18]) * sizeof(int));
        memcpy(SegSize[19], (const int []) {5,5,12}, (NumSegs[19]) * sizeof(int));
        memcpy(SegSize[20], (const int []) {5,5}, (NumSegs[20]) * sizeof(int));

        for (i=0;i<21;++i)
                for (j=0;j<NumSegs[i];++j)
                        SegAtom[i][j] = malloc(SegSize[i][j]*sizeof(int));

        memcpy(SegAtom[1][0], (const int []) {0,1,2,4,11}, SegSize[1][0] * sizeof(int));
        memcpy(SegAtom[1][1], (const int []) {1,4,5,12,13}, SegSize[1][1] * sizeof(int));
        memcpy(SegAtom[1][2], (const int []) {4,5,6,14,15}, SegSize[1][2] * sizeof(int));
        memcpy(SegAtom[1][3], (const int []) {5,6,7,16,17}, SegSize[1][3] * sizeof(int));
        memcpy(SegAtom[1][4], (const int []) {6,7,8,9,10,18,19,20,21,22}, SegSize[1][4] * sizeof(int));

        memcpy(SegAtom[2][0], (const int []) {0,1,2,4,8}, SegSize[2][0] * sizeof(int));
        memcpy(SegAtom[2][1], (const int []) {1,4,5,9,10}, SegSize[2][1] * sizeof(int));
        memcpy(SegAtom[2][2], (const int []) {4,5,6,7,11,12}, SegSize[2][2] * sizeof(int));

        memcpy(SegAtom[3][0], (const int []) {0,1,2,4,8}, SegSize[3][0] * sizeof(int));
        memcpy(SegAtom[3][1], (const int []) {1,4,5,9,10}, SegSize[3][1] * sizeof(int));
        memcpy(SegAtom[3][2], (const int []) {4,5,6,7}, SegSize[3][2] * sizeof(int));

        memcpy(SegAtom[4][0], (const int []) {0,1,2,4,9}, SegSize[4][0] * sizeof(int));
        memcpy(SegAtom[4][1], (const int []) {1,4,5,10,11}, SegSize[4][1] * sizeof(int));
        memcpy(SegAtom[4][2], (const int []) {4,5,6,12,13}, SegSize[4][2] * sizeof(int));
        memcpy(SegAtom[4][3], (const int []) {5,6,7,8,14,15}, SegSize[4][3] * sizeof(int));

        memcpy(SegAtom[5][0], (const int []) {0,1,2,4,9}, SegSize[5][0] * sizeof(int));
        memcpy(SegAtom[5][1], (const int []) {1,4,5,10,11}, SegSize[5][1] * sizeof(int));
        memcpy(SegAtom[5][2], (const int []) {4,5,6,12,13}, SegSize[5][2] * sizeof(int));
        memcpy(SegAtom[5][3], (const int []) {5,6,7,8}, SegSize[5][3] * sizeof(int));

        memcpy(SegAtom[6][0], (const int []) {0,1,2,4,10}, SegSize[6][0] * sizeof(int));
        memcpy(SegAtom[6][1], (const int []) {1,4,5,11,12}, SegSize[6][1] * sizeof(int));

	if (XPH)
		memcpy(SegAtom[6][2], (const int []) {4,5,6,7,8,9,13,14}, SegSize[6][2] * sizeof(int)); // Protonated Histidine
	else
		{
		if (Histidine_Type == 2)
			memcpy(SegAtom[6][2], (const int []) {4,5,6,7,8,9,13,14,15,16}, SegSize[6][2] * sizeof(int)); // Protonated Histidine
		else
			memcpy(SegAtom[6][2], (const int []) {4,5,6,7,8,9,13,14,15}, SegSize[6][2] * sizeof(int));  // Neutral Histidine
		}

        memcpy(SegAtom[7][0], (const int []) {0,1,2,4,9}, SegSize[7][0] * sizeof(int));
        memcpy(SegAtom[7][1], (const int []) {1,4,5,10,11}, SegSize[7][1] * sizeof(int));
        memcpy(SegAtom[7][2], (const int []) {4,5,6,12,13}, SegSize[7][2] * sizeof(int));
        memcpy(SegAtom[7][3], (const int []) {5,6,7,14,15}, SegSize[7][3] * sizeof(int));
        memcpy(SegAtom[7][4], (const int []) {6,7,8,16,17}, SegSize[7][4] * sizeof(int));
        memcpy(SegAtom[7][5], (const int []) {7,8,18,19,20}, SegSize[7][5] * sizeof(int));

        memcpy(SegAtom[8][0], (const int []) {0,1,2,4,6}, SegSize[8][0] * sizeof(int));
        memcpy(SegAtom[8][1], (const int []) {1,4,5,7,8}, SegSize[8][1] * sizeof(int));
	if (!Disulfide_Bonds)
		memcpy(SegAtom[8][2], (const int []) {4,5,9}, SegSize[8][2] * sizeof(int));

        memcpy(SegAtom[9][0], (const int []) {0,1,2,4,8}, SegSize[9][0] * sizeof(int));
        memcpy(SegAtom[9][1], (const int []) {1,4,5,9,10}, SegSize[9][1] * sizeof(int));
        memcpy(SegAtom[9][2], (const int []) {4,5,6,11,12}, SegSize[9][2] * sizeof(int));
        memcpy(SegAtom[9][3], (const int []) {5,6,7}, SegSize[9][3] * sizeof(int));
        memcpy(SegAtom[9][4], (const int []) {6,7,13,14,15}, SegSize[9][4] * sizeof(int));

        memcpy(SegAtom[10][0], (const int []) {0,1,2,4,5}, SegSize[10][0] * sizeof(int));

        memcpy(SegAtom[11][0], (const int []) {0,1,2,4,7}, SegSize[11][0] * sizeof(int));
        memcpy(SegAtom[11][1], (const int []) {0,1,4,5,6,8,9,10,11,12,13}, SegSize[11][1] * sizeof(int));

        memcpy(SegAtom[12][0], (const int []) {0,1,2,4,6}, SegSize[12][0] * sizeof(int));
        memcpy(SegAtom[12][1], (const int []) {1,4,5,7,8}, SegSize[12][1] * sizeof(int));

	if (!XPH)
		memcpy(SegAtom[12][2], (const int []) {4,5,9}, SegSize[12][2] * sizeof(int));

        memcpy(SegAtom[13][0], (const int []) {0,1,2,4,7}, SegSize[13][0] * sizeof(int));
        memcpy(SegAtom[13][1], (const int []) {1,4,5,6,8}, SegSize[13][1] * sizeof(int));

	if (XPH)
		memcpy(SegAtom[13][2], (const int []) {4,6,9,10,11}, SegSize[13][2] * sizeof(int));
	else
		{
		memcpy(SegAtom[13][2], (const int []) {4,5,9}, SegSize[13][2] * sizeof(int));
		memcpy(SegAtom[13][3], (const int []) {4,6,10,11,12}, SegSize[13][3] * sizeof(int));
		}

        memcpy(SegAtom[14][0], (const int []) {0,1,2,4,14}, SegSize[14][0] * sizeof(int));
        memcpy(SegAtom[14][1], (const int []) {1,4,5,15,16}, SegSize[14][1] * sizeof(int));
        memcpy(SegAtom[14][2], (const int []) {4,5,6,7,8,9,10,11,12,13,17,18,19,20,21,22}, SegSize[14][2] * sizeof(int));

        memcpy(SegAtom[15][0], (const int []) {0,1,2,4,12}, SegSize[15][0] * sizeof(int));
        memcpy(SegAtom[15][1], (const int []) {1,4,5,13,14}, SegSize[15][1] * sizeof(int));
	if (XPH)
		memcpy(SegAtom[15][2], (const int []) {4,5,6,7,8,9,10,11,15,16,17,18}, SegSize[15][2] * sizeof(int));
	else
		memcpy(SegAtom[15][2], (const int []) {4,5,6,7,8,9,10,11,15,16,17,18,19}, SegSize[15][2] * sizeof(int));

        memcpy(SegAtom[16][0], (const int []) {0,1,2,4,8}, SegSize[16][0] * sizeof(int));
        memcpy(SegAtom[16][1], (const int []) {1,4,5,6,9}, SegSize[16][1] * sizeof(int));
        memcpy(SegAtom[16][2], (const int []) {4,5,7,10,11}, SegSize[16][2] * sizeof(int));
        memcpy(SegAtom[16][3], (const int []) {4,6,12,13,14}, SegSize[16][3] * sizeof(int));
        memcpy(SegAtom[16][4], (const int []) {5,7,15,16,17}, SegSize[16][4] * sizeof(int));

        memcpy(SegAtom[17][0], (const int []) {0,1,2,4,8}, SegSize[17][0] * sizeof(int));
        memcpy(SegAtom[17][1], (const int []) {1,4,5,9,10}, SegSize[17][1] * sizeof(int));
        memcpy(SegAtom[17][2], (const int []) {4,5,6,7,11}, SegSize[17][2] * sizeof(int));
        memcpy(SegAtom[17][3], (const int []) {5,6,12,13,14}, SegSize[17][3] * sizeof(int));
        memcpy(SegAtom[17][4], (const int []) {5,7,15,16,17}, SegSize[17][4] * sizeof(int));

        memcpy(SegAtom[18][0], (const int []) {0,1,2,4,7}, SegSize[18][0] * sizeof(int));
        memcpy(SegAtom[18][1], (const int []) {1,4,5,6,8}, SegSize[18][1] * sizeof(int));
        memcpy(SegAtom[18][2], (const int []) {4,5,9,10,11}, SegSize[18][2] * sizeof(int));
        memcpy(SegAtom[18][3], (const int []) {4,6,12,13,14}, SegSize[18][3] * sizeof(int));

        memcpy(SegAtom[19][0], (const int []) {0,1,2,4,11}, SegSize[19][0] * sizeof(int));
        memcpy(SegAtom[19][1], (const int []) {1,4,5,12,13}, SegSize[19][1] * sizeof(int));
        memcpy(SegAtom[19][2], (const int []) {4,5,6,7,8,9,10,14,15,16,17,18}, SegSize[19][2] * sizeof(int));

        memcpy(SegAtom[20][0], (const int []) {0,1,2,4,5}, SegSize[20][0] * sizeof(int));
        memcpy(SegAtom[20][1], (const int []) {1,4,6,7,8}, SegSize[20][1] * sizeof(int));

/*
	ResAtomName[1] = (const char[]) {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2", 
                                       "HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3", "HE", "HH11", "HH12", "HH21", "HH22", "H"};

	ResAtomName[2] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2", "HA", "HB2", "HB3", "HD21", "HD22", "H"};
	ResAtomName[3] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2", "HA", "HB2", "HB3", "H"};
	ResAtomName[4] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2", "HA", "HB2", "HB3", "HG2", "HG3", "HE21", "HE22", "H"};
	ResAtomName[5] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2", "HA", "HB2", "HB3", "HG2", "HG3", "H"};

	if (XPH)
		ResAtomName[6] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD2", "HE1", "H"};
	else
		{
		if (Histidine_Type == 0)
			ResAtomName[6] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "H"};
		else if (Histidine_Type == 1)
			ResAtomName[6] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD2", "HE1", "HE2", "H"};
		else	
			ResAtomName[6] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "H"};
		}

	ResAtomName[7] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ", 
			"HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3", "HE2", "HE3", "HZ1", "HZ2", "HZ3", "H"};

	if (Disulfide_Bonds)
		ResAtomName[8] = (const char []) {"N", "CA", "C", "O", "CB", "SG", "HA", "HB2", "HB3", "H"};
	else
		ResAtomName[8] = (const char []) {"N", "CA", "C", "O", "CB", "SG", "HA", "HB2", "HB3", "HG", "H"};

	ResAtomName[9] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "SD", "CE", "HA", "HB2", "HB3", "HG2", "HG3", "HE1", "HE2", "HE3", "H"};
	ResAtomName[10] = (const char []) {"N", "CA", "C", "O", "HA2", "HA3", "H"};
	ResAtomName[11] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD", "HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3"};

	if (XPH)
		{
		ResAtomName[12] = (const char []) {"N", "CA", "C", "O", "CB", "OG", "HA", "HB2", "HB3", "HG", "H"};
		ResAtomName[13] = (const char []) {"N", "CA", "C", "O", "CB", "OG1", "CG2", "HA", "HB", "HG1", "HG21", "HG22", "HG23", "H"};
		}
	else
		{
		ResAtomName[12] = (const char []) {"N", "CA", "C", "O", "CB", "OG", "HA", "HB2", "HB3", "H"};
		ResAtomName[13] = (const char []) {"N", "CA", "C", "O", "CB", "OG1", "CG2", "HA", "HB", "HG21", "HG22", "HG23", "H"};
		}

	ResAtomName[14] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2", 
			"HA", "HB2", "HB3", "HD1", "HE1", "HE3", "HZ2", "HZ3", "HH2", "H"};

	if (XPH)
		ResAtomName[15] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "H"};
	else
		ResAtomName[15] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "HH", "H"};

	ResAtomName[16] = (const char []) {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1", 
			"HA", "HB", "HG12", "HG13", "HG21", "HG22", "HG23", "HD11", "HD12", "HD13", "H"};
	ResAtomName[17] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", 
		"HA", "HB2", "HB3", "HG", "HD11", "HD12", "HD13", "HD21", "HD22", "HD23", "H"};
	ResAtomName[18] = (const char []) {"N", "CA", "C", "O", "CB", "CG1", "CG2", "HA", "HB", "HG11", "HG12", "HG13", "HG21", "HG22", "HG23", "H"};
	ResAtomName[19] = (const char []) {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "HZ", "H"};
	ResAtomName[20] = (const char []) {"N", "CA", "C", "O", "CB", "HA", "HB1", "HB2", "HB3", "H"};

	const char *atom_names[][24] = {
		// 1 - ARG
		{"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2", "HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3", "HE", "HH11", "HH12", "HH21", "HH22", "H"},
		// 2 - ASN
		{"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2", "HA", "HB2", "HB3", "HD21", "HD22", "H"},
		// 3 - ASP
		{"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2", "HA", "HB2", "HB3", "H"},
		// 4 - GLN
		{"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2", "HA", "HB2", "HB3", "HG2", "HG3", "HE21", "HE22", "H"},
		// 5 - GLU
		{"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2", "HA", "HB2", "HB3", "HG2", "HG3", "H"},
		// 6 - HIS (HID)
		{"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "H"},
		// 7 - HIS (HIE)
		{"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD2", "HE1", "HE2", "H"},
		// 8 - HIS (HIP)
		{"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "H"},
		// 9 - LYS
		{"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ", "HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3", "HE2", "HE3", "HZ1", "HZ2", "HZ3", "H"},
		// 10 - CYS (in disulfide bond)
		{"N", "CA", "C", "O", "CB", "SG", "HA", "HB2", "HB3", "H"},
		// 11 - CYS (not in disulfide bond)
		{"N", "CA", "C", "O", "CB", "SG", "HA", "HB2", "HB3", "HG", "H"},
		// 12 - MET
		{"N", "CA", "C", "O", "CB", "CG", "SD", "CE", "HA", "HB2", "HB3", "HG2", "HG3", "HE1", "HE2", "HE3", "H"},
		// 13 - GLY
		{"N", "CA", "C", "O", "HA2", "HA3", "H"},
		// 14 - PRO
		{"N", "CA", "C", "O", "CB", "CG", "CD", "HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3"},
		// 15 - SER
		{"N", "CA", "C", "O", "CB", "OG", "HA", "HB2", "HB3", "HG", "H"},
		// 16 - THR
		{"N", "CA", "C", "O", "CB", "OG1", "CG2", "HA", "HB", "HG1", "HG21", "HG22", "HG23", "H"},
		// 17 - TRP
		{"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2", "HA", "HB2", "HB3", "HD1", "HE1", "HE3", "HZ2", "HZ3", "HH2", "H"},
		// 18 - TYR
		{"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "HH", "H"},
		// 19 - ILE
		{"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1", "HA", "HB", "HG12", "HG13", "HG21", "HG22", "HG23", "HD11", "HD12", "HD13", "H"},
		// 20 - LEU
		{"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "HA", "HB2", "HB3", "HG", "HD11", "HD12", "HD13", "HD21", "HD22", "HD23", "H"},
		// 21 - VAL
		{"N", "CA", "C", "O", "CB", "CG1", "CG2", "HA", "HB", "HG11", "HG12", "HG13", "HG21", "HG22", "HG23", "H"},
		// 22 - PHE
		{"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "HZ", "H"},
		// 23 - ALA
		{"N", "CA", "C", "O", "CB", "HA", "HB1", "HB2", "HB3", "H"}
	};

	for (int i = 1; i <= 20; i++) 
		{	
		if (i == 6) 
			memcpy(ResAtomName[i], atom_names[5 + Histidine_Type], lenAAH[i] * sizeof(char*));
		else if (i == 7) 
			memcpy(ResAtomName[i], atom_names[8], lenAAH[i] * sizeof(char*));
		else if (i == 8) 
			memcpy(ResAtomName[i], atom_names[9 + !Disulfide_Bonds], lenAAH[i] * sizeof(char*));
		else if (i > 8) 
			memcpy(ResAtomName[i], atom_names[i+2], lenAAH[i] * sizeof(char*));
		else
			memcpy(ResAtomName[i], atom_names[i-1], lenAAH[i] * sizeof(char*));
		}
*/
        }

int get_refine_parms(char *refine_parm_file)
	{
	int i,m,n,c,SizeDE;

        FILE *fp;
	int Num_Conform_Init;

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        fp=fopen(refine_parm_file,"r");
        if(!fp)
                {
                printf("file containing B-factors and Occupation probability is not found\n");
                return 0;
                }

        fscanf(fp,"%d%*[\n]",&Num_Conform_Init);

	// Allocate memory for B-Factors

	B_factors = malloc(NumConform*sizeof(double*));
	Occ_Prob = malloc(NumConform*sizeof(double*));

        for (c=0;c<NumConform;++c)
		{
		B_factors[c] = malloc(TotAtoms*sizeof(double*));
		Occ_Prob[c] = malloc(TotAtoms*sizeof(double*));
		}
	
	// Read B-factors

	if  (Num_Conform_Init == 1)
		for (i=0;i<TotAtoms;++i)
			{
			int count = fscanf(fp,"%*d %*d %lf %lf%*[\n]",&B_factors[0][i], &Occ_Prob[0][i]);

			if (count != 2)
				return 0;

			for (c=1;c<NumConform;++c)
				{
				B_factors[c][i] = B_factors[0][i];
				Occ_Prob[c][i] = Occ_Prob[0][i];
				}
			}

	else if  (Num_Conform_Init == NumConform)
		for (c=0;c<NumConform;++c)
			for (i=0;i<TotAtoms;++i)
				{
				int count = fscanf(fp,"%*d %*d %lf %lf%*[\n]",&B_factors[c][i], &Occ_Prob[c][i]);
				if (count != 2)
					return 0;
				}

	else
		{perror("Number of initial conformations provided is neither 1 nor the same as the NumConform"); return 0;}

        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}

int get_crystallographic_data(char *crystal_file)
	{
	int i;
	
        FILE *fp;

        if (chdir("Files4RRRv2") != 0) {perror("chdir failed"); return 0;}

        fp=fopen(crystal_file,"r");
        if(!fp)
                {
                printf("Crystallographic file not found\n");
                return 0;
                }

        fscanf(fp,"%lf%*[ ]%lf%*[ ]%lf%*[ ]%*[\n]",&CrystalSize.X,&CrystalSize.Y,&CrystalSize.Z);
	fscanf(fp,"%d%*[\n]",&Num_Miller_Indices);

	// Allocate memory for Crystallographic Data

	Scattering_data = malloc(Num_Miller_Indices*sizeof(double*[2]));
	Intensity_data = malloc(Num_Miller_Indices*sizeof(double));
	Miller_Indices = malloc(Num_Miller_Indices*sizeof(int*[3]));
	Miller_Indices_ROF = malloc(Num_Miller_Indices*sizeof(int));

	MImax.X = 0;
	MImax.Y = 0;
	MImax.Z = 0;

	for (i=0;i<Num_Miller_Indices;++i)
		{
		int items_read = fscanf(fp,"%d %d %d %lf %lf\n",&Miller_Indices[i][0],&Miller_Indices[i][1],&Miller_Indices[i][2],&Scattering_data[i][0],&Scattering_data[i][1]);
		if (items_read != 5)
			{
			printf("Error reading data for index %d\n", i);
			return 0;
			break;
			}

		Intensity_data[i] = sq(Scattering_data[i][0]) + sq(Scattering_data[i][1]);
 
		if (Miller_Indices[i][0] > MImax.X) {MImax.X = Miller_Indices[i][0];}
		if (Miller_Indices[i][1] > MImax.Y) {MImax.Y = Miller_Indices[i][1];}
		if (Miller_Indices[i][2] > MImax.Z) {MImax.Z = Miller_Indices[i][2];}
		}

	MImax.X += 1;
	MImax.Y += 1;
	MImax.Z += 1;

        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	for (i=0;i<Num_Miller_Indices;++i)
		Miller_Indices_ROF[i] = Miller_Indices[i][0] * MImax.Y * MImax.Z + Miller_Indices[i][1] * MImax.Z + Miller_Indices[i][2];

	TotalMI = MImax.X * MImax.Y * MImax.Z;

	KVectorSet = malloc(TotalMI*sizeof(double*[3]));
	KVectorSetMag = malloc(TotalMI*sizeof(double));
	rescale_factor = malloc(TotalMI*sizeof(double));

	for (int i = 0; i < MImax.X; ++i)
		for (int j = 0; j < MImax.Y; ++j)
			for (int k = 0; k < MImax.Z; ++k)
				{
				int index = i * MImax.Y * MImax.Z + j * MImax.Z + k;

				KVectorSet[index][0] = 2 * M_PI * i / CrystalSize.X;
				KVectorSet[index][1] = 2 * M_PI * j / CrystalSize.Y;
				KVectorSet[index][2] = 2 * M_PI * k / CrystalSize.Z;

				KVectorSetMag[index] = sqrt(sq(i / CrystalSize.X) + sq(j / CrystalSize.Y) + sq(k / CrystalSize.Z));

				//rescale_factor[index] = (1 - 0.5 * exp(-sq(KVectorSetMag[index])));
				rescale_factor[index] = sq(tanh(filter_strength * sq(KVectorSetMag[index])));
				}

	return 1;
	}

int get_ground_truth(char *filename)
	{
	int c,i,j,k;
	
        FILE *fp;

        if (chdir("Init_Files4RRR") != 0) {perror("chdir failed"); return 0;}

        fp=fopen(filename,"r");
        if(!fp)
                {
                printf("File containing the ground truth coordinates is not found\n");
                return 0;
                }

	int Num_Conform_Truth;

	fscanf(fp,"%d%*[\n]",&Num_Conform_Truth);

        ActualCoor = malloc(Num_Conform_Truth*sizeof(double**));

        for(c=0;c<Num_Conform_Truth;++c)
		{
                ActualCoor[c] = malloc(ProLen*sizeof(double*));
		for(i=0;i<ProLen;++i)
			ActualCoor[c][i] = malloc(lenRP[i]*sizeof(double*[3]));
		}

        ActualSolCoor = malloc(Num_Conform_Truth*sizeof(double*));

        for(c=0;c<Num_Conform_Truth;++c)
                ActualSolCoor[c] = malloc(NumSol*sizeof(double*[3]));

        for(c=0;c<Num_Conform_Truth;++c)
		{
		for(i=0;i<ProLen;++i)
			for (j=0;j<lenRP[i];++j)
				for(k=0;k<3;++k)
					fscanf(fp,"%lf%*[ ]%*[\n]",&ActualCoor[c][i][j][k]);

		for(i=0;i<NumSol;++i)
			for(k=0;k<3;++k)
				fscanf(fp,"%lf%*[ ]%*[\n]",&ActualSolCoor[c][i][k]);
		}

        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}

int load_initial_coor(char *filename)
	{
	int c,i,j,k;
	
        FILE *fp;

        if (chdir("Init_Files4RRR") != 0) {perror("chdir failed"); return 0;}

        fp=fopen(filename,"r");
        if(!fp)
                {
                printf("Loading initial coordinates failed\n");
                return 0;
                }

	int Num_Conform_Init;

	fscanf(fp,"%d%*[\n]",&Num_Conform_Init);

        if(Num_Conform_Init != 1 && Num_Conform_Init != NumConform)
                {
                printf("Number of Conformations is not equal to 1 or NumConform = %d\n",NumConform);
                return 0;
                }

        for(c=0;c<Num_Conform_Init;++c)
		{
		for(i=0;i<ProLen;++i)
			for (j=0;j<lenRP[i];++j)
				for(k=0;k<3;++k)
					fscanf(fp,"%lf%*[ ]%*[\n]",&atom[c][i][j][k]);

		for(i=0;i<NumSol;++i)
			for(k=0;k<3;++k)
				fscanf(fp,"%lf%*[ ]%*[\n]",&solatom[c][i][k]);
		}

	if (Num_Conform_Init == 1 && NumConform > 1)
		for(c=1;c<NumConform;++c)
			{
			for(i=0;i<ProLen;++i)
				for (j=0;j<lenRP[i];++j)
					for(k=0;k<3;++k)
						atom[c][i][j][k] = atom[0][i][j][k];

			for(i=0;i<NumSol;++i)
				for(k=0;k<3;++k)
					solatom[c][i][k] = solatom[0][i][k];
			}

        fclose(fp);

        if (chdir("..") != 0) {perror("chdir failed"); return 0;}

	return 1;
	}

void write_constraint_stats()
	{
        FILE *fp;
	double dmin;

        fp=fopen(statsfile,"a");

        fprintf(fp,"\n\nSC Motif Error\n\n");

	for (int i=0;i<ProLen;++i)
		{
		for(int j=0;j<NumSegsRP[i];++j)
			{
			fprintf(fp,"%d %d \t ",i,j);
			for(int c=0;c<NumConform;++c)
				fprintf(fp,"%lf \t ",SCerr[c][i][j]);
			fprintf(fp,"\n");
			}
		fprintf(fp,"\n");
		}

        fprintf(fp,"\n\nCT Motif Error\n\n");

	for (int i=0;i<ProLen-1;++i)
		{
		fprintf(fp,"%d \t ",i);
		for(int c=0;c<NumConform;++c)
			fprintf(fp,"%lf \t ",CTerr[c][i]);
		fprintf(fp,"\n");
		}

        fprintf(fp,"\n\nVolume Exclusion Error\n\n");

	if (tVXerr < 0.01)
		for (int c=0;c<NumConform;++c)
			for(int i=0; i<TotAtoms; ++i)
				for(int j=i+1; j<TotAtoms; ++j)
					{
					if (i < TotAtomsRP && j < TotAtomsRP)
						{
						int res_num1 = A2R[i][0];
						int atom_num1 = A2R[i][1];
						int res_num2 = A2R[j][0];
						int atom_num2 = A2R[j][1];

						if (CONH[res_num1][res_num2][atom_num1][atom_num2] == 0)
							continue;

						dmin = VXRR[res_num1][res_num2][atom_num1][atom_num2];

						double dis = 0.;

						for (int k=0;k<3;++k)
							dis += sq(atom[c][res_num1][atom_num1][k] - atom[c][res_num2][atom_num2][k]);
						dis = sqrt(dis);

						if (dis < dmin)
							fprintf(fp,"%d   %d %d \t %d %d \t %lf  %lf  %lf \n",c,res_num1,atom_num1,res_num2,atom_num2, dis, dmin, etaVX[c][i][j]);
						}

					else if (i < TotAtomsRP && j >= TotAtomsRP)
						{
						int res_num1 = A2R[i][0];
						int atom_num1 = A2R[i][1];
						dmin = VXRS[res_num1][atom_num1][0];   // 0 as we're only looking at the oxygen atom and ignoring H atoms

						double dis = 0.;

						for (int k=0;k<3;++k)
							dis += sq(atom[c][res_num1][atom_num1][k] - solatom[c][j - TotAtomsRP][k]);
						dis = sqrt(dis);

						if (dis < dmin)
							fprintf(fp,"%d   %d %d \t S  %d \t %lf  %lf  %lf \t %lf\n",c,res_num1,atom_num1,j-TotAtomsRP, dis, dmin, etaVX[c][i][j], parRP[res_num1][atom_num1][0]);
						}

					else
						{
						dmin = VXSS[0][0];

						double dis = 0.;

						for (int k=0;k<3;++k)
							dis += sq(solatom[c][i-TotAtomsRP][k] - solatom[c][j - TotAtomsRP][k]);
						dis = sqrt(dis);

						if (dis < dmin)
							fprintf(fp,"%d   S  %d \t S  %d \t %lf  %lf  %lf \n",c,i-TotAtomsRP,j-TotAtomsRP, dis, dmin, etaVX[c][i][j]);
						}
					}
			
        fprintf(fp,"\n\nBond Length Constraint\n\n");
        for(int c=0;c<NumConform;++c)
		for(int i=0;i<NumBL;++i)
			{
			double dis = 0.;

			for (int k=0;k<3;++k)
				dis += sq(atom[c][A2R[BLAtoms[i][0]][0]][A2R[BLAtoms[i][0]][1]][k] - atom[c][A2R[BLAtoms[i][1]][0]][A2R[BLAtoms[i][1]][1]][k]);
			dis = sqrt(dis);

			char atom_name1[8];
			char atom_name2[8];
			snprintf(atom_name1, sizeof(atom_name1), "%s", ResAtomName[A2R[BLAtoms[i][0]][0]][A2R[BLAtoms[i][0]][1]]);
			snprintf(atom_name2, sizeof(atom_name2), "%s", ResAtomName[A2R[BLAtoms[i][1]][0]][A2R[BLAtoms[i][1]][1]]);
			if (fabs(dis - BLpar[i][0]) > BLpar[i][1] && fabs(dis - BLpar[i][0]) > 0.01) 
			fprintf(fp,"%d \t %d %d %d %d \t %lf %lf \t %lf %lf\t %s - %s\n", c, A2R[BLAtoms[i][0]][0],A2R[BLAtoms[i][0]][1], A2R[BLAtoms[i][1]][0],A2R[BLAtoms[i][1]][1], dis, BLpar[i][0], fabs(dis - BLpar[i][0]), BLpar[i][0],atom_name1, atom_name2);
			}

        fprintf(fp,"\n\nDihedral Constraint\n\n");

        for(int c=0;c<NumConform;++c)
		for (int i=0;i<NumDH;++i)
			{
			if (DHerr[c][i] > 0.0001)
				{
				char atom_name1[8];
				char atom_name2[8];
				char atom_name3[8];
				char atom_name4[8];
				snprintf(atom_name1, sizeof(atom_name1), "%s", ResAtomName[A2R[DHAtoms[i][0]][0]][A2R[DHAtoms[i][0]][1]]);
				snprintf(atom_name2, sizeof(atom_name2), "%s", ResAtomName[A2R[DHAtoms[i][1]][0]][A2R[DHAtoms[i][1]][1]]);
				snprintf(atom_name3, sizeof(atom_name3), "%s", ResAtomName[A2R[DHAtoms[i][2]][0]][A2R[DHAtoms[i][2]][1]]);
				snprintf(atom_name4, sizeof(atom_name4), "%s", ResAtomName[A2R[DHAtoms[i][3]][0]][A2R[DHAtoms[i][3]][1]]);

				fprintf(fp,"%d \t %d %d \t  %lf \t %s   %s   %s   %s \n",i,A2R[DHAtoms[i][0]][0],A2R[DHAtoms[i][3]][0],DHerr[c][i], atom_name1,atom_name2,atom_name3,atom_name4);
				}
			}

	fprintf(fp,"\n\nBond Angle Constraint\n\n");
        for(int c=0;c<NumConform;++c)
		for(int i=0;i<NumBA;++i)
			{

			double vec1[3], vec2[3];

			for (int k=0;k<3;++k)
				{
				vec1[k] = atom[c][A2R[BAAtoms[i][0]][0]][A2R[BAAtoms[i][0]][1]][k] - atom[c][A2R[BAAtoms[i][1]][0]][A2R[BAAtoms[i][1]][1]][k];
				vec2[k] = atom[c][A2R[BAAtoms[i][2]][0]][A2R[BAAtoms[i][2]][1]][k] - atom[c][A2R[BAAtoms[i][1]][0]][A2R[BAAtoms[i][1]][1]][k];
				}

			double theta = acos(dot_prod(vec1,vec2)/(sqrt(norm(vec1)*norm(vec2))));

			if (fabs(theta - BApar[i][2]) > BApar[i][3] && fabs(theta - BApar[i][2]) > 0.05) 
				{
				char atom_name1[8];
				char atom_name2[8];
				char atom_name3[8];
				snprintf(atom_name1, sizeof(atom_name1), "%s", ResAtomName[A2R[BAAtoms[i][0]][0]][A2R[BAAtoms[i][0]][1]]);
				snprintf(atom_name2, sizeof(atom_name2), "%s", ResAtomName[A2R[BAAtoms[i][1]][0]][A2R[BAAtoms[i][1]][1]]);
				snprintf(atom_name3, sizeof(atom_name3), "%s", ResAtomName[A2R[BAAtoms[i][2]][0]][A2R[BAAtoms[i][2]][1]]);

				fprintf(fp,"%d \t %d %d \t %d %d \t %d %d \t", c, A2R[BAAtoms[i][0]][0],A2R[BAAtoms[i][0]][1], A2R[BAAtoms[i][1]][0],A2R[BAAtoms[i][1]][1],A2R[BAAtoms[i][2]][0],A2R[BAAtoms[i][2]][1]);
				fprintf(fp,"%lf %lf \t %lf %lf %lf \t \t %s - %s -%s \n",BApar[i][2], theta, fabs(theta - BApar[i][2]), BApar[i][3], 180.*fabs(theta - BApar[i][2])/M_PI, atom_name1, atom_name2, atom_name3);
				}
			}

	fclose(fp);
	}

void init(int perturb, double lambda)
	{
	int c,i,j,k,m,n,p,q,r,SizeDE;
	const int totalMI = MImax.X * MImax.Y * MImax.Z;

	double x,y,z;

	double init_delta = 0.0;
	double atom_position[3];

	for(c=0;c<NumConform;++c)
		{
		for(i=0;i<ProLen;++i)
			for(j=0;j<lenRP[i];++j)
				{
				m = R2A[i][j];
				// testing
				// this allows densities and atomic position's perturbations to be independent

				//for(k=0;k<3;++k)
				//	atom_position[k] = perturb*atom[c][i][j][k] + lambda*urand(-1.,1.);
				//get_reciprocal_density_atom(atom_position, RD[c][m], Density_AllAtomO[c][m]);
				// testing

				for(k=0;k<3;++k)
					atom[c][i][j][k] = perturb*atom[c][i][j][k] + lambda*urand(-1.,1.);

				// actual
				get_reciprocal_density_atom(atom[c][i][j], RD[c][m], Density_AllAtomO[c][m]);
				}

		for(i=0;i<NumSol;++i)
			{
			m = TotAtomsRP + i;
			// testing
			// this allows densities and atomic position's perturbations to be independent

			//for(k=0;k<3;++k)
			//	atom_position[k] = perturb*solatom[c][i][k] + lambda*urand(-1.,1.);
			//get_reciprocal_density_atom(atom_position, RD[c][m], Density_AllAtomO[c][m]);
			// testing

			//for(k=0;k<3;++k)
			//	solatom[c][i][k] = perturb*solatom[c][i][k] + lambda*urand(-1.,1.);

			// actual
			get_reciprocal_density_atom(solatom[c][i], RD[c][m], Density_AllAtomO[c][m]);
			}

		for(m = 0; m < TotAtomsRP; ++m)
			for(r=0;r<totalMI;++r)
				for(p=0;p<4;++p)
					{
					RD[c][m][r][p][0] += init_delta*Density_AllAtomO[c][m][r]*urand(-1.,1.);
					RD[c][m][r][p][1] += init_delta*Density_AllAtomO[c][m][r]*urand(-1.,1.);
					//RD[c][m][r][p][0] = Density_AllAtomO[c][m][r]*urand(-1.,1.);
					//RD[c][m][r][p][1] = Density_AllAtomO[c][m][r]*urand(-1.,1.);
					}
		}


	// Determine bad atoms and escape from near-solution traps

	changeVar(VX, SC, CT, SS, BL, BA, DH);

	//initialize_weights();
	manual_initialize_weights();
	}

int main(int argc,char* argv[])
        {
        int c,iterstride,seed;
        double stoperr;
        char *id, *refine_parm_file, *crystal_file, *init_file;

        FILE *fp;

        if(argc != 16)
		{
		printf("Expected 15 arguments, but got %d\n", argc);
		return 1;
		}

	ProID = argv[1];
	NumSol = atoi(argv[2]);
	NumConform = atoi(argv[3]);
	id = argv[4];
	beta = atof(argv[5]);
	maxiter = atoi(argv[6]);
	iterstride = atoi(argv[7]);
	stoperr = atof(argv[8]);
	epsilon = atof(argv[9]);
	refine_parm_file = argv[10];
	crystal_file = argv[11];
	metric_k = atof(argv[12]);
	init_file = argv[13];
	seed = atoi(argv[14]);
	filter_strength = atof(argv[15]);

        snprintf(pdbreffile, 50, "%s.pdb",id);
        snprintf(reffile, 50, "%s.ref",id);
        snprintf(errfile, 50, "%s.err",id);
        snprintf(statsfile, 50, "%s.stats",id);
        snprintf(solfile, 50, "%s.sol",id);

        snprintf(ProFile, 50, "%s.seq",ProID);

        if (!get_protein(ProFile))
                return 1;
	
	// These two initializing functions depend on the given protein due to amino acid types, e.g., type of Cysteine and Histidine and XPH 
        AAmapping();
        SCAtomMapping();

        if (!allocate_protein_parms())
                return 1;

        if (!get_atoms_info())
                return 1;

        if (!get_non_bonded_info())
                return 1;

        if (!get_protein_geometry())
                return 1;

        if (!getRigidMotifs())
                return 1;

        if (!getMotifsSC())
                return 1;

	if (!get_crystallographic_data(crystal_file))
		return 1;

	if (!get_refine_parms(refine_parm_file))
		return 1;

        fp=fopen(errfile,"w");
        fclose(fp);

        fp=fopen(solfile,"w");
        fclose(fp);

        fp=fopen(statsfile,"w");
        for(c=0;c<argc;++c)
                fprintf(fp,"%s ",argv[c]);
        fprintf(fp,"\n\n");

        fprintf(fp,"Protein Size: %d\n\n",ProLen);
        fprintf(fp,"Residue Types:\n");

        for(c=0;c<ProLen;++c)
                fprintf(fp,"%d ",RT[c]);
        fprintf(fp,"\n\n");

        fclose(fp);

	get_reciprocal_density_allatoms_origin();

        makevars();
        srand(seed);

        //if (!get_ground_truth(init_file))
        if (!get_ground_truth("ground_truth.init"))
                return 1;

        if (!load_initial_coor(init_file))
                return 1;

	init(1, 0.);

        fp=fopen(statsfile,"a");
	double rms_error;
        fprintf(fp,"\nInitial R-Factor: %lf\n",get_Rfactor_kspace(&rms_error, RD));
        fprintf(fp,"\nInitial RMS error in the Scattering Factors: %lf\n\n",rms_error);
        fclose(fp);

        printf("\nInitial RMS error in the Scattering Factors: %lf\n\n",rms_error);
	// For debugging

/*
	double atom_position[3];

	for(int i = 0; i < 3; ++i)
		atom_position[i] = atom[0][0][0][i] + 0.2;

	mapping_RD_tangent_space2(atom_position, RD[0][0], 10, Density_AllAtomO[0][0]);

        double deltat;
        clock_t start;
        start = omp_get_wtime();
	int i;
	for(i = 0; i < 1; ++i)
		{
		projA(VX, SC, CT, SS, BL, BA);
		reflect(VXA, SCA, CTA, SSA, BLA, BAA);
		projB(VXR, SCR, CTR, SSR, BLR, BAR);
		}
        deltat=((omp_get_wtime()-start)/i);
	printf("%lf \n", deltat);
	//RRR();
        //iter = solve(maxiter,iterstride,stoperr);
*/




        double deltat, iterpersec;
        clock_t start;
        start = omp_get_wtime();
        iter = solve(maxiter,iterstride,stoperr);

        deltat=omp_get_wtime()-start;

        fp=fopen(statsfile,"a");
        if(iter)
                {
                iterpersec=iter/deltat;
                fprintf(fp,"\nTime elapsed: %10.2lf \nNumber of iterations: %d \n",deltat,iter);
                }
        else
                {
                iterpersec=maxiter/deltat;
                fprintf(fp,"\nTime elapsed: %10.2lf \n",deltat);
                }

        fprintf(fp,"iterations/sec:%10.2lf\n\n",iterpersec);
        fclose(fp);

	write_constraint_stats();

        return 0;
        }
