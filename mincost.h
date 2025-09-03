#ifndef MINCOST_H
#define MINCOST_H

// External variable declarations
extern int Match_Matrix_Size;  // Size of the Matrix
extern double **Match_Matrix;  // Cost Matrix
extern int *MinCost_Matching;  // MinCost Matching containing the result

// Function declaration
void perm_proj(double **Match_Matrix, int *MinCost_Matching);

#endif
