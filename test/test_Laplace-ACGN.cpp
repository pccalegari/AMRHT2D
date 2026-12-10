#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cmath>
#include <ctime>
#include "mesh.h" 
#include <vector>
#include "test_functions.h"

#include <petscmat.h>
#include <petscksp.h>
#include <petscdm.h>
#include <petscdmda.h>

#define PI 3.1415926535897

using namespace std;

/*double sol_u(double x, double y, double t) {
  //return (sin(2.0 * PI * x) * sin(2.0 * PI * y));
  return exp(0.5*x)*exp(0.5*y);
}

double f_rhs(double x, double y) {
  //return (8.0 * PI * PI * sin(2.0 * PI * x) * sin(2.0 * PI * y));
  return -0.5*exp(0.5*x)*exp(0.5*y);
}

double c_alpha(double x, double y){
  return 1.0;
}
*/

static char help[] = "Solve a Poisson 2D in adaptive mesh!";

int main (int argc, char **args){

  int number_of_levels = 2, nxb = 4, nyb;
  int ncell, level, ir, jr;
  dominio *D;
  cell c;
  cell * ppc;
  double xbegin, ybegin, xend, yend;
  mesh *M;
  double dx, dy, xd, yd, dx2, dy2;
  list <cell *> *l;
  list <cell *>::iterator it, kt;
  KSP ksp;
  PetscReal norm, aux, auxp, ae, aw, as, an;
  Vec uexa, rhs, r, u; //, alpha;
  Mat A;
  PetscInt i, j, iglobal;
  PC pc;
  PetscMPIInt size;
  PetscLogDouble t1, t2;

  xbegin = ybegin = 0.0;
  xend = yend = 1.0;
  nyb = nxb;
  D = new dominio(xbegin, ybegin, xend, yend);
  M = new mesh(D, number_of_levels, nxb, nyb);

  /* Geração da malha adaptativa */
  /* Malha em L */
/*for(int i = 0; i < number_of_levels - 1; i++){
    l = M->get_list_cell_by_level(i);
    dx = fabs(xend - xbegin)/(nxb * pow(2, i));
    dy = fabs(yend - ybegin)/(nyb * pow(2, i));

    it = l->begin();

    while(it != l->end()){
      ir = (*it)->get_cell_x();
      jr = (*it)->get_cell_y();
      xd = xbegin + ir * dx;
      yd = ybegin + jr * dy;

      if (xd >= 0.5 && xd < 0.75 && yd >= 0.25 && yd < 0.75){
        if(i == 0){
          it = M->split(*it);
        }
        else
          it++;
      }
      else if( xd >= 0.25 && xd < 0.5 && yd >= 0.5 && yd < 0.75){
	     it = M->split(*it);
      }
      else
	it++;
    }
  }
  */
  /* Pior Caso MLS */
  /*for(int i = 0; i < number_of_levels - 1; i++){
    l = M->get_list_cell_by_level(i);
    dx = fabs(xend - xbegin)/(nxb * pow(2, i));
    dy = fabs(yend - ybegin)/(nyb * pow(2, i));

    it = l->begin();

    while(it != l->end()){
      ir = (*it)->get_cell_x();
      jr = (*it)->get_cell_y();
      xd = xbegin + ir * dx;
      yd = ybegin + jr * dy;

      if( xd >= 0.5 && xd < 0.75 && yd >= 0.75 && yd < 1.0){
	     it = M->split(*it);
      }
      else
	it++;
    }
  } */

     /* Geração da malha adaptativa Bloco */
  for(int i = 0; i < number_of_levels - 1; i++){
    l = M->get_list_cell_by_level(i);
    dx = fabs(xend - xbegin)/(nxb * pow(2, i));
    dy = fabs(yend - ybegin)/(nyb * pow(2, i));

    it = l->begin();

    while(it != l->end()){
      xd = xbegin + (((*it)->get_cell_x()) * dx);
      yd = ybegin + (((*it)->get_cell_y()) * dy);
      if (xd >= 0.5 && xd < 0.75 && yd >= 0.3 && yd < 0.6){
        it = M->split(*it);
      }
      else
      it++;
    }

  }

  /* Enumeração e lista de vizinhas */
  ncell = M->counting_mesh_cell();
  //ncell = M->counting_mesh_cell_inverse();

  printf("%d\n", ncell);
  //M->print_mesh();
  //int ncellv = M->neighbours_all_cell();
  M->create_unstructured_mesh(&sol_u, 0);
  //M->get_hash_table()->print_information();

  cout << "Teste com matriz - PETSc - Malha adaptativa" << endl;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &args, (char *)0, help));
  PetscCall(MPI_Comm_size(PETSC_COMM_WORLD, &size));
  PetscCheck(size == 1, PETSC_COMM_WORLD, PETSC_ERR_WRONG_MPI_SIZE, "Este eh um exemplo de um unico processador!");
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-n", &ncell, NULL));
  
  /* Create right-size and solution vectors */
  PetscCall(VecCreate(PETSC_COMM_SELF, &u));
  PetscCall(VecSetSizes(u, PETSC_DECIDE, ncell));
  PetscCall(VecSetFromOptions(u));
  PetscCall(VecSet(u, 0.0));
  PetscCall(PetscObjectSetName((PetscObject)u, "Approx. Solution"));
  PetscCall(VecDuplicate(u, &rhs));
  PetscCall(PetscObjectSetName((PetscObject)rhs, "Right hand side"));
  PetscCall(VecDuplicate(rhs, &uexa));
  PetscCall(PetscObjectSetName((PetscObject)uexa, "Exact solution"));
  //PetscCall(VecDuplicate(rhs, &alpha));
  //PetscCall(PetscObjectSetName((PetscObject)alpha, "Coeficient poisson"));

   /* Create Matrix */
  PetscCall(MatCreate(PETSC_COMM_SELF, &A));
  PetscCall(MatSetSizes(A, PETSC_DECIDE, PETSC_DECIDE, ncell, ncell));
  PetscCall(MatSetFromOptions(A));
  PetscCall(MatSetUp(A));

  /* Lado direito, coeficiente, solução exata */

  for (int kl = 0; kl < number_of_levels; kl++) {
    l = M->get_list_cell_by_level(kl);
    dx = fabs(xend - xbegin) / (nxb * pow(2, kl));
    dy = fabs(yend - ybegin) / (nyb * pow(2, kl));
    dx2 = dx*dx;
    dy2 = dy*dy;

    for (list <cell *>::iterator it = l->begin(); it != l->end(); it++) {
      i = (*it)->get_cell_x();
      j = (*it)->get_cell_y();
      level = (*it)->get_cell_level();
      xd = xbegin + ((i + 0.5) * dx);
      yd = ybegin + ((j + 0.5) * dy);
      iglobal = (*it)->get_cell_index();
      // Solucao exata
      aux = (PetscScalar)(sol_u(xd, yd, 0));
      VecSetValues(uexa, 1, &iglobal, &aux, INSERT_VALUES);
      // Lado direito
      aux = (PetscScalar)(f_rhs(xd, yd));
      VecSetValues(rhs, 1, &iglobal, &aux, INSERT_VALUES);
      // Coeficient
      //aux = (PetscScalar)(c_alpha(xd, yd));
      //VecSetValues(alpha, 1, &iglobal, &aux, INSERT_VALUES);
    }
  }

  /* Matriz e alteracao do lado direito - BC */

  for (int kl = 0; kl < number_of_levels; kl++) {
    l = M->get_list_cell_by_level(kl);

    dx = fabs(xend - xbegin) / (nxb * pow(2, kl));
    dy = fabs(yend - ybegin) / (nyb * pow(2, kl));
    dx2 = dx*dx;
    dy2 = dy*dy;

    for (list <cell *>::iterator it = l->begin(); it != l->end(); it++) {
      i = (*it)->get_cell_x();
      j = (*it)->get_cell_y();
      level = (*it)->get_cell_level();
      xd = xbegin + ((i + 0.5) * dx);
      yd = ybegin + ((j + 0.5) * dy);
      iglobal = (*it)->get_cell_index();
      ppc = M->search(i, j, level);
      //cout << level << " " << i << " " << j << " " << iglobal << endl;
      if (ppc != NULL) {
        ae = c_alpha(xd + dx/2.0, yd)/dx2;
        aw = c_alpha(xd - dx/2.0, yd)/dx2;
        an = c_alpha(xd, yd + dy/2.0)/dy2;
        as = c_alpha(xd, yd - dy/2.0)/dy2;
        auxp = ae + aw + as + an;
        PetscCall(MatSetValues(A, 1, &iglobal, 1, &iglobal, &auxp, ADD_VALUES));

        // dir: 0, Right; 1, Down; 2, Left; 3, Up
        M->neighbour_dir_wp(A, rhs, ppc, 0);

        M->neighbour_dir_wp(A, rhs, ppc, 1);

        M->neighbour_dir_wp(A, rhs, ppc, 2);

        M->neighbour_dir_wp(A, rhs, ppc, 3);
      }
      else{
        cout << "There is no such cell!" << endl;
      }
    }

  }
   
  PetscCall(VecAssemblyBegin(uexa));
  PetscCall(VecAssemblyEnd(uexa));
  PetscCall(VecAssemblyBegin(rhs));
  PetscCall(VecAssemblyEnd(rhs));

   PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
   PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
   PetscCall(MatSetOption(A, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_TRUE));

   //PetscCall(MatView(A, PETSC_VIEWER_STDOUT_WORLD));
   //PetscCall(VecView(rhs, PETSC_VIEWER_STDOUT_WORLD));

   /*Set Solver linear*/

   PetscCall(KSPCreate(PETSC_COMM_SELF, &ksp));
   PetscCall(KSPSetOperators(ksp, A, A));
   PetscCall(KSPGetPC(ksp, &pc));
   PetscCall(KSPSetType(ksp, KSPGMRES));

   PetscCall(PCSetType(pc, PCILU));
   //PetscCall(KSPSetType(ksp, KSPPREONLY));
   // ILU(0)
   PetscCall(PCFactorSetLevels(pc, 0));

   PetscCall(KSPSetTolerances(ksp, 1.e-12, PETSC_DEFAULT, PETSC_DEFAULT, 10000));
   PetscCall(KSPSetFromOptions(ksp));

   /* Solver */
   PetscCall(PetscTime(&t1));
   PetscCall(KSPSolve(ksp, rhs, u));
   PetscCall(PetscTime(&t2));
   PetscPrintf(PETSC_COMM_WORLD, "Tempo de execução: %f segundos\n", t2 - t1);

   PetscCall(KSPGetSolution(ksp, &u));
   PetscCall(KSPGetRhs(ksp, &rhs));
   PetscCall(VecDuplicate(rhs, &r));
   PetscCall(KSPGetOperators(ksp, &A, NULL));
   
   PetscCall(MatMult(A, u, r));
   PetscCall(VecAXPY(r, -1.0, rhs));
   PetscCall(VecNorm(r, NORM_2, &norm));
   PetscCall(PetscPrintf(PETSC_COMM_SELF, "Residual norm %g\n", (double)norm));
   //for(i = 0; i < N*N; i++){
   //printf("%f %f\n", u[i], uexa[i]);
   //  }
   //ExportToVTK(da, u, "Resultado_MUE2.vts")
   PetscCall(VecAXPY(u, -1.0, uexa));
   PetscCall(VecNorm(u, NORM_INFINITY, &norm));
   PetscCall(PetscPrintf(PETSC_COMM_SELF, "Erro norm %g\n", (double)norm));

   PetscCall(KSPDestroy(&ksp));
  
   PetscCall(VecDestroy(&r));
   PetscCall(VecDestroy(&rhs));
   PetscCall(MatDestroy(&A));
   PetscCall(VecDestroy(&u));
   PetscCall(VecDestroy(&uexa));
   PetscFunctionReturn(PETSC_SUCCESS);
   PetscCall(PetscFinalize());

   M->create_unstructured_mesh(&sol_u, 0.0);

   return 0;
 }


