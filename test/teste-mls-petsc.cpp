#include <petscmat.h>
#include <cmath>
#include <vector>
#include "test_functions.h"
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <ctime>
#include "mesh.h"

#define PI 3.1415926535897

using namespace std;

struct Ponto2D {
    PetscReal x, y;
};

// Função de Peso Gaussiana 2D
static inline PetscReal PesoGaussiano2D(Ponto2D p1, Ponto2D p2, PetscReal raio) noexcept {
    PetscReal dx = p1.x - p2.x;
    PetscReal dy = p1.y - p2.y;
    PetscReal dist = sqrt(dx * dx + dy * dy);

    if (dist >= raio) return 0.0;
    PetscReal r = dist / raio;
    return exp(-r * r);
}

// Função de inverso da distância
static inline PetscReal distancia_inversa(Ponto2D p1, Ponto2D p2, PetscReal raio) noexcept {
    PetscReal eps = 1.0e-4;
    PetscReal dx = p1.x - p2.x;
    PetscReal dy = p1.y - p2.y;
    PetscReal dist = sqrt(dx * dx + dy * dy);

    if (dist >= raio) return 0.0;
    PetscReal r = 1.0/(dist*dist + eps*eps);
    return r;
}

// Função de Peso Spline
static inline PetscReal spline_cunha(Ponto2D p1, Ponto2D p2) noexcept {
    PetscReal dx = p1.x - p2.x;
    PetscReal dy = p1.y - p2.y;
    PetscReal dist = sqrt(dx * dx + dy * dy);

    PetscReal r = 0.0;
    if (dist <= 0.5)
        r = 2.0/3.0 - 4*dist*dist + 4*dist*dist*dist;
    else if(r > 0.5 and r <= 1.0)
        r = 4.0/3.0 - 4*r + 4*r*r - (4.0/3.0)*r*r*r;
    else
        r = 0.0;
    return r;
}

int main(int argc, char **argv) {
    PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));

    int number_of_levels = 1, nxb = 4, nyb;
    int ncell, level, iv, jv, i, j;
    dominio *D;
    cell c;
    cell * ppc;
    double xbegin, ybegin, xend, yend;
    mesh *M;
    double dx, dy, xd, yd;//, dx2, dy2;
    list <cell *> *l;
    list <cell *>::iterator it, kt;

    xbegin = ybegin = 0.0;
    xend = yend = 1.0;
    nyb = nxb;
    D = new dominio(xbegin, ybegin, xend, yend);
    M = new mesh(D, number_of_levels, nxb, nyb);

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

    cout << "Teste MLS - Malha adaptativa" << endl;

    const Ponto2D p_eval = {0.7, 0.8};
    const PetscReal raio   = 1.0;
    vector<Ponto2D> no_2d; // = {{0.1, 0.1}, {0.2, 0.5}, {0.4, 0.2},{0.5, 0.6}, {0.6, 0.1}, {0.3, 0.4}};//no_2d.push_back({0.5, 0.3});
    /*Busca vizinhas */
    for(int l = 0; l < number_of_levels; l++){
        dx = fabs(xend - xbegin)/(nxb * pow(2, l));
        dy = fabs(yend - ybegin)/(nyb * pow(2, l));
        i = floor((p_eval.x - xbegin)/dx);
        j = floor((p_eval.y - ybegin)/dy);
        printf ("(%d, %d): %d)\n", i, j, l);
        cout << dx << " " << dy << " " << endl;
        cout << p_eval.x << " " << p_eval.y << " " << endl;
	    ppc = M->get_hash_table()->search (i, j, l);
	    if (ppc != NULL) {
	      //nb->insert (nb->begin(), ppc);
	      cout << "FOUND !" << endl;
	      //printf ("L.: (%d, %d): %d)\n", xl, yl, l);
	    }
	  }

    /*const vector<PetscScalar> u_val  = {sol_u(no_2d[0].x,no_2d[0].y,0.0), sol_u(no_2d[1].x,no_2d[1].y,0.0), sol_u(no_2d[2].x,no_2d[2].y,0.0), sol_u(no_2d[3].x,no_2d[3].y,0.0), sol_u(no_2d[4].x,no_2d[4].y,0.0), sol_u(no_2d[5].x,no_2d[5].y,0.0), sol_u(no_2d[6].x,no_2d[6].y,0.0)};

    const PetscInt n_pontos = static_cast<PetscInt>(no_2d.size());
    const PetscInt n_base   = 6;

    Mat A{nullptr}, Q, R;
    Vec b{nullptr}, a_coef{nullptr};
    IS  col{nullptr};
    //const PetscScalar *arr;

    // 1. Criar Matriz A (Densa Sequencial) e Vetores
    PetscCall(MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, nullptr, &A));
    PetscCall(MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, nullptr, &Q));
    PetscCall(MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, nullptr, &R));
    PetscCall(VecCreateSeq(PETSC_COMM_SELF, n_pontos, &b));
    PetscCall(VecCreateSeq(PETSC_COMM_SELF, n_base, &a_coef));

    // 2. Preencher a matriz A e o vetor b com a ponderação MLS
    for (PetscInt i = 0; i < n_pontos; ++i) {
        PetscReal w = spline_cunha(no_2d[i], p_eval);
        PetscReal x = no_2d[i].x;
        PetscReal y = no_2d[i].y;

        const vector<PetscScalar> linha_A = {
            1.0 * w,
            x * w,
            y * w,
            (x * x) * w,
            (x * y) * w,
            (y * y) * w
        };

        for (PetscInt j = 0; j < n_base; ++j) {
            PetscCall(MatSetValue(A, i, j, linha_A[j], INSERT_VALUES));
        }

        PetscScalar b_i = u_val[i] * w;
        PetscCall(VecSetValue(b, i, b_i, INSERT_VALUES));
    }

    PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
    PetscCall(VecAssemblyBegin(b));
    PetscCall(VecAssemblyEnd(b));

    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\n--- Matriz A (MLS 2D com Pesos) ---\n"));
    PetscCall(MatView(A, PETSC_VIEWER_STDOUT_WORLD));
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\n--- Lado direito ---\n"));
    PetscCall(VecView(b, PETSC_VIEWER_STDOUT_WORLD));

    // 3. Fatoração QR Nativa para Matrizes Densas (MatQRFactor)
    PetscCall(ISCreateStride(PETSC_COMM_SELF, n_base, 0, 1, &col));

    // Executa a Decomposição QR via LAPACK diretamente sobre a matriz A
    PetscCall(MatQRFactor(A, col, nullptr));

    // 4. Resolver o sistema de Mínimos Quadrados (A * a_coef = b)
    PetscCall(MatSolve(A, b, a_coef));

    //PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\n--- Matriz A (QR) ---\n"));
    //PetscCall(MatView(Q, PETSC_VIEWER_STDOUT_SELF));
    //for(int i = 0; i < n_pontos; i++){
    //    for(int j = 0; j < n_base; j++){
    //        PetscCall(PetscPrintf(PETSC_COMM_SELF, "%10.4e ", (double)PetscRealPart(arr[j * n_pontos + i])));
    //    }
    //}
    //PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\n--- Matriz A (MLS 2D com Pesos) ---\n"));
    //PetscCall(MatView(A, PETSC_VIEWER_STDOUT_WORLD));
    //PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\n--- Lado direito ---\n"));
    //PetscCall(VecView(b, PETSC_VIEWER_STDOUT_WORLD));

    // 5. Avaliação do campo u(x_eval)
    const PetscScalar *a{nullptr};
    PetscCall(VecGetArrayRead(a_coef, &a));

    PetscReal xe = p_eval.x;
    PetscReal ye = p_eval.y;

    PetscScalar u_interp = a[0]
                        +  a[1] * xe
                        +  a[2] * ye
                        +  a[3] * (xe * xe)
                        +  a[4] * (xe * ye)
                        +  a[5] * (ye * ye);

    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "MLS (PETSc 3.21 C++) em (%.2f, %.2f) : %.4f  e erro = %.4f\n", xe, ye, u_interp, fabs(u_interp - sol_u(xe, ye, 0.0))));

    // Limpeza
    PetscCall(VecRestoreArrayRead(a_coef, &a));
    PetscCall(ISDestroy(&col));
    PetscCall(MatDestroy(&A));
    PetscCall(VecDestroy(&b));
    PetscCall(VecDestroy(&a_coef));

    PetscCall(PetscFinalize());*/
    return 0;
}
