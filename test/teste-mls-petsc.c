C

#include <petscmat.h>
#include <math.h>

// Função de Peso Gaussiana para o MLS
PetscScalar PesoGaussiano(PetscReal dist, PetscReal raio) {
    if (dist >= raio) return 0.0;
    PetscReal r = dist / raio;
    return exp(-r * r);
}

int main(int argc, char **argv) {
    PetscErrorCode ierr;
    PetscInt       n_pontos = 5; // Nós no domínio de suporte
    PetscInt       n_base = 3;   // Base polinomial 1D: [1, x, x^2]

    // Coordenadas dos nós vizinhos e valores conhecidos u_i
    PetscReal   x_no[5] = {0.1, 0.2, 0.4, 0.5, 0.6};
    PetscScalar u_val[5] = {1.0, 1.2, 1.9, 2.1, 2.5};

    // Ponto de avaliação x_eval e raio de suporte
    PetscReal x_eval = 0.35;
    PetscReal raio = 0.30;

    ierr = PetscInitialize(&argc, &argv, NULL, NULL); if (ierr) return ierr;

    Mat A, Factor;
    Vec b, a_coef;
    IS  row, col;

    // 1. Criar Matriz A (P * W) e Vetor b (W * u)
    ierr = MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, NULL, &A); CHKERRA(ierr);
    ierr = VecCreateSeq(PETSC_COMM_SELF, n_pontos, &b); CHKERRA(ierr);
    ierr = VecCreateSeq(PETSC_COMM_SELF, n_base, &a_coef); CHKERRA(ierr);

    // 2. Montar a matriz ponderada do MLS
    for (PetscInt i = 0; i < n_pontos; i++) {
        PetscReal dist = fabs(x_no[i] - x_eval);
        PetscReal w = sqrt(PesoGaussiano(dist, raio)); // Raiz do peso para sistema ponderado

        // P_i * sqrt(w_i) -> Base polinomial [1, x, x^2]
        PetscScalar linha_A[3] = {
            1.0 * w,
            x_no[i] * w,
            (x_no[i] * x_no[i]) * w
        };

        for (PetscInt j = 0; j < n_base; j++) {
            ierr = MatSetValue(A, i, j, linha_A[j], INSERT_VALUES); CHKERRA(ierr);
        }

        PetscScalar b_i = u_val[i] * w;
        ierr = VecSetValue(b, i, b_i, INSERT_VALUES); CHKERRA(ierr);
    }

    ierr = MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY); CHKERRA(ierr);
    ierr = MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY); CHKERRA(ierr);
    ierr = VecAssemblyBegin(b); CHKERRA(ierr);
    ierr = VecAssemblyEnd(b); CHKERRA(ierr);

    // 3. Fatoração QR para resolver o problema de mínimos quadrados
    ierr = MatGetFactor(A, MATSOLVERPETSC, MAT_FACTOR_QR, &Factor); CHKERRA(ierr);
    ierr = ISCreateStride(PETSC_COMM_SELF, n_pontos, 0, 1, &row); CHKERRA(ierr);
    ierr = ISCreateStride(PETSC_COMM_SELF, n_base, 0, 1, &col); CHKERRA(ierr);

    ierr = MatLUFactorSymbolic(Factor, A, row, col, NULL); CHKERRA(ierr);
    ierr = MatLUFactorNumeric(Factor, A, NULL); CHKERRA(ierr);

    // Solve QR: A * a = b -> Resolve para os coeficientes a_coef
    ierr = MatSolve(Factor, b, a_coef); CHKERRA(ierr);

    // 4. Avaliar o polinômio aproximado u(x_eval) = p(x_eval)^T * a
    const PetscScalar *a;
    ierr = VecGetArrayRead(a_coef, &a); CHKERRA(ierr);

    PetscScalar u_interp = a[0] + a[1] * x_eval + a[2] * (x_eval * x_eval);

    ierr = PetscPrintf(PETSC_COMM_WORLD, "Valor interpolado via MLS em x = %.2f: %.4f\n", x_eval, u_interp); CHKERRA(ierr);

    // Desalocação
    ierr = VecRestoreArrayRead(a_coef, &a); CHKERRA(ierr);
    ierr = ISDestroy(&row); CHKERRA(ierr);
    ierr = ISDestroy(&col); CHKERRA(ierr);
    ierr = MatDestroy(&Factor); CHKERRA(ierr);
    ierr = MatDestroy(&A); CHKERRA(ierr);
    ierr = VecDestroy(&b); CHKERRA(ierr);
    ierr = VecDestroy(&a_coef); CHKERRA(ierr);

    return PetscFinalize();
}
