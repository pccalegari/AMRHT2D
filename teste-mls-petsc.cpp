#include <petscmat.h>
#include <cmath>
#include <vector>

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

PetscReal u(PetscReal x, PetscReal y){
    return (sin(2.0 * PI * x)*sin(2.0 * PI * y));
    //return exp(0.5*x)*exp(0.5*y);
}

int main(int argc, char **argv) {
    PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));

    const vector<Ponto2D> no_2d = {
        {0.1, 0.1}, {0.2, 0.5}, {0.4, 0.2},
        {0.5, 0.6}, {0.6, 0.1}, {0.3, 0.4}, {0.5, 0.3}
    };

    const vector<PetscScalar> u_val  = {u(no_2d[0].x,no_2d[0].y), u(no_2d[1].x,no_2d[1].y), u(no_2d[2].x,no_2d[2].y), u(no_2d[3].x,no_2d[3].y), u(no_2d[4].x,no_2d[4].y), u(no_2d[5].x,no_2d[5].y), u(no_2d[6].x,no_2d[6].y)};

    const PetscInt n_pontos = static_cast<PetscInt>(no_2d.size());
    const PetscInt n_base   = 6;

    const Ponto2D p_eval = {0.35, 0.33};
    const PetscReal raio   = 0.50;

    Mat A{nullptr}, Q, R;
    Vec b{nullptr}, a_coef{nullptr};
    IS  col{nullptr};
    const PetscScalar *arr;

    // 1. Criar Matriz A (Densa Sequencial) e Vetores
    PetscCall(MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, nullptr, &A));
    PetscCall(MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, nullptr, &Q));
    PetscCall(MatCreateSeqDense(PETSC_COMM_SELF, n_pontos, n_base, nullptr, &R));
    PetscCall(VecCreateSeq(PETSC_COMM_SELF, n_pontos, &b));
    PetscCall(VecCreateSeq(PETSC_COMM_SELF, n_base, &a_coef));

    // 2. Preencher a matriz A e o vetor b com a ponderação MLS
    for (PetscInt i = 0; i < n_pontos; ++i) {
        PetscReal w = sqrt(PesoGaussiano2D(no_2d[i], p_eval, raio));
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
    PetscCall(MatView(Q, PETSC_VIEWER_STDOUT_SELF));
    for(int i = 0; i < n_pontos; i++){
        for(int j = 0; j < n_base; j++){
            PetscCall(PetscPrintf(PETSC_COMM_SELF, "%10.4e ", (double)PetscRealPart(arr[j * n_pontos + i])));
        }
    }
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "\n--- Lado direito ---\n"));
    PetscCall(VecView(b, PETSC_VIEWER_STDOUT_WORLD));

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

    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "MLS (PETSc 3.21 C++) em (%.2f, %.2f) : %.4f  e erro = %.4f\n", xe, ye, u_interp, fabs(u_interp - u(xe, ye))));

    // Limpeza
    PetscCall(VecRestoreArrayRead(a_coef, &a));
    PetscCall(ISDestroy(&col));
    PetscCall(MatDestroy(&A));
    PetscCall(VecDestroy(&b));
    PetscCall(VecDestroy(&a_coef));

    PetscCall(PetscFinalize());
    return 0;
}
