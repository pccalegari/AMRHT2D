#include "dim.h"
#include "utils.h"
#include "coord.h"
#include "wls.h"


/****************************************************************************/
/* Esta rotina aplica a matriz de rotacao de Givens nas matrizes A e Q para */
/* a decomposicao A = QR.                                                   */
/****************************************************************************/

void GIVENS ( int m, int n, int i, int k, mreal A, mreal Q, real s1, real s2 ) {
	int   j;   /* variavel auxiliar para controle de lacos  */
	real  s,t; /* variaveis auxiliares para armazenar dados */

	if (fabs(s2)+fabs(s1) > 0.0) {
		if (fabs(s2) >= fabs(s1))
			s  = sqrt(1.0+(s1/s2)*(s1/s2))*fabs(s2);
		else
			s  = sqrt(1.0+(s2/s1)*(s2/s1))*fabs(s1);
		s1 = s1/s; s2 = s2/s; 

		/* aplicando a matriz de rotacao em A */
		for (j = 1; j <= n; j++) {
			s       =  s1*A[i][j]+s2*A[k][j];
			t       = -s2*A[i][j]+s1*A[k][j];
			A[i][j] =  s; 
			A[k][j] =  t;
		}

		/* aplicando a matriz de rotacao em Q */
		for (j = 1; j <= m; j++) {
			s       =  s1*Q[i][j]+s2*Q[k][j];
			t       = -s2*Q[i][j]+s1*Q[k][j];
			Q[i][j] =  s;
			Q[k][j] =  t;
		}
	}

	return;
}



/**************************************************************************/
/* Esta rotina retorna a decomposicao QR de uma matriz A (n+1)x(n) usando */
/* o metodo de Givens. A matriz R volta em A e em Q volta a matriz Q^t da */
/* decomposicao A = QR. Esta rotina tambem calcula uma estimativa para a  */
/* condicao da matriz A.                                                  */
/**************************************************************************/

void QR ( int m, int n, mreal A, mreal Q) {
	int   i,j; /* variaveis auxiliares para controle de lacos       */

	/* inicializando Q com a identidade */
	for (i = 1; i <= m; i++) {
		for (j = 1; j <= m; j++) Q[i][j] = 0.0;
		Q[i][i] = 1.0;
	} 

	/* decomposicao QR por Givens */
	for (i = 1; i <= m-1; i++) {
		for (j = i+1; j <= m; j++) {
			/* escolha da matriz de rotacao */
			GIVENS(m,n,i,j,A,Q,A[i][i],A[j][i]);
		}
	}

	return;
}


/**************************************************************************/
/* Esta obtem a solucao de Ax = b, onde A (m)x(n) usando o metodo dos     */
/* minimos quadrados, sabendo a decomposicao QR de A armazenados em Q e A */
/**************************************************************************/

void SOLVEWEIGHTLEASTSQUARE ( int m, int n, mreal A, mreal Q, vreal x, vreal y, real eps ) {
	int   i,j; 

	for (i = 1; i <= n; i++) {
                if (fabs(A[i][i]) > eps) {
			for (j = 1, x[i] = y[i]; j < i; j++) x[i] -= A[j][i]*x[j];
			x[i] = x[i]/A[i][i];
		} else {
			x[i] = 0.0;
		}
	} 

	for (i = 1; i <= n; i++) y[i] = x[i];
	for (i = n+1; i <= m; i++) y[i] = 0.0;

	for (i = 1; i <= m; i++) 
		for (j = 1, x[i] = 0.0; j <= m; j++) 
			x[i] += Q[j][i]*y[j];
  
	return;
}


/********************************************/
/* Funcao para alocar um vetor de reais     */
/********************************************/
/* PARAMETROS DE ENTRADA: dimensao do vetor */
/* VALOR RETORNADO: ponteiro para o vetor   */
/* FUNCOES ATIVADAS: malloc()               */
/********************************************/

vreal ALLOCVREAL ( int n ) {
	int  i;   /* variavel auxiliar     */

	/* alocando o vetor */
	DECL_AND_ALLOC(real, v, n+1);
	for (i = 0; i <= n; i++) v[i] = 0.0;

	/* retornando o ponteiro */
	return (v);
}


/*********************************************************/
/* Funcao para liberar um vetor de reais                 */
/*********************************************************/
/* PARAMETROS DE ENTRADA: ponteiro para vetor e dimensao */
/* VALOR RETORNADO: ponteiro para o vetor                */
/* FUNCOES ATIVADAS: free()                             */
/*********************************************************/

vreal FREEVREAL ( int n, vreal v ) {
	/* liberando o vetor */
	free(v);

	/* retornando o ponteiro */
	return (NULL);
}


/**********************************************/
/* Funcao para alocar uma matriz de reais     */
/**********************************************/
/* PARAMETROS DE ENTRADA: dimensoes da matriz */
/* VALOR RETORNADO: ponteiro para a matriz    */
/* FUNCOES ATIVADAS: free()                  */
/**********************************************/

mreal ALLOCMREAL ( int m, int n ) {
	int   i,j; /* variaveis auxiliares   */

	/* alocando as linhas da matriz */
	DECL_AND_ALLOC(vreal, v, m+1);

	/* alocando as colunas da matriz */
	for (i = 0; i <= m; i++) {
  		ALLOC(real, v[i], n+1);
  		for (j = 0; j <= n; j++) v[i][j] = 0.0;
	}
	
	/* retornando o ponteiro */
	return (v);
}


/***********************************************************/
/* Funcao para liberar uma matriz de reais                 */
/***********************************************************/
/* PARAMETROS DE ENTRADA: ponteiro para matriz e dimensoes */
/* VALOR RETORNADO: ponteiro para matriz                   */
/* FUNCOES ATIVADAS: free()                               */
/***********************************************************/

mreal FREEMREAL ( int m, int n, mreal v ) {
	int      i;  /* variavel auxiliar */

	/* liberando as linhas da matriz */
	for (i = 0; i <= m; i++) free(v[i]);

	/* libreando a matriz */
	free(v);
	
	/* retornando o ponteiro */
	return (NULL);
}
// Combination 
int __comb ( int n, int k ) {
	int i, c;

	for (i = n, c = 1; i > n-k; i--) c *= i;
	for (i = 1; i <= k; i++)  c /= i;
 
	return c;
}


// Minimal number of points for dimension n and order ord
int number_of_points (int ord )
{
	int i, npts_min;

	npts_min = 1;
	for (i = 1; i <= ord; i++) npts_min += __comb(DIM+i-1,i);

	return npts_min;
}


// Assembly matrix line for a dimension DIM point x and order ord
void __assembly_pts_matrix ( int ord, int m, vreal a, Point x ) {
	int  k, i1, i2, i3, i4;

	k    = 1;

	if (ord >= 0) {
		a[k] = 1; 
		k++;
		if (k > m) return;
	}
 
	if (ord >= 1) {
		for (i1 = 0; i1 < DIM; i1++) {
			a[k] = x[i1]; 
			k++;
			if (k > m) return;
		}
	}

	if (ord >= 2) {
		for (i1 = 0; i1 < DIM; i1++) {
			for (i2 = i1; i2 < DIM; i2++) {
				a[k] = x[i1]*x[i2]; 
				k++;
				if (k > m) return;
			}
		}
	}

	if (ord >= 3) {
		for (i1 = 0; i1 < DIM; i1++) {
			for (i2 = i1; i2 < DIM; i2++) {
				for (i3 = i2; i3 < DIM; i3++) {
					a[k] = x[i1]*x[i2]*x[i3]; 
					k++;
					if (k > m) return;
				}
			}
		}
	}
  
	if (ord >= 4) {
		for (i1 = 0; i1 < DIM; i1++) {
			for (i2 = i1; i2 < DIM; i2++) {
				for (i3 = i2; i3 < DIM; i3++) {
					for (i4 = i3; i4 < DIM; i4++) {
						a[k] = x[i1]*x[i2]*x[i3]*x[i4]; 
						k++;
						if (k > m) return;
					}
				}
			}
		}
	}
  
	return;
}

wls_interpolator * wls_create(int ord, int maxnumpts) {
	DECL_AND_ALLOC(wls_interpolator, wls, 1);
	wls->numpoly = number_of_points(ord);
	wls->maxnumpts = maxnumpts;
	wls->ord = ord;
	int n = wls->numpoly;
	int m = wls->maxnumpts;

	wls->A = (mreal) ALLOCMREAL(m,n);
	wls->Q = (mreal) ALLOCMREAL(m,m);
	wls->b = (vreal) ALLOCVREAL(m);
	wls->w = (vreal) ALLOCVREAL(m);
	return wls;
}

void wls_set_points(wls_interpolator *wls, int numpts, Point pts[]) {
        for (int i = 0; i < numpts; i++) {
		__assembly_pts_matrix(wls->ord,numpts,wls->A[i+1],pts[i]);
	}
	QR(numpts,wls->numpoly,wls->A,wls->Q);
}

void wls_calc(wls_interpolator *wls, Point x, int numpts, real w[]) {
	__assembly_pts_matrix(wls->ord,numpts,wls->b,x);
	SOLVEWEIGHTLEASTSQUARE(numpts,wls->numpoly,wls->A,wls->Q,wls->w,wls->b,EPSMACH); 
	for (int i = 0; i < numpts; i++) {
		w[i] = wls->w[i+1];
	}
}

void wls_set_points_and_calc(wls_interpolator *wls, int numpts, Point pts[], Point x, real w[]) {
	wls_set_points(wls, numpts, pts);
	wls_calc(wls, x, numpts, w);
}

void wls_destroy(wls_interpolator *wls) {
	int n = wls->numpoly;
	int m = wls->maxnumpts;

        FREEMREAL(m,n,wls->A); 
        FREEMREAL(m,m,wls->Q); 
        FREEVREAL(m,wls->b); 
        FREEVREAL(m,wls->w); 
	free(wls);
}

