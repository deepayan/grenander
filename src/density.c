
#define R_NO_REMAP

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP
grenander_density_naive(SEXP sx,
			SEXP concave)
{
    SEXP ans;
    double
        *tx, slope, maxSlope, *ax, *ay;
    const double
        *x = REAL_RO(sx);

    int
        j, whichMaxSlope,
        count, *ty,
        conc = Rf_asInteger(concave),
        len = Rf_length(sx);

    /*
      points are (0, 0), (x_1, 1/n), ..., (x_n, n/n)

      Final ans is a subset of these points.  We'll use scratch space
      tx, ty to calculate these one at a time -- given current point,
      the next one can be determined by the one on the right with
      maximum slope from the current point (or if convex, the one with
      minimum slope).

    */

    tx = R_Calloc(len + 1, double);
    ty = R_Calloc(len + 1, int);


    count = 0;
    tx[count] = 0.0;
    ty[count] = -1;

    if (conc)
        while (ty[count] < len - 1) {

            whichMaxSlope = -1;
            maxSlope = 0.0;

            for (j = ty[count] + 1; j < len; j++) {
                slope = (j - ty[count]) / (x[j] - tx[count]);
                if ( slope > maxSlope ) {
                    maxSlope = slope;
                    whichMaxSlope = j;
                }
            }

            count++;
            tx[count] = x[whichMaxSlope];
            ty[count] = whichMaxSlope;
        }
    else
        while (ty[count] < len - 1) {

            whichMaxSlope = -1;
            maxSlope = R_PosInf;

            for (j = ty[count] + 1; j < len; j++) {
                slope = (j - ty[count]) / (x[j] - tx[count]);
                if ( slope < maxSlope ) {
                    maxSlope = slope;
                    whichMaxSlope = j;
                }
            }

            count++;
            tx[count] = x[whichMaxSlope];
            ty[count] = whichMaxSlope;
        }


    ans = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(ans, 0, Rf_allocVector(REALSXP, count + 1));
    SET_VECTOR_ELT(ans, 1, Rf_allocVector(REALSXP, count + 1));

    ax = REAL(VECTOR_ELT(ans, 0));
    ay = REAL(VECTOR_ELT(ans, 1));
    for (j = 0; j <= count; j++) {
        ax[j] = tx[j];
        ay[j] = (1.0 + ty[j]) / len;
    }

    R_Free(tx);
    R_Free(ty);

    UNPROTECT(1);
    return ans;
}

SEXP
grenander_density_pava(SEXP sx,
                       SEXP concave)
{
    SEXP ans;
    double
        *tx, *ax, *ay,
        dx1, dy1, dx2, dy2;
    const double
        *x = REAL_RO(sx);

    int
        j, count, *ty,
        conc = Rf_asInteger(concave),
        len = Rf_length(sx);

    /*
      Points are (0, 0), (x_1, 1/n), ..., (x_n, n/n), represented with
      y-index ty = -1, 0, ..., n - 1 so y = (1 + ty) / n.

      Maintain a stack of hull vertices (equivalently, pooled blocks
      whose slopes are the average densities over each block). Each new
      point is pushed onto the stack and merged with preceding blocks
      whenever adjacent slopes violate monotonicity:
        - concave (LCM, non-increasing density): pool while slope1 <= slope2
        - convex  (GCM, non-decreasing density): pool while slope1 >= slope2
      Using cross-products (dy1 * dx2 vs dy2 * dx1) avoids division by zero
      when there are tied x values.
    */

    tx = R_Calloc(len + 1, double);
    ty = R_Calloc(len + 1, int);

    count = 0;
    tx[0] = 0.0;
    ty[0] = -1;

    if (conc) {
        for (j = 0; j < len; j++) {
            count++;
            tx[count] = x[j];
            ty[count] = j;

            while (count >= 2) {
                dx1 = tx[count - 1] - tx[count - 2];
                dy1 = (double) (ty[count - 1] - ty[count - 2]);
                dx2 = tx[count] - tx[count - 1];
                dy2 = (double) (ty[count] - ty[count - 1]);
                if (dy1 * dx2 <= dy2 * dx1) {
                    tx[count - 1] = tx[count];
                    ty[count - 1] = ty[count];
                    count--;
                } else {
                    break;
                }
            }
        }
    } else {
        for (j = 0; j < len; j++) {
            count++;
            tx[count] = x[j];
            ty[count] = j;

            while (count >= 2) {
                dx1 = tx[count - 1] - tx[count - 2];
                dy1 = (double) (ty[count - 1] - ty[count - 2]);
                dx2 = tx[count] - tx[count - 1];
                dy2 = (double) (ty[count] - ty[count - 1]);
                if (dy1 * dx2 >= dy2 * dx1) {
                    tx[count - 1] = tx[count];
                    ty[count - 1] = ty[count];
                    count--;
                } else {
                    break;
                }
            }
        }
    }

    ans = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(ans, 0, Rf_allocVector(REALSXP, count + 1));
    SET_VECTOR_ELT(ans, 1, Rf_allocVector(REALSXP, count + 1));

    ax = REAL(VECTOR_ELT(ans, 0));
    ay = REAL(VECTOR_ELT(ans, 1));
    for (j = 0; j <= count; j++) {
        ax[j] = tx[j];
        ay[j] = (1.0 + ty[j]) / len;
    }

    R_Free(tx);
    R_Free(ty);

    UNPROTECT(1);
    return ans;
}

static const R_CallMethodDef CallEntries[] = {
    {"grenander_density_naive", (DL_FUNC) &grenander_density_naive, 2},
    {"grenander_density_pava",  (DL_FUNC) &grenander_density_pava,  2},
    {NULL, NULL, 0}
};

void
R_init_grenander(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}








