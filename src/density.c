
#include <R.h>
#include <Rinternals.h>

SEXP
grenander_density_naive(SEXP sx,
			SEXP concave)
{
    SEXP ans;
    double 
        *tx, slope, maxSlope,
        *x = NUMERIC_POINTER(sx);

    int 
        j, whichMaxSlope,
        count, *ty,
        conc = INTEGER_VALUE(concave),
        len = GET_LENGTH(sx);

    /*
      points are (0, 0), (x_1, 1/n), ..., (x_n, n/n)

      Final ans is a subset of these points.  We'll use scratch space
      tx, ty to calculate these one at a time -- given current point,
      the next one can be determined by the one on the right with
      maximum slope from the current point (or if convex, the one with
      minimum slope).

    */

    tx = Calloc(len + 1, double);
    ty = Calloc(len + 1, int);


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


    ans = PROTECT(NEW_LIST(2));
    SET_VECTOR_ELT(ans, 0, NEW_NUMERIC(count + 1));
    SET_VECTOR_ELT(ans, 1, NEW_NUMERIC(count + 1));

    for (j = 0; j <= count; j++) {
        NUMERIC_POINTER(VECTOR_ELT(ans, 0))[j] = tx[j];
        NUMERIC_POINTER(VECTOR_ELT(ans, 1))[j] = (1.0 + ty[j]) / len;
    }

    Free(tx);
    Free(ty);

    UNPROTECT(1);
    return ans;
}








