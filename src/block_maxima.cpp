#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <R_ext/Visibility.h>
#include <climits>
#include <cmath>

namespace {

void integer_maxima(const int* values, int* maxima, R_xlen_t blocks, R_xlen_t size) {
    for (R_xlen_t i = 0; i < blocks; ++i) {
        if (i % 16384 == 0) R_CheckUserInterrupt();
        const int* block = values + i * size;
        int maximum = block[0];
        for (R_xlen_t j = 1; j < size && maximum != NA_INTEGER; ++j) {
            const int value = block[j];
            if (value == NA_INTEGER || value > maximum) maximum = value;
        }
        maxima[i] = maximum;
    }
}

void real_maxima(const double* values, double* maxima, R_xlen_t blocks, R_xlen_t size) {
    for (R_xlen_t i = 0; i < blocks; ++i) {
        if (i % 16384 == 0) R_CheckUserInterrupt();
        const double* block = values + i * size;
        double maximum = block[0];
        if (!R_IsNA(maximum)) {
            for (R_xlen_t j = 1; j < size; ++j) {
                const double value = block[j];
                if (ISNAN(value)) {
                    maximum = value;
                    if (R_IsNA(value)) break;
                } else if (value > maximum) {
                    maximum = value;
                }
            }
        }
        maxima[i] = maximum;
    }
}

R_xlen_t checked_block_size(SEXP block_size, R_xlen_t length) {
    const double input_size = Rf_asReal(block_size);
    if (!R_FINITE(input_size) || input_size < 1 || input_size > length) {
        Rf_error("Invalid block length.");
    }
    const R_xlen_t size = static_cast<R_xlen_t>(input_size);
    if (size != input_size || length % size != 0) {
        Rf_error("The length of x must be a multiple of the block length.");
    }
    return size;
}

SEXP block_maxima(SEXP x, SEXP block_size) {
    const int type = TYPEOF(x);
    if (type != INTSXP && type != REALSXP) {
        Rf_error("x must be an integer or double vector.");
    }
    const R_xlen_t length = XLENGTH(x);
    const R_xlen_t size = checked_block_size(block_size, length);
    const R_xlen_t blocks = length / size;
    SEXP result = PROTECT(Rf_allocVector(type, blocks));
    if (type == INTSXP) {
        integer_maxima(INTEGER(x), INTEGER(result), blocks, size);
    } else {
        real_maxima(REAL(x), REAL(result), blocks, size);
    }
    UNPROTECT(1);
    return result;
}

SEXP ar1_block_maxima(SEXP noise, SEXP block_size, SEXP correlation) {
    if (TYPEOF(noise) != REALSXP) Rf_error("Expected double innovations.");
    const double rho = Rf_asReal(correlation);
    if (!R_FINITE(rho) || std::abs(rho) > 1) Rf_error("Invalid AR(1) correlation.");
    const double scale = std::sqrt((1 - rho) * (1 + rho));
    const R_xlen_t length = XLENGTH(noise);
    const R_xlen_t size = checked_block_size(block_size, length);
    const R_xlen_t blocks = length / size;
    SEXP result = PROTECT(Rf_allocVector(REALSXP, blocks));
    const double* innovations = REAL(noise);
    double* maxima = REAL(result);
    for (R_xlen_t i = 0; i < blocks; ++i) {
        if (i % 16384 == 0) R_CheckUserInterrupt();
        const double* block = innovations + i * size;
        // The first observation has the stationary N(0, 1) marginal.
        double value = block[0];
        double maximum = value;
        for (R_xlen_t j = 1; j < size; ++j) {
            value = rho * value + scale * block[j];
            if (value > maximum) maximum = value;
        }
        maxima[i] = maximum;
    }
    UNPROTECT(1);
    return result;
}

SEXP ar1_exceedance_counts(SEXP noise, SEXP block_size, SEXP correlation, SEXP levels) {
    if (TYPEOF(noise) != REALSXP || TYPEOF(levels) != REALSXP) {
        Rf_error("Expected double innovations and thresholds.");
    }
    const double rho = Rf_asReal(correlation);
    if (!R_FINITE(rho) || std::abs(rho) > 1) Rf_error("Invalid AR(1) correlation.");
    const double scale = std::sqrt((1 - rho) * (1 + rho));
    const R_xlen_t length = XLENGTH(noise);
    const R_xlen_t size = checked_block_size(block_size, length);
    const R_xlen_t blocks = length / size;
    const R_xlen_t thresholds = XLENGTH(levels);
    if (blocks > INT_MAX || thresholds > INT_MAX || size > INT_MAX) {
        Rf_error("The count simulation batch is too large.");
    }
    SEXP result = PROTECT(Rf_allocMatrix(INTSXP, static_cast<int>(blocks),
                                         static_cast<int>(thresholds)));
    const double* innovations = REAL(noise);
    const double* threshold = REAL(levels);
    int* counts = INTEGER(result);
    for (R_xlen_t i = 0; i < blocks; ++i) {
        if (i % 16384 == 0) R_CheckUserInterrupt();
        const double* block = innovations + i * size;
        double value = block[0];
        for (R_xlen_t q = 0; q < thresholds; ++q) counts[i + q * blocks] = value > threshold[q];
        for (R_xlen_t j = 1; j < size; ++j) {
            value = rho * value + scale * block[j];
            for (R_xlen_t q = 0; q < thresholds && value > threshold[q]; ++q) {
                ++counts[i + q * blocks];
            }
        }
    }
    UNPROTECT(1);
    return result;
}

const R_CallMethodDef call_methods[] = {
    {"block_maxima", reinterpret_cast<DL_FUNC>(&block_maxima), 2},
    {"ar1_block_maxima", reinterpret_cast<DL_FUNC>(&ar1_block_maxima), 3},
    {"ar1_exceedance_counts", reinterpret_cast<DL_FUNC>(&ar1_exceedance_counts), 4},
    {NULL, NULL, 0}
};

} // namespace

extern "C" void attribute_visible R_init_bBextremes(DllInfo* dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
