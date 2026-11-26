#ifndef QSIM_QUBIT_H
#define QSIM_QUBIT_H

#include <complex.h>
#include <stddef.h>

typedef struct {
        double real;
        double imag;
} qisc_complex_t; /// complex

typedef struct {
        int n;
        size_t dim;
        double complex *state_amps;
} qisc_circuit_t;

qisc_circuit_t *createcirc (int n);
void destroycirc (qisc_circuit_t *circuit);
int resetcirc (qisc_circuit_t *circuit);
int statevec (const qisc_circuit_t *circuit, qisc_complex_t *out_state, size_t out_len);

#endif
