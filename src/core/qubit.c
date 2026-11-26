//
// Created by raj on 4/20/26.
//
#include "core/qubit.h"
#include <complex.h>
#include <stdlib.h>
#include <string.h>
#include "core/error.h"
qisc_circuit_t *createcirc (int n) {
    clearerror ();

    if (n < 1 || n > 30) {
        setlasterror ("ERRQBT001: n must be in 1 to 30, got %d\n",
                      n); /// idk hoiw i will implentb error, lkets see later
        return NULL;
    }

    qisc_circuit_t *circuit = calloc (1, sizeof (qisc_circuit_t));

    if (!circuit) {
        setlasterror ("ERRQBT002: Memory Allocation Failed\n");
        return NULL;
    }

    circuit->n          = n;
    circuit->dim        = ((size_t) 1U) << n;
    circuit->state_amps = (double complex *) calloc (circuit->dim, sizeof (double complex));

    if (!circuit->state_amps) {
        free (circuit);
        setlasterror ("ERRQBT003: Memory Allocation Failed for the state amplitudes\n");
        return NULL;
    }

    circuit->state_amps[0] = 1.00 + 0.00 * I;

    return circuit;
}


void destroycirc (qisc_circuit_t *circuit) {
    if (!circuit) return;
    free (circuit->state_amps);
    free (circuit);
}


int resetcirc (qisc_circuit_t *circuit) {
    if (!circuit || !circuit->state_amps) {
        setlasterror ("ERRQBT004: RESET CIRCUIT FAILED. NULL CIRCUIT");
        return -1;
    }

    memset (circuit->state_amps, 0, circuit->dim * sizeof (double complex));
    return 0;
}


int statevec (const qisc_circuit_t *circuit, qisc_complex_t *out_state, size_t out_len) {
    if (!circuit || !circuit->state_amps || !out_state) {
        setlasterror ("ERRQBT005:");
        return -1;
    }
    if (out_len < circuit->dim) {
        setlasterror ("ERRQBT006: STATEVECTOR EXPOPT BUFFER TOO SMALL. NEEDED %zu, got %zu", circuit->dim, out_len);
        return -1;
    }

    for (size_t i = 0; i < circuit->dim; i++)
        out_state[i].real = creal (circuit->state_amps[i]), out_state[i].imag = cimag (circuit->state_amps[i]);
    return 0;
}
