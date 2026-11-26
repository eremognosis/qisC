#ifndef QISC_GROVER_H
#define QISC_GROVER_H

#include <stdbool.h>
#include <stddef.h>
#include "core/qubit.h"

typedef bool (*grover_mark_fn) (size_t state, void *user_data);

int groverrecit (int n_qubits, size_t marked_count);
int groveruniform (qisc_circuit_t *circuit);
int grover_apply_oracle (qisc_circuit_t *circuit, grover_mark_fn oracle, void *user_data);
int groverdiffuse (qisc_circuit_t *circuit);
int grover_run (qisc_circuit_t *circuit, grover_mark_fn oracle, void *user_data, int iterations);
int grover_search (qisc_circuit_t *circuit, size_t marked_state, int iterations);
int grovermlstate (const qisc_circuit_t *circuit, size_t *out_state, double *out_probability);

#endif
