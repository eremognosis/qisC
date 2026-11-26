//
// Created by raj on 4/20/26.
//

#ifndef QISC_GATE_H
#define QISC_GATE_H
#include <complex.h>
#include <stdbool.h>
#include <stddef.h>
#include "core/qubit.h"


typedef struct {
        int n;
        size_t dim;
        double complex *data; /// flattenned
} qisc_gate_t;


qisc_gate_t *createGate (int n); //// oresents to I
void destroyGate (qisc_gate_t *gate);
int setGate (qisc_gate_t *gate, const double complex *data);
int setGateTrusted (qisc_gate_t *gate, const double complex *data);
int applygate (const qisc_gate_t *gate, qisc_circuit_t *circuit, const int *target_qubits); /// wtf
bool checkunitary (const qisc_gate_t *gate, double epsilon);
int makeunitary (qisc_gate_t *gate);
qisc_gate_t *gatedagger (qisc_gate_t *gate);

#endif // QISC_GATE_H
