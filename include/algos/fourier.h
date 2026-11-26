//
// Created by raj on 4/22/26.
//

#ifndef QISC_FOURIER_H
#define QISC_FOURIER_H

#include "core/gate.h"
#include "core/qubit.h"


void applyQFT (qisc_circuit_t *circuit, int *target, int nq);
void applyiQFT (qisc_circuit_t *circuit, int *target, int nq);

#endif // QISC_FOURIER_H
