//
// Created by raj on 4/20/26.
//

#ifndef QISC_GATELIB_H
#define QISC_GATELIB_H

#include "core/gate.h"

/**
 * SINGLE QUBIT STATIC GATES
 */
qisc_gate_t *CREATE_PAULI_X (void); // Not-gate/Bit-flip
qisc_gate_t *CREATE_PAULI_Y (void);
qisc_gate_t *CREATE_PAULI_Z (void);  // Phase-flip
qisc_gate_t *CREATE_HADAMARD (void); // Superposition creator
qisc_gate_t *CREATE_IDENTITY (void); // The "Do Nothing" gate (actually useful for padding)
qisc_gate_t *CREATE_S (void);        // Phase gate (sqrt of Z)
qisc_gate_t *CREATE_S_DAGGER (void); // Inverse Phase gate
qisc_gate_t *CREATE_T (void);        // pi/8 gate
qisc_gate_t *CREATE_T_DAGGER (void); // Inverse pi/8 gate

/**
 * SINGLE QUBIT PARAMETRIC GATES
 * These require an angle (double theta)
 */
qisc_gate_t *CREATE_RX (double theta);
qisc_gate_t *CREATE_RY (double theta);
qisc_gate_t *CREATE_RZ (double theta);
qisc_gate_t *CREATE_PHASE (double phi);

/**
 * UNIVERSAL U-GATES (IBM Q Style)
 */
qisc_gate_t *CREATE_U1 (double lambda);
qisc_gate_t *CREATE_U2 (double phi, double lambda);
qisc_gate_t *CREATE_U3 (double theta, double phi, double lambda);

/**
 * TWO-QUBIT GATES
 */
qisc_gate_t *CREATE_CNOT (void); // Controlled-NOT (CX)
qisc_gate_t *CREATE_CZ (void);   // Controlled-Z
qisc_gate_t *CREATE_CPHASE (double theta);
qisc_gate_t *CREATE_SWAP (void);  // Qubit swap
qisc_gate_t *CREATE_ISWAP (void); // Imaginary swap
qisc_gate_t *CREATE_XX (void);    // Ising coupling gate
qisc_gate_t *CREATE_YY (void);
qisc_gate_t *CREATE_ZZ (void);

/**
 * THREE-QUBIT GATES
 */
qisc_gate_t *CREATE_TOFFOLI (void); // CCNOT (Universal for classical logic)
qisc_gate_t *CREATE_FREDKIN (void); // Controlled-SWAP


#endif // QISC_GATELIB_H
