#include "algos/fourier.h"
#include "qisc.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures;

#define CHECK(condition)                                                                                               \
    do {                                                                                                               \
        if (!(condition)) {                                                                                            \
            fprintf (stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);                                           \
            failures++;                                                                                                \
            return;                                                                                                    \
        }                                                                                                              \
    } while (0)

#define CHECK_NEAR(actual, expected, tolerance) CHECK (fabs ((actual) - (expected)) <= (tolerance))
#define CHECK_COMPLEX(actual, expected, tolerance) CHECK (cabs ((actual) - (expected)) <= (tolerance))

static bool always_marked (size_t state, void *user_data) {
    size_t marked = *(size_t *) user_data;
    return state == marked;
}

static bool even_states (size_t state, void *user_data) {
    (void) user_data;
    return state % 2 == 0;
}

static void test_circuit_api (void) {
    CHECK (createcirc (-1) == NULL);
    CHECK (createcirc (0) == NULL);
    CHECK (createcirc (31) == NULL);

    qisc_circuit_t *circuit = createcirc (3);
    CHECK (circuit != NULL);
    CHECK (circuit->n == 3);
    CHECK (circuit->dim == 8);
    CHECK_COMPLEX (circuit->state_amps[0], 1.0, 1e-12);
    for (size_t i = 1; i < circuit->dim; i++) CHECK_COMPLEX (circuit->state_amps[i], 0.0, 1e-12);

    qisc_complex_t state[8];
    CHECK (statevec (circuit, state, 8) == 0);
    CHECK_NEAR (state[0].real, 1.0, 1e-12);
    CHECK_NEAR (state[0].imag, 0.0, 1e-12);
    CHECK (statevec (circuit, state, 7) == -1);
    CHECK (getlasterror ()[0] != '\0');

    circuit->state_amps[5] = 0.5 + 0.5 * I;
    CHECK (resetcirc (circuit) == 0);
    for (size_t i = 0; i < circuit->dim; i++) CHECK_COMPLEX (circuit->state_amps[i], 0.0, 1e-12);
    destroycirc (circuit);
    destroycirc (NULL);
}

static void test_gate_creation_and_validation (void) {
    CHECK (createGate (0) == NULL);
    qisc_gate_t *gate = createGate (2);
    CHECK (gate != NULL);
    CHECK (gate->n == 2);
    CHECK (gate->dim == 4);
    for (size_t row = 0; row < 4; row++)
        for (size_t col = 0; col < 4; col++) CHECK_COMPLEX (gate->data[row * 4 + col], row == col ? 1.0 : 0.0, 1e-12);
    CHECK (checkunitary (gate, 1e-10));
    CHECK (!checkunitary (gate, -1.0));

    double complex invalid[16] = {0};
    CHECK (setGate (gate, invalid) == -1);
    CHECK (checkunitary (gate, 1e-10));
    CHECK (setGate (gate, NULL) == -1);
    CHECK (setGate (NULL, invalid) == -1);

    double complex nonunitary[16] = {0};
    nonunitary[0]                 = 2.0;
    nonunitary[5]                 = 1.0;
    nonunitary[10]                = 1.0;
    nonunitary[15]                = 1.0;
    CHECK (setGateTrusted (gate, nonunitary) == 0);
    CHECK (!checkunitary (gate, 1e-10));
    CHECK (makeunitary (gate) == 0);
    CHECK (checkunitary (gate, 1e-10));

    qisc_gate_t *dagger = gatedagger (gate);
    CHECK (dagger != NULL);
    CHECK (checkunitary (dagger, 1e-10));
    CHECK_COMPLEX (dagger->data[0], conj (gate->data[0]), 1e-12);
    destroyGate (dagger);
    destroyGate (gate);
}

static void test_single_qubit_gate_library (void) {
    qisc_gate_t *(*factories[]) (void) = {CREATE_PAULI_X,  CREATE_PAULI_Y,  CREATE_PAULI_Z,
                                          CREATE_HADAMARD, CREATE_IDENTITY, CREATE_S,
                                          CREATE_S_DAGGER, CREATE_T,        CREATE_T_DAGGER};
    for (size_t i = 0; i < sizeof (factories) / sizeof (factories[0]); i++) {
        qisc_gate_t *gate = factories[i]();
        CHECK (gate != NULL);
        CHECK (gate->n == 1);
        CHECK (checkunitary (gate, 1e-10));
        destroyGate (gate);
    }

    qisc_gate_t *rotations[] = {CREATE_RX (0.73),
                                CREATE_RY (0.73),
                                CREATE_RZ (0.73),
                                CREATE_PHASE (0.73),
                                CREATE_U1 (0.73),
                                CREATE_U2 (0.31, -0.47),
                                CREATE_U3 (0.73, 0.31, -0.47)};
    for (size_t i = 0; i < sizeof (rotations) / sizeof (rotations[0]); i++) {
        CHECK (rotations[i] != NULL);
        CHECK (checkunitary (rotations[i], 1e-10));
        destroyGate (rotations[i]);
    }

    double pi            = acos (-1.0);
    qisc_gate_t *s_gate  = CREATE_S ();
    qisc_gate_t *t_gate  = CREATE_T ();
    qisc_gate_t *rx_gate = CREATE_RX (pi);
    CHECK_COMPLEX (s_gate->data[3], I, 1e-12);
    CHECK_COMPLEX (t_gate->data[3], cos (pi / 4.0) + I * sin (pi / 4.0), 1e-12);
    CHECK_COMPLEX (rx_gate->data[1], -I, 1e-12);
    destroyGate (s_gate);
    destroyGate (t_gate);
    destroyGate (rx_gate);

    qisc_gate_t *gate       = CREATE_PAULI_X ();
    qisc_circuit_t *circuit = createcirc (1);
    int target              = 0;
    CHECK (applygate (gate, circuit, &target) == 0);
    CHECK_COMPLEX (circuit->state_amps[0], 0.0, 1e-12);
    CHECK_COMPLEX (circuit->state_amps[1], 1.0, 1e-12);
    destroyGate (gate);

    gate = CREATE_PAULI_Y ();
    CHECK (applygate (gate, circuit, &target) == 0);
    CHECK_COMPLEX (circuit->state_amps[0], -I, 1e-12);
    CHECK_COMPLEX (circuit->state_amps[1], 0.0, 1e-12);
    destroyGate (gate);

    gate = CREATE_PAULI_Z ();
    CHECK (applygate (gate, circuit, &target) == 0);
    CHECK_COMPLEX (circuit->state_amps[0], -I, 1e-12);
    destroyGate (gate);

    CHECK (resetcirc (circuit) == 0);
    circuit->state_amps[0] = 1.0;
    gate                   = CREATE_HADAMARD ();
    CHECK (applygate (gate, circuit, &target) == 0);
    CHECK_COMPLEX (circuit->state_amps[0], 1.0 / sqrt (2.0), 1e-12);
    CHECK_COMPLEX (circuit->state_amps[1], 1.0 / sqrt (2.0), 1e-12);
    destroyGate (gate);
    destroycirc (circuit);
}

static void test_multi_qubit_gate_library (void) {
    qisc_gate_t *(*factories[]) (void) = {CREATE_CNOT, CREATE_CZ, CREATE_SWAP, CREATE_ISWAP,
                                          CREATE_XX,   CREATE_YY, CREATE_ZZ};
    for (size_t i = 0; i < sizeof (factories) / sizeof (factories[0]); i++) {
        qisc_gate_t *gate = factories[i]();
        CHECK (gate != NULL);
        CHECK (gate->n == 2);
        CHECK (checkunitary (gate, 1e-10));
        destroyGate (gate);
    }

    qisc_gate_t *phase = CREATE_CPHASE (0.91);
    CHECK (phase != NULL);
    CHECK (checkunitary (phase, 1e-10));
    CHECK_COMPLEX (phase->data[15], cos (0.91) + I * sin (0.91), 1e-12);
    destroyGate (phase);

    qisc_circuit_t *circuit = createcirc (2);
    qisc_gate_t *gate       = CREATE_CNOT ();
    int targets[2]          = {0, 1};
    circuit->state_amps[0]  = 0.0;
    circuit->state_amps[1]  = 1.0;
    CHECK (applygate (gate, circuit, targets) == 0);
    CHECK_COMPLEX (circuit->state_amps[3], 1.0, 1e-12);
    CHECK_COMPLEX (circuit->state_amps[1], 0.0, 1e-12);
    destroyGate (gate);

    CHECK (resetcirc (circuit) == 0);
    circuit->state_amps[1] = 1.0;
    gate                   = CREATE_SWAP ();
    CHECK (applygate (gate, circuit, targets) == 0);
    CHECK_COMPLEX (circuit->state_amps[2], 1.0, 1e-12);
    destroyGate (gate);
    destroycirc (circuit);
}

static void test_three_qubit_gate_library (void) {
    qisc_gate_t *(*factories[]) (void) = {CREATE_TOFFOLI, CREATE_FREDKIN};
    for (size_t i = 0; i < sizeof (factories) / sizeof (factories[0]); i++) {
        qisc_gate_t *gate = factories[i]();
        CHECK (gate != NULL);
        CHECK (gate->n == 3);
        CHECK (checkunitary (gate, 1e-10));
        destroyGate (gate);
    }

    qisc_circuit_t *circuit = createcirc (3);
    int targets[3]          = {0, 1, 2};
    circuit->state_amps[3]  = 1.0;
    qisc_gate_t *gate       = CREATE_TOFFOLI ();
    CHECK (applygate (gate, circuit, targets) == 0);
    CHECK_COMPLEX (circuit->state_amps[7], 1.0, 1e-12);
    destroyGate (gate);

    CHECK (resetcirc (circuit) == 0);
    circuit->state_amps[3] = 1.0;
    gate                   = CREATE_FREDKIN ();
    CHECK (applygate (gate, circuit, targets) == 0);
    CHECK_COMPLEX (circuit->state_amps[5], 1.0, 1e-12);
    destroyGate (gate);
    destroycirc (circuit);
}

static void test_gate_application_errors (void) {
    qisc_circuit_t *circuit = createcirc (2);
    qisc_gate_t *single     = CREATE_PAULI_X ();
    qisc_gate_t *two        = CREATE_CNOT ();
    int target              = 0;
    int invalid_targets[2]  = {0, 0};
    int out_of_range[2]     = {0, 2};
    CHECK (applygate (NULL, circuit, &target) == -1);
    CHECK (applygate (single, NULL, &target) == -1);
    CHECK (applygate (single, circuit, NULL) == -1);
    CHECK (applygate (two, circuit, invalid_targets) == -1);
    CHECK (applygate (two, circuit, out_of_range) == -1);

    qisc_gate_t *oversized = createGate (3);
    int targets[3]         = {0, 1, 2};
    CHECK (applygate (oversized, circuit, targets) == -1);

    destroyGate (oversized);
    destroyGate (two);
    destroyGate (single);
    destroycirc (circuit);
}

static void test_tensor_api (void) {
    qisc_circuit_t *psi = createcirc (1);
    qisc_circuit_t *phi = createcirc (1);
    psi->state_amps[0]  = 1.0 / sqrt (2.0);
    psi->state_amps[1]  = I / sqrt (2.0);
    phi->state_amps[0]  = 1.0;
    CHECK_COMPLEX (tensor_inner_product (psi, phi), 1.0 / sqrt (2.0), 1e-12);
    double complex invalid_inner_product = tensor_inner_product (NULL, phi);
    CHECK (isnan (creal (invalid_inner_product)));
    CHECK (isnan (cimag (invalid_inner_product)));
    tensor_normalize (psi);
    CHECK_NEAR (creal (tensor_inner_product (psi, psi)), 1.0, 1e-12);

    double complex matrix[4] = {1.0, 2.0, 3.0, 4.0};
    CHECK_COMPLEX (tensor_trace (matrix, 2), 5.0, 1e-12);
    CHECK (isnan (creal (tensor_trace (NULL, 2))));

    double complex left[4]  = {1.0, 2.0, 3.0, 4.0};
    double complex right[2] = {5.0, 6.0};
    double complex row0[4];
    double complex row1[4];
    double complex *product[2] = {row0, row1};
    CHECK (tensor_kronecker (left, 2, 2, right, 1, 2, product) == 0);
    double complex expected[8] = {5.0, 6.0, 10.0, 12.0, 15.0, 18.0, 20.0, 24.0};
    for (size_t i = 0; i < 8; i++) CHECK_COMPLEX (product[i / 4][i % 4], expected[i], 1e-12);
    CHECK (tensor_kronecker (NULL, 2, 2, right, 1, 2, product) == -1);

    double complex rho[16] = {0};
    rho[0]                 = 0.5;
    rho[5]                 = 0.25;
    rho[10]                = 0.25;
    rho[15]                = 0.5;
    double complex reduced[4];
    CHECK (tensor_partial_trace (rho, 2, 0, reduced) == 0);
    CHECK_COMPLEX (reduced[0], 0.75, 1e-12);
    CHECK_COMPLEX (reduced[1], 0.0, 1e-12);
    CHECK_COMPLEX (reduced[2], 0.0, 1e-12);
    CHECK_COMPLEX (reduced[3], 0.75, 1e-12);
    CHECK (tensor_partial_trace (rho, 2, 1, reduced) == 0);
    CHECK_COMPLEX (reduced[0], 0.75, 1e-12);
    CHECK_COMPLEX (reduced[3], 0.75, 1e-12);
    CHECK (tensor_partial_trace (NULL, 2, 0, reduced) == -1);

    destroycirc (phi);
    destroycirc (psi);
}

static void test_grover_api (void) {
    CHECK (groverrecit (3, 1) == 2);
    CHECK (groverrecit (2, 4) == 0);
    CHECK (groverrecit (0, 1) == -1);
    CHECK (groverrecit (2, 0) == -1);

    qisc_circuit_t *circuit = createcirc (3);
    CHECK (groveruniform (circuit) == 0);
    for (size_t i = 0; i < circuit->dim; i++) CHECK_COMPLEX (circuit->state_amps[i], 1.0 / sqrt (8.0), 1e-12);

    size_t marked = 5;
    CHECK (grover_apply_oracle (circuit, always_marked, &marked) == 0);
    CHECK_COMPLEX (circuit->state_amps[5], -1.0 / sqrt (8.0), 1e-12);
    CHECK_COMPLEX (circuit->state_amps[4], 1.0 / sqrt (8.0), 1e-12);
    CHECK (grover_apply_oracle (circuit, NULL, NULL) == -1);
    CHECK (grover_apply_oracle (circuit, even_states, NULL) == 0);

    CHECK (groveruniform (circuit) == 0);
    CHECK (groverdiffuse (circuit) == 0);
    CHECK (grover_search (circuit, 8, 1) == -1);
    CHECK (grover_search (circuit, 5, -1) == 0);

    size_t most_likely = 0;
    double probability = 0.0;
    CHECK (grovermlstate (circuit, &most_likely, &probability) == 0);
    CHECK (most_likely == 5);
    CHECK (probability > 0.94);
    CHECK (grovermlstate (circuit, NULL, NULL) == -1);

    CHECK (grover_run (circuit, even_states, NULL, -1) == 0);
    CHECK (grover_run (circuit, NULL, NULL, 1) == -1);
    destroycirc (circuit);
}

static void test_fourier_round_trip (void) {
    for (int n = 1; n <= 4; n++) {
        qisc_circuit_t *circuit     = createcirc (n);
        size_t dim                  = circuit->dim;
        int targets[4]              = {0, 1, 2, 3};
        size_t basis                = dim - 1;
        circuit->state_amps[0]      = 0.0;
        circuit->state_amps[basis]  = 1.0;
        double complex original[16] = {0};
        original[basis]             = 1.0;
        applyQFT (circuit, targets, n);
        double norm = creal (tensor_inner_product (circuit, circuit));
        CHECK_NEAR (norm, 1.0, 1e-10);
        applyiQFT (circuit, targets, n);
        for (size_t i = 0; i < dim; i++) CHECK_COMPLEX (circuit->state_amps[i], original[i], 1e-10);
        destroycirc (circuit);
    }
}

static void test_errors (void) {
    clearerror ();
    CHECK (getlasterror ()[0] == '\0');
    setlasterror ("test error %d", 17);
    CHECK (strcmp (getlasterror (), "test error 17") == 0);
    clearerror ();
    CHECK (getlasterror ()[0] == '\0');
}

int main (void) {
    test_circuit_api ();
    test_gate_creation_and_validation ();
    test_single_qubit_gate_library ();
    test_multi_qubit_gate_library ();
    test_three_qubit_gate_library ();
    test_gate_application_errors ();
    test_tensor_api ();
    test_grover_api ();
    test_fourier_round_trip ();
    test_errors ();
    if (failures != 0) return EXIT_FAILURE;
    puts ("All qisC tests passed");
    return EXIT_SUCCESS;
}
