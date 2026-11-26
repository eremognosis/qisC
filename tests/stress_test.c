#include "qisc.h"

#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static int parse_positive_int (const char *text, int *out) {
    char *end  = NULL;
    errno      = 0;
    long value = strtol (text, &end, 10);
    if (errno || end == text || *end != '\0' || value < 1 || value > INT32_MAX) return -1;
    *out = (int) value;
    return 0;
}

static double current_time_seconds (void) {
    struct timespec time;
    if (timespec_get (&time, TIME_UTC) != TIME_UTC) return -1.0;
    return (double) time.tv_sec + (double) time.tv_nsec / 1e9;
}

int main (int argc, char **argv) {
    int max_qubits       = 24;
    int iterations       = 3;
    int memory_limit_mib = 512;
    if (argc > 4 || (argc > 1 && parse_positive_int (argv[1], &max_qubits) != 0) ||
        (argc > 2 && parse_positive_int (argv[2], &iterations) != 0) ||
        (argc > 3 && parse_positive_int (argv[3], &memory_limit_mib) != 0) || max_qubits > 30) {
        fprintf (stderr, "Usage: %s [max_qubits 1..30] [iterations] [memory_limit_mib]\n", argv[0]);
        return EXIT_FAILURE;
    }
    if ((size_t) memory_limit_mib > SIZE_MAX / (1024U * 1024U)) {
        fprintf (stderr, "Memory limit is too large\n");
        return EXIT_FAILURE;
    }

    size_t memory_limit_bytes = (size_t) memory_limit_mib * 1024U * 1024U;
    qisc_gate_t *hadamard     = CREATE_HADAMARD ();
    if (!hadamard) {
        fprintf (stderr, "%s\n", getlasterror ());
        return EXIT_FAILURE;
    }

    puts ("qubits  state_MiB  iterations  elapsed_s  amplitudes_per_s");
    int completed_qubits = 0;
    for (int n = 1; n <= max_qubits; n++) {
        size_t dim         = (size_t) 1U << n;
        size_t state_bytes = dim * sizeof (double complex);
        if (state_bytes > memory_limit_bytes) {
            printf ("Stopped at %d qubits: state requires %.1f MiB, above the %d MiB limit\n", n,
                    (double) state_bytes / (1024.0 * 1024.0), memory_limit_mib);
            break;
        }

        qisc_circuit_t *circuit = createcirc (n);
        if (!circuit) {
            fprintf (stderr, "Stopped at %d qubits: %s\n", n, getlasterror ());
            break;
        }

        int target   = 0;
        double start = current_time_seconds ();
        if (start < 0.0) {
            fprintf (stderr, "Could not read the system clock\n");
            destroycirc (circuit);
            destroyGate (hadamard);
            return EXIT_FAILURE;
        }
        int result = 0;
        for (int iteration = 0; iteration < iterations; iteration++)
            if (applygate (hadamard, circuit, &target) != 0) {
                result = -1;
                break;
            }
        double end = current_time_seconds ();
        if (end < 0.0) {
            fprintf (stderr, "Could not read the system clock\n");
            destroycirc (circuit);
            destroyGate (hadamard);
            return EXIT_FAILURE;
        }
        double elapsed = end - start;

        if (result != 0) {
            fprintf (stderr, "Stopped at %d qubits: %s\n", n, getlasterror ());
            destroycirc (circuit);
            break;
        }

        double amplitude_count = (double) dim * (double) iterations;
        double throughput      = elapsed > 0.0 ? amplitude_count / elapsed : 0.0;
        printf ("%6d  %9.1f  %10d  %9.6f  %.3e\n", n, (double) state_bytes / (1024.0 * 1024.0), iterations, elapsed,
                throughput);

        destroycirc (circuit);
        completed_qubits = n;
    }

    destroyGate (hadamard);
    printf ("Completed through %d qubits\n", completed_qubits);
    return EXIT_SUCCESS;
}
