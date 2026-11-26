# qisC

qisC is a C11 library for quantum circuit simulation. It provides circuit and gate types, common quantum gates, tensor operations, Grover search, and quantum Fourier transform routines.

## Requirements

- C11-compatible compiler
- CMake 3.10 or later
- A POSIX-compatible build environment

## Build

```bash
git clone https://github.com/eremognosis/qisC.git
cd qisC
mkdir build
cd build
cmake ..
cmake --build .
```

The build produces shared and static libraries, a `qisc` command-line tool, and tests.

## CLI

```bash
# Bell state
./qisc bell

# Grover search
./qisc grover 3 5
./qisc grover 3 5 2

# if you are feeling ambitious
./qisc grover 23 73890
```

Run `qisc --help` for usage.

## Library

Include the public header:

```c
#include "qisc.h"
```

Use `createcirc()` to create a circuit, `CREATE_*` functions to create gates, and `applygate()` to apply a gate. Free resources with `destroycirc()` and `destroyGate()`.

See [docs.md](docs.md) for the basic API and more instructions.

## Test

```bash
cd build
ctest --output-on-failure
```


## Benchmarks

### 1. Grover
```shell

$ time build/qisc grover 22 231064
Grover search
qubits: 22
marked state: 231064
iterations: 1608
most likely state: 231064
probability: 0.999999999980
execution time: 451.601 seconds

State vector omitted because it has 4194304 amplitudes.
build/qisc grover 22 231064 448.62s user 2.98s system 1334% cpu 33.851 total


$ time build/qisc grover 25 2310648
Grover search
qubits: 25
marked state: 2310648
iterations: 4549
most likely state: 2310648
probability: 0.999999999984
execution time: 6399.183 seconds

State vector omitted because it has 33554432 amplitudes.
build/qisc grover 25 2310648 6351.13s user 48.09s system 1081% cpu 9:51.63 total

```

### 2. Qubit based Amplitude per second

```shell
$ build/qisc_stress 27 10 4192                            
qubits  state_MiB  iterations  elapsed_s  amplitudes_per_s
     1        0.0          10   0.000001  1.678e+07
     2        0.0          10   0.000000  8.389e+07
     3        0.0          10   0.000001  1.118e+08
     4        0.0          10   0.000001  1.342e+08
     5        0.0          10   0.000002  1.491e+08
     6        0.0          10   0.000004  1.790e+08
     7        0.0          10   0.000007  1.851e+08
     8        0.0          10   0.000013  1.917e+08
     9        0.0          10   0.000026  1.952e+08
    10        0.0          10   0.000053  1.935e+08
    11        0.0          10   0.000104  1.966e+08
    12        0.1          10   0.000211  1.941e+08
    13        0.1          10   0.000557  1.470e+08
    14        0.2          10   0.001384  1.184e+08
    15        0.5          10   0.002480  1.321e+08
    16        1.0          10   0.004050  1.618e+08
    17        2.0          10   0.007545  1.737e+08
    18        4.0          10   0.015300  1.713e+08
    19        8.0          10   0.029335  1.787e+08
    20       16.0          10   0.058914  1.780e+08
    21       32.0          10   0.116851  1.795e+08
    22       64.0          10   0.229240  1.830e+08
    23      128.0          10   0.464953  1.804e+08
    24      256.0          10   0.937517  1.790e+08
    25      512.0          10   1.917534  1.750e+08
    26     1024.0          10   4.163248  1.612e+08
    27     2048.0          10   9.543320  1.406e+08
Completed through 27 qubits
```

(Note: It's on my machine with Ryzen 7 7000, 16 cores with GOMP)

## Contributing

Contributions are welcome.

## License
GPL-3.0


## Author
[Me](https://github.com/eremognosis)