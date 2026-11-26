# ALL You Need to KNOW


## Software Requirements
- A C compiler supporting C11 (specifically C99 `double complex` natively) including but not limited to
  - `gcc`
  - `clang`
  - `icx`
  - `icc` Linux
  - `zig cc`
  - `armclang`
  - `nvc`
- CMake 3.10
- Most preferably a POSIX environment
### What if you are in Windows? You have to rewrite using Windows specific complex struct. (and publish it, GPLv3)

## Compile using

```shell
mkdir build && cd build
cmake ..
make
```

## What this outputs
- A library
- A shared object
- Test Binaries
- A cli binary

## Basic API

```c
#include "qisc.h"
```

- `qisc_circuit_t *createcirc(int n)`: Create an `n`-qubit circuit; `n` in `[1, 30]`. `destroycirc(circuit)` releases it.
- `qisc_gate_t *createGate(int n)`: Create an identity gate for `n` qubits. Gate functions also allocate with `destroyGate(gate)`.
- `applygate(gate, circuit, target_qubits)`: Apply a gate. Targets: one index for 1-qubit gates, two indices for 2-qubit gates, and three for 3-qubit gates. Return `0` on success, `-1` on failure.
- `statevec(circuit, out_state, out_len)`: Copy amplitudes into `qisc_complex_t`; `out_len` must equal `circuit->dim`. Return `0` on success.
- `resetcirc(circuit)`: Reset to `|0...0>`. `-1` indicates failure.
- Standard gates: `CREATE_PAULI_X/Y/Z`, `CREATE_HADAMARD`, `CREATE_S/T`, parameterized `CREATE_RX/RY/RZ/PHASE`, and `CREATE_CNOT/CZ/CPHASE/SWAP/TOFFOLI`, among others.
- Tensor helpers: `tensor_inner_product`, `tensor_trace`, `tensor_partial_trace`, `tensor_normalize`, and `tensor_kronecker`.
- Grover: `grover_search(circuit, marked_state, iterations)`, `grover_run(...)`, `groverrecit(...)`, `grovermlstate(...)`.
- Fourier: `applyQFT(circuit, target, nq)` and `applyiQFT(circuit, target, nq)`.
- `getlasterror()` returns the latest error message; `clearerror()` clears it.

## For ERRORS 
Look at [this](errorcodes.md)