# Lanczos vector allocation: `LotaMemory`

`LotaMemory` controls how the Lanczos solver allocates storage for the basis
vectors generated during a decomposition. The vectors are kept as columns of a
contiguous matrix. They can be used for reorthogonalization and for constructing
Ritz vectors or transferring the basis to a caller.

## Modes

| Value | Behavior |
| --- | --- |
| `PRE_ALLOCATE` | Allocate space for the maximum number of Lanczos vectors before the iteration starts. This is the default. |
| `ALLOCATE_ON_DEMAND` | Start with no basis columns and grow the matrix as vectors are saved. |
| `NO_SAVE` | Unsupported. Selecting it causes an exception when the solver is constructed; it does not enable a two-pass or other no-storage algorithm. |

The values are case-sensitive. An unrecognized value causes an exception. The
maximum number of columns is the requested number of Lanczos steps, limited by
the matrix dimension. Both supported modes save the basis and can be used with
reorthogonalization. The mode changes storage allocation, not the convergence
criterion or the Lanczos recurrence.

## Input

For parameters constructed with a prefix `PREFIX`, use the string input label
`PREFIXLotaMemory`. For example, an Ainur input selecting on-demand allocation
for the DMRG++ Lanczos solver can contain:

```text
string LanczosLotaMemory="ALLOCATE_ON_DEMAND";
```

The corresponding legacy input syntax is:

```text
LanczosLotaMemory=ALLOCATE_ON_DEMAND
```

The prefix is chosen by the code constructing `ParametersForSolver`; for
example, DMRG++ also uses `Tridiag` and `DynamicDmrg` in other solver paths.
The prefix is not a literal part of the option name. If the setting is omitted,
`PRE_ALLOCATE` is used.

When the parameter constructor is given an index, it first looks for the prefix
followed by that index and `LotaMemory`, then for the largest smaller index, and
finally for the unindexed label. For example, an index of 3 can inherit
`Lanczos2LotaMemory`. The legacy DMRG++ input checker may warn about indexed
labels because its known-label list uses exact names.

The older integer option `PREFIXNoSaveLanczosVectors` is still read. A positive
value selects `NO_SAVE`, which is unsupported; zero, a negative value, or an
absent option leaves the default `PRE_ALLOCATE`. If both options are supplied,
`PREFIXLotaMemory` takes precedence.

## C++ interface

`PsimagLite::ParametersForSolver<RealType>::lotaMemory` has type
`PsimagLite::LotaMemory`. For example:

```cpp
PsimagLite::ParametersForSolver<double> params;
params.lotaMemory = PsimagLite::LotaMemory::ALLOCATE_ON_DEMAND;
```

The default constructor also selects `PRE_ALLOCATE`. Set the mode before
constructing and using the Lanczos solver. The on-demand behavior described here
is implemented by `LanczosCore`; the shared Chebyshev solver does not use this
mode to select incremental allocation.

## Memory and performance considerations

For a matrix dimension of `N` and `k` stored vectors, the basis elements alone
occupy approximately `N * k * sizeof(value_type)` bytes; the solver also uses
working vectors and other storage. With `PRE_ALLOCATE`, `k` initially equals the
maximum step count even if convergence occurs early. After decomposition, the
basis is resized to the number of vectors used. Preallocation avoids repeated
basis growth and can be preferable when most permitted steps are needed.

With `ALLOCATE_ON_DEMAND`, the number of initialized columns increases as the
iteration proceeds. If convergence occurs well before the step limit, this can
reduce the basis allocation. The underlying `std::vector` may retain capacity
beyond the current number of columns. When it needs to grow, it allocates a new
buffer and copies existing elements; old and new buffers can coexist during
that operation. Consequently, on-demand allocation does not guarantee a lower
peak memory footprint for every run, and it can incur extra allocation and copy
costs. Reusing storage can also retain capacity from an earlier decomposition.
Actual peak memory and runtime depend on convergence, vector size, allocator,
and workload and should be measured for the intended calculation.
