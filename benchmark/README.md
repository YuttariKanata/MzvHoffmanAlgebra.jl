# Product benchmarks

This is an optional developer benchmark; it is not part of package precompilation or CI.

From the repository root, in a Julia environment where the package and BenchmarkTools are available:

```julia
include("benchmark/bench_products.jl")
results = benchmark_products(; samples=25)
```

The benchmark performs an exact equality check before timing the symmetric
Index shuffle-square implementation against the generic `shuffle_product(a, a)`
path. It also reports median time, allocated memory, and allocation count for the main Index products.

Use the same Julia version, machine, and environment when comparing revisions.
