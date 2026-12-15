# Product benchmarks

This is an optional developer benchmark; it is not part of package precompilation or CI.

From the repository root, in a Julia environment where the package and BenchmarkTools are available:

```julia
include("benchmark/bench_products.jl")
results = benchmark_products()
```

The script checks exact equality before timing the symmetric Index shuffle-square implementation against the generic `shuffle_product(a, a)` path.
It also reports median time, allocated memory, and allocation count for the main Index products.

`@benchmark` uses BenchmarkTools' default adaptive setup: it automatically tunes evaluations per sample and collects samples up to its configured sample/time budget. The defaults are 10,000 samples and a 5-second budget per expression; see the [BenchmarkTools manual](https://juliaci.github.io/BenchmarkTools.jl/stable/manual/).

Use the same Julia version, machine, and environment when comparing revisions. Avoid interpreting a single short run as a definitive speedup.