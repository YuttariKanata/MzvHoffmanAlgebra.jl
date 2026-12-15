using MzvHoffmanAlgebra
using BenchmarkTools
using Printf
using Statistics

function _bench_product(label, f)
    # Let BenchmarkTools tune the number of evaluations and collect its default
    # sample count. evals=1 is not needed here because all tested operations are pure.
    trial = @benchmark $f()
    estimate = median(trial)
    @printf(
        "%-30s %9.3f ms  %8.2f MiB  %8d allocs\\n",
        label,
        estimate.time / 1e6,
        estimate.memory / 1024^2,
        estimate.allocs
    )
    return trial
end

"""
    benchmark_products()

Benchmark the principal Index products and compare the symmetric Index shuffle
square with the generic product(a, a) path. BenchmarkTools chooses its sample
count and evaluation count automatically using its default tuning parameters.
Every comparison is checked for exact equality before timing.
"""
function benchmark_products()
    a = Index(1, 2, 1, 3, 2)
    b = Index(2, 1, 3, 1)
    sparse = Index(1) + Index(1, 2) + Index(2, 1) + 2 * Index(3)

    square_fast() = MzvHoffmanAlgebra.shuffle_square(sparse; orientation=:left)
    square_generic() = shuffle_product(sparse, sparse; orientation=:left)

    @assert square_fast() == square_generic()

    results = (
        shuffle = _bench_product("shuffle_product(Index)", () -> shuffle_product(a, b)),
        stuffle = _bench_product("stuffle_product(Index)", () -> stuffle_product(a, b)),
        star_stuffle = _bench_product("star_stuffle_product(Index)", () -> star_stuffle_product(a, b)),
        shuffle_square_fast = _bench_product("shuffle_square(Index), symmetric", square_fast),
        shuffle_square_generic = _bench_product("shuffle_product(a, a), generic", square_generic)
    )

    return results
end
