@testset "Chapter 1 basis primitives" begin
    @testset "Admissible index enumeration" begin
        @test isempty(MzvHoffmanAlgebra.admissible_indices(0))
        @test isempty(MzvHoffmanAlgebra.admissible_indices(1))
        @test isempty(MzvHoffmanAlgebra.admissible_indices(1; orientation=:right))

        for weight in 2:10
            left = MzvHoffmanAlgebra.admissible_indices(weight; orientation=:left)
            right = MzvHoffmanAlgebra.admissible_indices(weight; orientation=:right)

            @test length(left) == 2^(weight - 2)
            @test length(right) == length(left)
            @test length(Set(Tuple.(left))) == length(left)
            @test length(Set(Tuple.(right))) == length(right)
            @test all(index -> sum(index) == weight && index[end] >= 2, left)
            @test all(index -> sum(index) == weight && index[1] >= 2, right)
            @test Set(Tuple.(right)) == Set(Tuple.(reverse.(left)))

            for depth in 1:(weight - 1)
                fixed_depth = MzvHoffmanAlgebra.admissible_indices(weight, depth)
                expected = filter(index -> length(index) == depth, left)
                @test Set(Tuple.(fixed_depth)) == Set(Tuple.(expected))
            end
        end

        @test isempty(MzvHoffmanAlgebra.admissible_indices(5, 0))
        @test isempty(MzvHoffmanAlgebra.admissible_indices(5, 5))
        @test_throws ArgumentError MzvHoffmanAlgebra.admissible_indices(1; orientation=:invalid)
        @test_throws ArgumentError MzvHoffmanAlgebra.admissible_indices(4; orientation=:invalid)
    end

    @testset "Relation matrix construction" begin
        w1 = IndexWord(2, 1)
        w2 = IndexWord(3)
        omitted = IndexWord(1, 1, 1)

        relations = Index[
            Index(w1, 2) - Index(w2, 3) + Index(omitted, 5),
            Index(w1, -1) + Index(w2, 4),
        ]
        columns = Dict(w1 => 1, w2 => 2)

        matrix = MzvHoffmanAlgebra.build_matrix(relations, columns, 2, 2)
        @test matrix == BigInt[2 -3; -1 4]
    end

    @testset "Bareiss elimination agrees with rational RREF" begin
        function reference_rref(input::Matrix{BigInt})
            nrows, ncols = size(input)
            matrix = Matrix{Rational{BigInt}}(undef, nrows, ncols)
            for i in eachindex(input)
                matrix[i] = input[i] // BigInt(1)
            end

            pivots = Int[]
            row = 1
            for col in 1:ncols
                row > nrows && break

                offset = findfirst(i -> !iszero(matrix[i, col]), row:nrows)
                isnothing(offset) && continue
                pivot_row = row + offset - 1

                for j in 1:ncols
                    matrix[row, j], matrix[pivot_row, j] =
                        matrix[pivot_row, j], matrix[row, j]
                end

                pivot = matrix[row, col]
                for j in 1:ncols
                    matrix[row, j] /= pivot
                end

                for i in 1:nrows
                    i == row && continue
                    factor = matrix[i, col]
                    iszero(factor) && continue
                    for j in 1:ncols
                        matrix[i, j] -= factor * matrix[row, j]
                    end
                end

                push!(pivots, col)
                row += 1
            end

            return matrix, pivots
        end

        matrices = Matrix{BigInt}[
            BigInt[1 2 3; 2 4 6],
            BigInt[0 1 2; 2 3 4],
            BigInt[0 2 4; 0 4 8],
            BigInt[0 0 2; 3 1 4; 6 2 8],
            BigInt[2 1 0; 0 3 4; 0 0 0],
            zeros(BigInt, 2, 3),
            Matrix{BigInt}(undef, 0, 3),
        ]

        for original in matrices
            expected, expected_pivots = reference_rref(original)
            work = copy(original)
            pivots, common_scale = MzvHoffmanAlgebra.bareiss_algorithm(
                work, size(work, 1), size(work, 2)
            )

            @test pivots == expected_pivots
            @test !iszero(common_scale)
            actual = map(value -> value // common_scale, work)
            @test actual == expected
        end
    end
end
