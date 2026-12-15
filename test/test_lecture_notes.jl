
function lecture_note_compositions(weight::Int)
    weight >= 1 || return [Int[]]
    result = Vector{Vector{Int}}()
    for mask in 0:((1 << (weight - 1)) - 1)
        parts = Int[]
        current = 1
        for bit in 0:(weight - 2)
            if (mask & (1 << bit)) != 0
                push!(parts, current)
                current = 1
            else
                current += 1
            end
        end
        push!(parts, current)
        push!(result, parts)
    end
    return result
end

@testset "Lecture-notes reference identities" begin
    mod = MzvHoffmanAlgebra

    @testset "Duality in both index conventions" begin
        # The lecture notes use z_k = x^(k-1)y; this is :right here.
        @test dual(Index(1, 2); orientation=:left) == Index(3)
        @test dual(Index(2, 1); orientation=:right) == Index(3)

        for (orientation, idx) in ((:left, Index(1, 2)), (:right, Index(2, 1)))
            h = Hoffman(idx; orientation=orientation)
            @test Hoffman(dual(idx; orientation=orientation); orientation=orientation) == dual(h)
        end
    end

    @testset "Hoffman and Ohno relations" begin
        # Hoffman relation for k=(2): zeta(3) = zeta(1,2)
        @test mod.hoffman_relation([2]) == Index(3) - Index(1, 2)

        # Ohno relation at m=0 is the duality relation.
        @test mod.ohno_relation([1, 2], 0) == Index(1, 2) - Index(3)

        # For k=(2), m=1 both sides are the same single term.
        @test iszero(mod.ohno_relation([2], 1))
    end

    @testset "Regularization and rho compatibility" begin
        idx = Index(1, 1)
        expected_stuffle = Poly{Index}(1//2 * T^2 - 1//2 * Index(2))

        for orientation in (:left, :right)
            p_stuffle = stuffle_regularization_polynomial(idx; orientation=orientation)
            @test p_stuffle == expected_stuffle

            h = Hoffman(idx; orientation=orientation)
            p_shuffle = shuffle_regularization_polynomial(h; orientation=orientation)
            @test p_shuffle == Poly{Hoffman}(1//2 * T^2)

            # The basic normalization theorem: Z^shuffle = rho o Z^stuffle.
            rho_result = rho(p_stuffle; orientation=orientation)
            @test rho_result == p_shuffle
            @test all(!iszero(c) for c in values(rho_result.terms))
        end
    end

    @testset "Star-stuffle and conversion to ordinary words" begin
        a, b = Index(1), Index(2)
        expected = Index(1, 2) + Index(2, 1) - Index(3)
        @test star_stuffle_product(a, b) == expected

        for orientation in (:left, :right)
            ha = Hoffman(a; orientation=orientation)
            hb = Hoffman(b; orientation=orientation)

            star_h = star_stuffle_product(ha, hb; orientation=orientation)
            @test Index(star_h; orientation=orientation) == expected

            # The star-to-ordinary map transports star-stuffle to ordinary stuffle.
            lhs = starword_to_word(star_stuffle_product(a, b); orientation=orientation)
            rhs = stuffle_product(
                starword_to_word(a; orientation=orientation),
                starword_to_word(b; orientation=orientation)
            )
            @test lhs == rhs
        end
    end

    @testset "Derivation property" begin
        image = [Hoffman(x + y), Hoffman(x - y)]
        word = HoffmanWord(0, 1)
        lhs = mod.Hoffman_derivation(word, image)
        rhs = image[1] * Hoffman(y) + Hoffman(x) * image[2]
        @test lhs == rhs

        # By definition, the two generator images of partial_n are negatives.
        for n in 1:3
            @test dell(Hoffman(x), n) == -dell(Hoffman(y), n)
        end
    end

    @testset "Exhaustive small-weight product cross-checks" begin
        words = reduce(vcat, [lecture_note_compositions(w) for w in 1:4])

        for orientation in (:left, :right)
            for va in words, vb in words
                a = Index(va)
                b = Index(vb)
                ha = Hoffman(a; orientation=orientation)
                hb = Hoffman(b; orientation=orientation)
                total_weight = sum(va) + sum(vb)

                # Conversion must preserve each index word in either convention.
                @test Index(Hoffman(a; orientation=orientation); orientation=orientation) == a

                # The specialized Index shuffle must agree with direct word shuffling.
                sh = shuffle_product(a, b; orientation=orientation)
                sh_reference = Index(
                    shuffle_product(ha, hb);
                    orientation=orientation
                )
                @test sh == sh_reference
                @test sh == shuffle_product(b, a; orientation=orientation)

                # Stuffle and star-stuffle are compared through both Hoffman conventions.
                st = stuffle_product(a, b)
                st_reference = Index(
                    stuffle_product(ha, hb; orientation=orientation);
                    orientation=orientation
                )
                @test st == st_reference
                @test st == stuffle_product(b, a)

                st_star = star_stuffle_product(a, b)
                st_star_reference = Index(
                    star_stuffle_product(ha, hb; orientation=orientation);
                    orientation=orientation
                )
                @test st_star == st_star_reference
                @test st_star == star_stuffle_product(b, a)

                # All three products preserve total weight.
                @test all(sum(w.t) == total_weight for w in keys(sh.terms))
                @test all(sum(w.t) == total_weight for w in keys(st.terms))
                @test all(sum(w.t) == total_weight for w in keys(st_star.terms))
            end
        end
    end

    @testset "Zagier dimension recurrence" begin
        expected = BigInt[1, 0, 1, 1, 1, 2, 2, 3, 4, 5, 7]
        @test [mod.zagier_dim(k) for k in 0:10] == expected
    end
end
