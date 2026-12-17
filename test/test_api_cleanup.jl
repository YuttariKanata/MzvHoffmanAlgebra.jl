@testset "Removed experimental MPL placeholders" begin
    removed_names = (
        :MPL,
        :ShuffleExpr,
        :HarmonicExpr,
        :ShuffleForm,
        :HarmonicForm,
        :MPLCombination,
        :is_shuffleform,
        :is_harmonicform,
        :is_mplcombination,
        :is_shuffleexpr,
        :is_harmonicexpr,
    )

    @test all(name -> !isdefined(MzvHoffmanAlgebra, name), removed_names)
    @test isdefined(MzvHoffmanAlgebra, :ZetaExpr)
end
